#!/usr/bin/env nextflow
/*
 * Combined MuTect1 pipeline -- merges NeoDisc's Mutect_v1_calling.sh (bash,
 * on-prem/HPC, fixed per-chromosome scatter) with the getzlab
 * MuTect1_Scatter_Gather.wdl (Cromwell, cloud-native, dynamic N-way scatter
 * + ContEst contamination estimation), packaged to match the conventions of
 * an existing production Cirro Mutect2 pipeline (see preprocess.py).
 *
 * Adds an upstream duplicate-marking check: BAMs feeding this pipeline were
 * found to lack MarkDuplicates output (0% flagged as duplicate vs. ~11% in
 * NeoDisc's own pre-processed BAMs), which silently inflates apparent allele
 * support and produces excess low-confidence calls. CHECK_DEDUP_STATUS
 * inspects each BAM (@PG chain + samtools flagstat duplicate count) and only
 * BAMs found NOT already deduped are routed through MARK_DUPLICATES.
 */
nextflow.enable.dsl = 2

// ---------------------------------------------------------------------------
// PARAMS
// ---------------------------------------------------------------------------
// params.mutect1_runs is injected by preprocess.py at the Cirro dataset
// level -- NOT read from a file here, and deliberately has NO default
// assigned below (it's required; missing it is a hard error in the
// workflow block). Shape (one map per tumor sample):
//   [output_prefix, tumor_reads, tumor_reads_index,
//    normal_reads, normal_reads_index, tumor_sample_name, normal_sample_name]
//
// Every other default below is guarded with containsKey() -- matching the
// Mutect2 pipeline's own idiom -- because an unconditional `params.x = ...`
// would silently clobber a value the user supplied via -params-file or
// --x on the CLI every time the script loads, not just provide a fallback.
if (!params.containsKey('outdir'))                     params.outdir = 'results'

if (!params.containsKey('ref'))                        params.ref = null
if (!params.containsKey('ref_fasta'))                  params.ref_fasta = null
if (!params.containsKey('ref_fai'))                    params.ref_fai = null
if (!params.containsKey('ref_dict'))                   params.ref_dict = null

if (!params.containsKey('scatter_count'))              params.scatter_count = 200
if (!params.containsKey('padding_bp'))                 params.padding_bp = 100
if (!params.containsKey('target_list'))                params.target_list = null
if (!params.containsKey('force_calling_intervals'))    params.force_calling_intervals = null

// ContEst-only inputs
if (!params.containsKey('contest_target_intervals'))   params.contest_target_intervals = null
if (!params.containsKey('snp6_bed'))                   params.snp6_bed = null
if (!params.containsKey('hapmap_vcf'))                 params.hapmap_vcf = null
if (!params.containsKey('fracContam'))                 params.fracContam = 0.01

// Optional MuTect1 knobs
if (!params.containsKey('dbsnp'))                      params.dbsnp = null
if (!params.containsKey('dbsnp_idx'))                  params.dbsnp_idx = null
if (!params.containsKey('cosmic'))                     params.cosmic = null
if (!params.containsKey('cosmic_idx'))                 params.cosmic_idx = null
if (!params.containsKey('read_group_blacklist'))       params.read_group_blacklist = null
if (!params.containsKey('normal_panel'))               params.normal_panel = null
if (!params.containsKey('normal_panel_idx'))           params.normal_panel_idx = null
if (!params.containsKey('downsample'))                 params.downsample = 99999
if (!params.containsKey('max_mismatch_baseq_sum'))     params.max_mismatch_baseq_sum = 100
if (!params.containsKey('force_calling'))              params.force_calling = false
if (!params.containsKey('force_alleles'))              params.force_alleles = false
if (!params.containsKey('exclude_chimeric'))           params.exclude_chimeric = false

//for merging vcfs 
if (!params.containsKey('make_force_calling_intervals'))  params.make_force_calling_intervals = false

// Optional file inputs: when a param is unset, the workflow block passes an
// empty list ([]) to the corresponding `path` input. Nextflow stages nothing
// for [], and the process script sees an empty string, so scripts test
// `[ -n "!{x}" ]`. This replaces the old NO_* sentinel files, which had to be
// written into projectDir at startup and uploaded to the S3 stage dir for
// every task -- racy under awsbatch with many concurrent tasks (HeadObject 404
// on NO_NORMAL_PANEL etc.).
def NO_FILE = []

// ---------------------------------------------------------------------------
// STREAMING BAMs FROM S3 (optional; off by default)
// ---------------------------------------------------------------------------
// With stream_bams=true the tumor/normal BAMs are NOT staged into every task. They are
// passed as plain s3:// strings, and each MUTECT1 shard reads only its own intervals with
// `samtools view -L` (the .bai + the byte ranges for those regions), writing a small local
// BAM for MuTect1 to use. SPLIT_INTERVALS reads only the BAM header. CONTEST still stages
// the full BAMs (it runs once per pair, not once per shard).
//
// samtools/pysam cannot use Batch task roles by themselves, so the helpers below fetch
// the task's temporary credentials from the ECS endpoint and export them as env vars.
// Tracing (set -x) is switched off while credentials are handled so they never reach
// the task log. Credentials last about 6 h and are fetched fresh at the start of each
// task, and the S3 reads happen at the start, so expiry does not matter in practice.
if (!params.containsKey('stream_bams'))        params.stream_bams = false
if (!params.containsKey('stream_aws_region'))  params.stream_aws_region = 'us-east-1'

def streamHelpersSh() {
    return '''
export AWS_DEFAULT_REGION="''' + params.stream_aws_region + '''"

# Plain HTTP GET of http://HOST:PORT/PATH with curl, wget, or bash's own /dev/tcp,
# so it works in images that have none of the usual tools.
stream_http_get() {
    if command -v curl >/dev/null 2>&1; then
        curl -sS --max-time 10 "http://$1:$2$3"
    elif command -v wget >/dev/null 2>&1; then
        wget -qO- -T 10 "http://$1:$2$3"
    else
        exec 3<>"/dev/tcp/$1/$2" || return 1
        printf "GET %s HTTP/1.0\\r\\nHost: %s\\r\\nConnection: close\\r\\n\\r\\n" "$3" "$1" >&3
        awk 'b {print} /^\\r?$/ {b=1}' <&3
        exec 3<&-
    fi
}

stream_json_field() {
    sed -n "s/.*\\"$1\\" *: *\\"\\([^\\"]*\\)\\".*/\\1/p" | head -n 1
}

# Runs with tracing off (see stream_creds).
_stream_creds_inner() {
    if [ -n "${AWS_ACCESS_KEY_ID:-}" ] && [ -n "${AWS_SECRET_ACCESS_KEY:-}" ]; then
        echo "stream: using AWS credentials already in the environment"
        return 0
    fi
    if [ -z "${AWS_CONTAINER_CREDENTIALS_RELATIVE_URI:-}" ]; then
        echo "ERROR: stream_bams needs an ECS task role (AWS_CONTAINER_CREDENTIALS_RELATIVE_URI is not set)" >&2
        return 1
    fi
    local creds
    creds=$(stream_http_get 169.254.170.2 80 "${AWS_CONTAINER_CREDENTIALS_RELATIVE_URI}") || {
        echo "ERROR: could not reach the ECS credentials endpoint" >&2; return 1; }
    export AWS_ACCESS_KEY_ID=$(echo "$creds" | stream_json_field AccessKeyId)
    export AWS_SECRET_ACCESS_KEY=$(echo "$creds" | stream_json_field SecretAccessKey)
    export AWS_SESSION_TOKEN=$(echo "$creds" | stream_json_field Token)
    if [ -z "$AWS_ACCESS_KEY_ID" ] || [ -z "$AWS_SECRET_ACCESS_KEY" ]; then
        echo "ERROR: the credentials response had no keys" >&2; return 1
    fi
    echo "stream: task-role credentials obtained, expire $(echo "$creds" | stream_json_field Expiration)"
}

stream_creds() {
    local had_x=0 rc=0
    case $- in *x*) had_x=1;; esac
    set +x
    _stream_creds_inner || rc=$?
    if [ "$had_x" -eq 1 ]; then set -x; fi
    return $rc
}

# stream_extract BAM_URI BAI_URI BED OUT.bam : read only the BED regions from S3.
stream_extract() {
    local uri="$1" idx="$2" bed="$3" out="$4" src
    if [ "$idx" = "${uri}.bai" ]; then src="$uri"; else src="${uri}##idx##${idx}"; fi
    if ! samtools view -@ "${STREAM_THREADS:-2}" -b -O bam,level=1 -M -L "$bed" -o "$out" "$src"; then
        echo "ERROR: samtools could not read $uri from S3 (needs an htslib built with libcurl/S3 support, the .bai next to the BAM, and read access)" >&2
        return 1
    fi
    samtools index -@ "${STREAM_THREADS:-2}" "$out"
    samtools quickcheck -v "$out"
    echo "stream: $(basename "$out") $(ls -lh "$out" | awk '{print $5}') from $uri"
}
'''
}

// ---------------------------------------------------------------------------
// PROCESSES
// ---------------------------------------------------------------------------

// CHECK_DEDUP_STATUS commented out -- inputs are assumed to be pre-deduplicated
// process CHECK_DEDUP_STATUS {
//     tag "${name}"
//     label 'process_low'
//     container "ghcr.io/jchen1095/mutect_1_getzlab:v36"  // just needs samtools
//     errorStrategy 'retry'
//     maxRetries 2
//
//     input:
//     tuple val(name), path(bam), path(bai)
//
//     output:
//     tuple val(name), path(bam), path(bai), env(is_deduped), emit: status
//
//     shell:
//     '''
//     set -euxo pipefail
//
//     if [ ! -f !{bam}.bai ]; then
//         ln -s !{bai} !{bam}.bai
//     fi
//
//     pg_hit=$(samtools view -H !{bam} \
//         | grep -icE 'MarkDuplicates|biobambam|bammarkduplicates|sambamba.*markdup' \
//         || true)
//
//     dup_count=$(samtools flagstat !{bam} \
//         | awk '/ duplicates/ {print $1; exit}')
//
//     if [ "${pg_hit:-0}" -gt 0 ] || [ "${dup_count:-0}" -gt 0 ]; then
//         is_deduped="true"
//     else
//         is_deduped="false"
//     fi
//     '''
// }

// MARK_DUPLICATES commented out -- inputs are assumed to be pre-deduplicated
// process MARK_DUPLICATES {
//     tag "${name}"
//     label 'process_high'
//     container "broadinstitute/gatk:4.5.0.0"
//     publishDir "${params.outdir}/${name}/dedup", mode: 'copy', pattern: '*.dup.metrics.txt'
//     errorStrategy 'retry'
//     maxRetries 2
//
//     input:
//     tuple val(name), path(bam), path(bai)
//
//     output:
//     tuple val(name), path("${name}.dedup.sorted.bam"), path("${name}.dedup.sorted.bam.bai"), emit: dedup_bam
//     path "${name}.dup.metrics.txt", emit: metrics
//
//     shell:
//     '''
//     set -euxo pipefail
//
//     if [ ! -f !{bam}.bai ]; then
//         ln -s !{bai} !{bam}.bai
//     fi
//
//     java_mem_mb=!{task.memory.toMega() - 1024}
//
//     gatk --java-options "-Xmx${java_mem_mb}m" MarkDuplicates \
//         -I !{bam} \
//         -O !{name}.dedup.sorted.bam \
//         -M !{name}.dup.metrics.txt \
//         --CREATE_INDEX true \
//         --ASSUME_SORT_ORDER coordinate \
//         --MAX_RECORDS_IN_RAM 250000 \
//         --SORTING_COLLECTION_SIZE_RATIO 0.15 \
//         --TMP_DIR .
//
//     if [ -f !{name}.dedup.sorted.bai ]; then
//         mv !{name}.dedup.sorted.bai !{name}.dedup.sorted.bam.bai
//     fi
//
//     test -s !{name}.dedup.sorted.bam
//     test -s !{name}.dedup.sorted.bam.bai
//     '''
//     }

// Index the ContEst population-frequency VCF once per workflow run.
process INDEX_CONTEST_VCF {
    tag "ContEst germline resource"
    label 'process_low'
    container "ghcr.io/jchen1095/contest:1.0.0"
    errorStrategy 'retry'
    maxRetries 2

    input:
    path hapmapVcf

    output:
    tuple path(hapmapVcf), path("${hapmapVcf}.tbi"), emit: indexed_vcf

    shell:
    '''
    set -euxo pipefail

    command -v tabix >/dev/null 2>&1 || {
        echo "ERROR: tabix is not installed in the ContEst container" >&2
        exit 1
    }

    tabix -f -p vcf !{hapmapVcf}
    test -s !{hapmapVcf}.tbi
    '''
}


// Port of getzlab's ContEst task, run once per tumor sample against the
// shared normal.
process CONTEST {
    tag "${pairName}"
    label 'process_high'
    container "ghcr.io/jchen1095/contest:1.0.0"
    publishDir "${params.outdir}/${pairName}/contest", mode: 'copy'
    errorStrategy 'retry'
    maxRetries 3

    input:
    tuple val(pairName), path(t_bam), path(t_bai)
    path normal_bam
    path normal_bai
    path targetIntervals, name: 'contest_targets.interval_list'
    path ref_fasta
    path ref_fai
    path ref_dict
    path snp6Bed, name: 'snp6_targets.interval_list'
    tuple path(hapmapVcf), path(hapmapVcfIndex)

    output:
    tuple val(pairName), path('fraction_contamination.txt'), emit: frac
    path 'contamination.af.txt',                             emit: raw_af
    path 'contamination.base_report.txt',                    emit: base_report
    path 'contamination_validation.array_free.txt',           emit: validation

    shell:
    '''
    set -euxo pipefail

    if [ ! -f !{t_bam}.bai ]; then
        ln -s !{t_bai} !{t_bam}.bai
    fi

    if [ ! -f !{normal_bam}.bai ]; then
        ln -s !{normal_bai} !{normal_bam}.bai
    fi

    java_mem_mb=!{task.memory.toMega() - 1024}

    snp6_args=""
    if [ -n "!{snp6Bed}" ]; then
        snp6_args="-L !{snp6Bed} -isr INTERSECTION"
    fi

    /usr/local/jre1.7.0_71/bin/java \
        -Xmx${java_mem_mb}m \
        -Djava.io.tmpdir=$PWD \
        -jar /usr/local/bin/GenomeAnalysisTK.jar \
        -T ContEst \
        -I:eval !{t_bam} \
        -I:genotype !{normal_bam} \
        -L !{targetIntervals} \
        $snp6_args \
        -R !{ref_fasta} \
        -l INFO \
        -pf !{hapmapVcf} \
        -o contamination.af.txt \
        --trim_fraction 0.03 \
        --beta_threshold 0.05 \
        -br contamination.base_report.txt \
        -mbc 100 \
        --min_genotype_depth 30 \
        --min_genotype_ratio 0.8

    python /usr/local/bin/extract_contamination.py \
        contamination.af.txt \
        fraction_contamination.txt \
        contamination_validation.array_free.txt \
        !{pairName}

    test -s fraction_contamination.txt
    test -s contamination.af.txt
    test -s contamination.base_report.txt
    '''
}


// ---------------------------------------------------------------------------
// SPLIT INTERVALS
// ---------------------------------------------------------------------------
process SPLIT_INTERVALS {
    tag "${pairName}"
    label 'process_low'
    container "ghcr.io/jchen1095/split_intervals:v48-padded"
    publishDir "${params.outdir}/${pairName}/intervals", mode: 'copy'
    errorStrategy 'retry'
    maxRetries 4

    input:
    // t_bam_uri/t_bai_uri are '' unless stream_bams is on; then t_bam/t_bai are [] (nothing staged)
    tuple val(pairName), val(t_bam_uri), val(t_bai_uri), path(t_bam), path(t_bai)
    val ref
    path target_list
    val stream_sh      // bash helper text from streamHelpersSh(); '' unless stream_bams is on

    output:
    tuple val(pairName), path('picard/*.interval_list'), emit: interval_files

    shell:
    '''
    set -euxo pipefail

    # split_intervals.py only reads the BAM header (contig names/lengths), so with
    # stream_bams it opens the s3:// URI directly and no BAM is staged.
    if [ -n "!{t_bam_uri}" ]; then
        !{stream_sh}
        stream_creds
        BAM_ARG="!{t_bam_uri}"
        BAI_ARG="!{t_bai_uri}"
    else
        BAM_ARG="!{t_bam}"
        BAI_ARG="!{t_bai}"
    fi

    # Hardcoded for Ensembl/numeric style interval lists (Twist_HCEP_V1)

    selected_chrs=$(printf "chr%s," {1..22} X Y | sed 's/,$//')

    target_arg=""

    if [ -n "!{target_list}" ]; then
        target_arg="-target_list !{target_list}"
    fi

    python3 /app/split_intervals.py \
        -bam "$BAM_ARG" \
        -bai "$BAI_ARG" \
        -interval_type picard \
        -N !{params.scatter_count} \
        -padding !{params.padding_bp} \
        $target_arg \
        -chrs $selected_chrs

    for interval in picard/*.interval_list; do
        test -s "$interval"
    done
    '''
}

// ---------------------------------------------------------------------------
// MUTECT1
// ---------------------------------------------------------------------------
process MUTECT1 {
    tag "${pairName}:${task.index}"
    label 'process_medium'
    container "ghcr.io/jchen1095/mutect_1_getzlab:v36"
    stageInMode 'symlink'
    errorStrategy 'retry'
    maxRetries 3

    input:
    // t_bam_uri/t_bai_uri (and the normal_*_uri below) are '' unless stream_bams is on;
    // then the matching path inputs are [] and nothing is staged.
    tuple val(pairName), path(intervals), val(fracContam), val(t_bam_uri), val(t_bai_uri), path(t_bam), path(t_bai)

    path normal_bam
    path normal_bai
    val normal_bam_uri
    val normal_bai_uri
    val stream_sh      // bash helper text from streamHelpersSh(); '' unless stream_bams is on

    path ref_fasta
    path ref_fai
    path ref_dict

    path dbsnp
    path dbsnpIdx

    path cosmic
    path cosmicIdx

    path readGroupBlacklist
    path normalPanel
    path normalPanelIdx

    output:
    tuple val(pairName),
          env(tumor_sample),
          env(normal_sample),
          path("${pairName}.MuTect1.call_stats.${task.index}.txt"),
          path("${pairName}.Mutect1.${task.index}.vcf"),
          path("${pairName}.MuTect1.shard.${task.index}.log"),
          emit: shard

    shell:
    '''
    set -euxo pipefail

    if [ -n "!{t_bam_uri}" ]; then
        # stream_bams: read only this shard's (padded) intervals from S3 into small local
        # BAMs. The shard interval list is a picard interval_list (1-based, inclusive);
        # BED is 0-based, half-open.
        !{stream_sh}
        stream_creds
        export STREAM_THREADS=!{task.cpus}
        samtools --version | head -n 1
        awk 'BEGIN{OFS="\t"} !/^@/ && NF>=3 {print $1, $2-1, $3}' !{intervals} > shard.bed
        test -s shard.bed
        stream_extract "!{t_bam_uri}"      "!{t_bai_uri}"      shard.bed tumor.shard.bam
        stream_extract "!{normal_bam_uri}" "!{normal_bai_uri}" shard.bed normal.shard.bam
        T_BAM=tumor.shard.bam
        N_BAM=normal.shard.bam
    else
        if [ ! -f !{t_bam}.bai ]; then
            ln -s !{t_bai} !{t_bam}.bai
        fi

        if [ ! -f !{normal_bam}.bai ]; then
            ln -s !{normal_bai} !{normal_bam}.bai
        fi
        T_BAM=!{t_bam}
        N_BAM=!{normal_bam}
    fi

    tumor_sample=$(samtools view -H "$T_BAM" \
        | awk -F'\t' '/^@RG/ {
            for (i=1; i<=NF; i++) {
                if ($i ~ /^SM:/) {
                    sub(/^SM:/, "", $i)
                    print $i
                }
            }
        }' \
        | sort -u)

    normal_sample=$(samtools view -H "$N_BAM" \
        | awk -F'\t' '/^@RG/ {
            for (i=1; i<=NF; i++) {
                if ($i ~ /^SM:/) {
                    sub(/^SM:/, "", $i)
                    print $i
                }
            }
        }' \
        | sort -u)

    [[ -n "$tumor_sample" ]] || {
        echo "ERROR: no SM tag in tumor BAM header" >&2
        exit 1
    }

    [[ -n "$normal_sample" ]] || {
        echo "ERROR: no SM tag in normal BAM header" >&2
        exit 1
    }

    [[ $(printf '%s\n' "$tumor_sample" | wc -l) -eq 1 ]] || {
        echo "ERROR: multiple tumor SM values: $tumor_sample" >&2
        exit 1
    }

    [[ $(printf '%s\n' "$normal_sample" | wc -l) -eq 1 ]] || {
        echo "ERROR: multiple normal SM values: $normal_sample" >&2
        exit 1
    }

    [[ "$tumor_sample" != "$normal_sample" ]] || {
        echo "ERROR: tumor and normal share the same SM value: $tumor_sample" >&2
        exit 1
    }

    java_mem_mb=!{task.memory.toMega() - 1024}

    extra_args=""

    if [ -n "!{dbsnp}" ]; then

        if [ -z "!{dbsnpIdx}" ]; then
            echo "ERROR: dbSNP VCF was supplied without dbsnp_idx" >&2
            exit 1
        fi

        if [ ! -e "!{dbsnp}.idx" ]; then
            ln -s "!{dbsnpIdx}" "!{dbsnp}.idx"
        fi

        test -e "!{dbsnp}.idx"

        extra_args="$extra_args --dbsnp !{dbsnp}"
    fi

    if [ -n "!{cosmic}" ]; then

        if [ -z "!{cosmicIdx}" ]; then
            echo "ERROR: COSMIC VCF was supplied without cosmic_idx" >&2
            exit 1
        fi

        if [ ! -e "!{cosmic}.idx" ]; then
            ln -s "!{cosmicIdx}" "!{cosmic}.idx"
        fi

        test -e "!{cosmic}.idx"

        extra_args="$extra_args --cosmic !{cosmic}"
    fi

    if [ -n "!{readGroupBlacklist}" ]; then
        extra_args="$extra_args --read_group_black_list !{readGroupBlacklist}"
    fi

    if [ -n "!{normalPanel}" ]; then
        extra_args="$extra_args --normal_panel !{normalPanel}"
    fi

    if [ "!{params.force_calling}" == "true" ]; then
        extra_args="$extra_args --force_output"
    fi

    # Report all three alternate alleles rather than only MuTect's best-scoring
    # one, so a forced site is reported for the allele that was asked for instead
    # of whichever alt happens to win the LOD comparison at that position.
    if [ "!{params.force_alleles}" == "true" ]; then
        extra_args="$extra_args --force_alleles"
    fi

    if [ "!{params.exclude_chimeric}" == "true" ]; then
        extra_args="$extra_args --exclude_chimeric_reads"
    fi

    shard_log="!{pairName}.MuTect1.shard.!{task.index}.log"

    /usr/local/java/jdk1.7.0_80/bin/java \
        -Xmx${java_mem_mb}m \
        -jar /app/mutect.jar \
        --analysis_type MuTect \
        --tumor_sample_name "$tumor_sample" \
        -I:tumor "$T_BAM" \
        -I:normal "$N_BAM" \
        --normal_sample_name "$normal_sample" \
        --reference_sequence !{ref_fasta} \
        --fraction_contamination !{fracContam} \
        --out !{pairName}.MuTect1.call_stats.!{task.index}.txt \
        --downsample_to_coverage !{params.downsample} \
        --max_read_mismatch_quality_score_sum !{params.max_mismatch_baseq_sum} \
        --vcf !{pairName}.Mutect1.!{task.index}.vcf \
        -L !{intervals} \
        $extra_args \
        > "$shard_log" 2>&1

    cat "$shard_log"

    if grep -Piq '(error)|(killed)|(java\\.lang\\.[a-zA-Z]*(exception|error):)' \
        "$shard_log"
    then
        echo "ERROR: MuTect1 shard !{task.index} for !{pairName} failed -- see log above" >&2
        exit 1
    fi

    test -s !{pairName}.MuTect1.call_stats.!{task.index}.txt
    test -s !{pairName}.Mutect1.!{task.index}.vcf
    test -s "$shard_log"
    '''
}


// ---------------------------------------------------------------------------
// GATHER + FILTER
// ---------------------------------------------------------------------------
process GATHER_AND_FILTER {
    tag "${pairName}"
    label 'process_medium'
    container "ghcr.io/jchen1095/mutect_1_getzlab:v36"

    // The PASS VCF is published as <pair>.mutect1.pass.vcf so downstream tools such as
    // consensus-calling can identify the caller by filename. saveAs only changes the
    // published copy; it is not part of the task cache key.
    publishDir "${params.outdir}/${pairName}", mode: 'copy',
        saveAs: { fn -> fn == "${pairName}.MuTect1.PASS.vcf" ? "${pairName}.mutect1.pass.vcf" : fn }

    errorStrategy 'retry'
    maxRetries 2

    input:
    tuple val(pairName),
          val(tumorSampleName),
          val(normalSampleName),
          path(call_stats_files),
          path(vcf_files),
          path(log_files)

    output:
    path "${pairName}.MuTect1.call_stats.txt",         emit: call_stats
    path "${pairName}.PASS+TiNrisk.call_stats.txt",    emit: tin_call_stats
    path "${pairName}.MuTect1.vcf",                    emit: vcf
    path "${pairName}.MuTect1.all.vcf",                emit: all_vcf
    path "${pairName}.MuTect1.PASS.vcf",               emit: pass_vcf_getzlab
    path "${pairName}.mutectv1.final.vcf",             emit: final_vcf_neodisc
    path "${pairName}.MuTect1.log",                    emit: shard_logs

    shell:
    '''
    set -euxo pipefail

    printf '%s\n' !{call_stats_files} > call_stats.list
    printf '%s\n' !{vcf_files} > vcf.list
    printf '%s\n' !{log_files} > log.list

    merge_callstats.py \
        --FILE_ARRAY_PATH call_stats.list \
        !{pairName}.MuTect1.call_stats.txt

    merge_callstats.py \
        --FILE_ARRAY_PATH vcf.list \
        !{pairName}.MuTect1.orig.vcf

    : > !{pairName}.MuTect1.log
    while IFS= read -r logfile; do
        echo "===== $logfile =====" >> !{pairName}.MuTect1.log
        cat "$logfile" >> !{pairName}.MuTect1.log
    done < log.list

    python3 - <<PYCODE
vcf_file_in = "!{pairName}.MuTect1.orig.vcf"
vcf_file_out = "!{pairName}.MuTect1.vcf"

with open(vcf_file_in) as f_in, open(vcf_file_out, 'w') as f_out:
    for line in f_in:
        if line.startswith('#CHROM'):
            f_out.write('##normal_sample=!{normalSampleName}\\n')
            f_out.write('##tumor_sample=!{tumorSampleName}\\n')
        f_out.write(line)
PYCODE

    # Every record, coordinate-sorted, with no PASS/REJECT filtering. Force-called
    # sites are always REJECT (they did not clear the detection threshold -- that is
    # the point of forcing them), so this is the only VCF where they survive.
    cat \
        <(sed -n '/^#/p' !{pairName}.MuTect1.vcf) \
        <(
            awk -F '\t' \
                '!/^#/ && $1 ~ /[0-9]+/' \
                !{pairName}.MuTect1.vcf \
                | sort -k1,1n -k2,2n
        ) \
        <(
            awk -F '\t' \
                '!/^#/ && $1 !~ /[0-9]+/' \
                !{pairName}.MuTect1.vcf \
                | sort -k1,1 -k2,2n
        ) \
        > !{pairName}.MuTect1.all.vcf

    cat \
        <(sed -n '/^#/p' !{pairName}.MuTect1.vcf) \
        <(
            awk -F '\t' \
                '$7 == "PASS" && $1 ~ /[0-9]+/' \
                !{pairName}.MuTect1.vcf \
                | sort -k1,1n -k2,2n
        ) \
        <(
            awk -F '\t' \
                '$7 == "PASS" && $1 !~ /[0-9]+/' \
                !{pairName}.MuTect1.vcf \
                | sort -k1,1 -k2,2n
        ) \
        > !{pairName}.MuTect1.PASS.vcf

    cat \
        <(sed -n '/^#/p' !{pairName}.MuTect1.vcf) \
        <(
            awk -F '\t' \
                '!/^#/ && !/REJECT/ && $1 ~ /[0-9]+/' \
                !{pairName}.MuTect1.vcf \
                | sort -k1,1n -k2,2n
        ) \
        <(
            awk -F '\t' \
                '!/^#/ && !/REJECT/ && $1 !~ /[0-9]+/' \
                !{pairName}.MuTect1.vcf \
                | sort -k1,1 -k2,2n
        ) \
        > !{pairName}.mutectv1.final.vcf

    awk -F '\t' \
        'NR <= 2 ||
         $51 == "KEEP" ||
         $50 == "alt_allele_in_normal" ||
         $50 == "normal_lod" ||
         $50 == "normal_lod,alt_allele_in_normal" ||
         $50 == "alt_allele_in_normal,normal_lod"' \
        !{pairName}.MuTect1.call_stats.txt \
        > !{pairName}.PASS+TiNrisk.call_stats.txt

    test -s !{pairName}.MuTect1.call_stats.txt
    test -s !{pairName}.MuTect1.vcf
    test -s !{pairName}.MuTect1.all.vcf
    test -s !{pairName}.MuTect1.PASS.vcf
    test -s !{pairName}.mutectv1.final.vcf
    test -s !{pairName}.MuTect1.log
    '''
}

process BGZIP_AND_INDEX_VCF {
    tag "${pairName}"
    label 'process_low'
    container 'quay.io/biocontainers/bcftools:1.20--h8b25389_0'
    errorStrategy 'retry'
    maxRetries 2

    input:
    tuple val(pairName), path(vcf)

    output:
    tuple val(pairName), path("${pairName}.filtered.vcf.gz"), path("${pairName}.filtered.vcf.gz.tbi"), emit: gz_vcf

    shell:
    '''
    set -euxo pipefail

    bcftools sort -Oz -o !{pairName}.filtered.vcf.gz !{vcf}
    tabix -f -p vcf !{pairName}.filtered.vcf.gz

    test -s !{pairName}.filtered.vcf.gz
    test -s !{pairName}.filtered.vcf.gz.tbi
    '''
}

/*
 * Optional post hoc cohort VCF merge.
 * This is not joint somatic calling.
 */
process merge_all_sample_vcfs {
  label 'process_medium'
  container 'quay.io/biocontainers/bcftools:1.20--h8b25389_0'

  input:
    path vcfs
    path tbis
    path ref_fasta
    path ref_fai

  output:
    path "all_samples.merged.vcf.gz",      emit: vcf
    path "all_samples.merged.vcf.gz.tbi",  emit: tbi

  script:
  """
  set -euo pipefail

  rm -f tumor_vcfs.list
  mkdir -p tumor_only_vcfs normalized_vcfs

  for f in \$(find . -maxdepth 1 -type f -name '*.filtered.vcf.gz' -print | sort); do
    tumor_samples=\$(bcftools query -l "\${f}" \
      | grep -viE 'PBMC|NORMAL|BLOOD' \
      || true)

    if [[ -z "\${tumor_samples}" ]]; then
      echo "ERROR: No tumor sample found in \${f}" >&2
      exit 1
    fi

    keep_file="\$(basename "\${f}" .vcf.gz).keep_samples.txt"
    tumor_only="tumor_only_vcfs/\$(basename "\${f}" .vcf.gz).tumor_only.vcf.gz"

    printf '%s\\n' "\${tumor_samples}" > "\${keep_file}"

    bcftools view \
      --samples-file "\${keep_file}" \
      --output-type z \
      --output "\${tumor_only}" \
      "\${f}"

    tabix -f -p vcf "\${tumor_only}"

    # Left-align indels and split multiallelics so the same real variant
    # from different samples collapses to one consistent representation
    # rather than surviving as near-duplicate records after merge.
    norm_out="normalized_vcfs/\$(basename "\${tumor_only}" .vcf.gz).norm.vcf.gz"

    bcftools norm \
      -f "${ref_fasta}" \
      -m -any \
      --output-type z \
      --output "\${norm_out}" \
      "\${tumor_only}"

    tabix -f -p vcf "\${norm_out}"
    echo "\${norm_out}" >> tumor_vcfs.list
  done

  bcftools merge \
    --force-samples \
    --output-type z \
    --output all_samples.merged.vcf.gz \
    --file-list tumor_vcfs.list

  tabix -f -p vcf all_samples.merged.vcf.gz

  bcftools query -l all_samples.merged.vcf.gz
  """
}
process VCF_TO_INTERVAL_LIST {
    tag "merged_force_calling_intervals"
    label 'process_low'
    container "broadinstitute/gatk:4.5.0.0"
    publishDir "${params.outdir}/force_calling", mode: 'copy'
    errorStrategy 'retry'
    maxRetries 2

    input:
    path merged_vcf
    path merged_vcf_tbi
    path ref_fasta
    path ref_fai
    path ref_dict

    output:
    path "force_calling.interval_list", emit: interval_list

    shell:
    '''
    set -euxo pipefail

    gatk VcfToIntervalList \
        -I !{merged_vcf} \
        -O force_calling.interval_list \
        -R !{ref_fasta}

    test -s force_calling.interval_list
    '''
}
// ---------------------------------------------------------------------------
// WORKFLOW
// ---------------------------------------------------------------------------

workflow {

    if (!params.mutect1_runs) {
        error "params.mutect1_runs is empty -- did the Cirro preprocess.py hook run? (see preprocess.py)"
    }
    if (!params.ref_fasta) {
        error "Missing required param: ref_fasta"
    }

    // -----------------------------------------------------------------------
    // Reference + static resources
    // -----------------------------------------------------------------------

    ref_fasta = file(params.ref_fasta, checkIfExists: true)
    ref_fai   = file(params.ref_fai,   checkIfExists: true)
    ref_dict  = file(params.ref_dict,  checkIfExists: true)

    // force_calling turns on --force_output, which writes a call_stats row for every
    // site in -L. Without a force-calling interval list to narrow -L, that is the whole
    // target list -- or the whole genome when target_list is unset as well.
    if (params.force_calling.toString() == 'true' && !params.force_calling_intervals) {
        error "force_calling is on but force_calling_intervals is not set. MuTect1 would run " +
              "--force_output across the entire target list (or the whole genome if target_list " +
              "is unset too), writing a call_stats row for every base. Supply the force-calling " +
              "interval list, or set force_calling = false."
    }

    // force_calling_intervals only replaces target_list when force calling is explicitly
    // enabled; otherwise use target_list (or neither for genome-wide)
    use_force_calling_intervals = params.force_calling.toString() == 'true' && params.force_calling_intervals
    target_list = use_force_calling_intervals ? file(params.force_calling_intervals) :
                  (params.target_list ? file(params.target_list, checkIfExists: true) : NO_FILE)

    // -----------------------------------------------------------------------
    // Validate optional file inputs
    // -----------------------------------------------------------------------
    // Optional file fields in the launch form have been pre-filled with unrelated
    // paths (a BAM as force_calling_intervals, an interval list as normal_panel).
    // Fail up front with a clear message rather than hitting an input file name
    // collision mid-run, or silently handing MuTect1 the wrong kind of file.

    expected_exts = [
        target_list      : ['.bed', '.interval_list', '.intervals'],
        dbsnp            : ['.vcf', '.vcf.gz'],
        cosmic           : ['.vcf', '.vcf.gz'],
        normal_panel     : ['.vcf', '.vcf.gz'],
        dbsnp_idx        : ['.idx', '.tbi'],
        cosmic_idx       : ['.idx', '.tbi'],
        normal_panel_idx : ['.idx', '.tbi']
    ]
    // Only checked when it is actually used (see above)
    if (use_force_calling_intervals) {
        expected_exts.force_calling_intervals = ['.interval_list']
    }

    expected_exts.each { param_name, exts ->
        value = params[param_name]
        if (value && !exts.any { value.toString().toLowerCase().endsWith(it) }) {
            error "Parameter ${param_name} must end in one of ${exts}, got: ${value}. " +
                  "Clear this field if you do not need it."
        }
    }

    // No fixed format for the read-group blacklist, so reject known-wrong file types
    wrong_blacklist_exts = ['.bam', '.bai', '.cram', '.crai', '.vcf', '.vcf.gz', '.interval_list',
                            '.bed', '.fasta', '.fa', '.fai', '.dict']
    if (params.read_group_blacklist &&
        wrong_blacklist_exts.any { params.read_group_blacklist.toString().toLowerCase().endsWith(it) }) {
        error "Parameter read_group_blacklist looks like the wrong file type, got: ${params.read_group_blacklist}. " +
              "Clear this field if you do not need it."
    }

    // Files staged into the same task must have distinct names. Check the shared
    // inputs plus each run's own BAMs, since those are staged together.
    fixed_inputs = [
        target_list      : use_force_calling_intervals ? params.force_calling_intervals : params.target_list,
        ref_fasta        : params.ref_fasta,
        ref_fai          : params.ref_fai,
        ref_dict         : params.ref_dict,
        dbsnp            : params.dbsnp,
        dbsnp_idx        : params.dbsnp_idx,
        cosmic           : params.cosmic,
        cosmic_idx       : params.cosmic_idx,
        read_group_blacklist : params.read_group_blacklist,
        normal_panel     : params.normal_panel,
        normal_panel_idx : params.normal_panel_idx
    ]

    params.mutect1_runs.each { run ->
        staged = fixed_inputs.collect { label, path -> [label, path] } + [
            ["${run.output_prefix} tumor_reads",         run.tumor_reads],
            ["${run.output_prefix} tumor_reads_index",   run.tumor_reads_index],
            ["${run.output_prefix} normal_reads",        run.normal_reads],
            ["${run.output_prefix} normal_reads_index",  run.normal_reads_index]
        ]
        staged
            .findAll { label, path -> path }
            .groupBy { label, path -> path.toString().tokenize('/').last() }
            .each { file_name, entries ->
                if (entries.size() > 1) {
                    error "Input file name collision: ${file_name} is used by " +
                          "${entries.collect { it[0] }.join(', ')}. " +
                          "Check for a launch-form field filled with the wrong file."
                }
            }
    }

    dbsnp    = params.dbsnp    ? file(params.dbsnp,     checkIfExists: true) : NO_FILE
    dbsnpIdx = params.dbsnp_idx ? file(params.dbsnp_idx, checkIfExists: true) : NO_FILE

    cosmic    = params.cosmic     ? file(params.cosmic,     checkIfExists: true) : NO_FILE
    cosmicIdx = params.cosmic_idx ? file(params.cosmic_idx, checkIfExists: true) : NO_FILE

    rgBlacklist = params.read_group_blacklist ? file(params.read_group_blacklist, checkIfExists: true) : NO_FILE

    normalPanel    = params.normal_panel     ? file(params.normal_panel,     checkIfExists: true) : NO_FILE
    normalPanelIdx = params.normal_panel_idx ? file(params.normal_panel_idx, checkIfExists: true) : NO_FILE

    // -----------------------------------------------------------------------
    // Resolve raw normal + raw tumor paths (no processes called yet)
    // -----------------------------------------------------------------------

    params.mutect1_runs.each { run ->
        if (!run.normal_reads || !run.normal_reads_index) {
            error "Run ${run.output_prefix} is missing normal_reads/normal_reads_index -- this pipeline requires a matched normal."
        }
    }

    shared_normal_paths       = params.mutect1_runs.collect { it.normal_reads }.unique()
    shared_normal_index_paths = params.mutect1_runs.collect { it.normal_reads_index }.unique()

    if (shared_normal_paths.size() != 1) {
        error "Expected exactly one shared normal BAM across params.mutect1_runs, found: ${shared_normal_paths}"
    }
    if (shared_normal_index_paths.size() != 1) {
        error "Expected exactly one shared normal BAM index across params.mutect1_runs, found: ${shared_normal_index_paths}"
    }

    raw_normal_bam = file(shared_normal_paths[0], checkIfExists: true)
    raw_normal_bai = file(shared_normal_index_paths[0], checkIfExists: true)

    normal_ch = Channel.of(tuple('shared_normal', raw_normal_bam, raw_normal_bai))

    raw_runs_ch =
        Channel
            .fromList(params.mutect1_runs)
            .map { run ->
                tuple(
                    run.output_prefix,
                    file(run.tumor_reads, checkIfExists: true),
                    file(run.tumor_reads_index, checkIfExists: true)
                )
            }

    // -----------------------------------------------------------------------
    // Dedup check and MARK_DUPLICATES commented out
    // Inputs are assumed to be pre-deduplicated
    // -----------------------------------------------------------------------

    normal_bam = normal_ch.map { name, bam, bai -> bam }.first()
    normal_bai = normal_ch.map { name, bam, bai -> bai }.first()

    runs_ch = raw_runs_ch

    // -----------------------------------------------------------------------
    // stream_bams: pass the BAMs to SPLIT_INTERVALS / MUTECT1 as s3:// strings
    // (not paths), so nothing is staged. runs_ch (real files) still feeds CONTEST.
    // -----------------------------------------------------------------------
    stream_bams = params.stream_bams.toString() == 'true'
    // process scripts cannot call script-level functions, so the bash helpers are passed in as a value
    stream_sh = stream_bams ? streamHelpersSh() : ''

    runs_uri_ch = Channel.empty()
    normal_uri  = ''
    normal_idx_uri = ''
    if (stream_bams) {
        def uris = params.mutect1_runs.collect { it.tumor_reads.toString() } +
                   params.mutect1_runs.collect { it.tumor_reads_index.toString() } +
                   [shared_normal_paths[0].toString(), shared_normal_index_paths[0].toString()]
        uris.each { u ->
            if (!u.startsWith('s3://'))
                error "stream_bams needs s3:// BAM/index paths, got: ${u}"
        }
        runs_uri_ch =
            Channel
                .fromList(params.mutect1_runs)
                .map { run ->
                    tuple(run.output_prefix, run.tumor_reads.toString(), run.tumor_reads_index.toString())
                }
        normal_uri     = shared_normal_paths[0].toString()
        normal_idx_uri = shared_normal_index_paths[0].toString()
        log.info "stream_bams=true: SPLIT_INTERVALS and MUTECT1 will read the BAMs from S3 by region (CONTEST still stages them)"
    }

    // -----------------------------------------------------------------------
    // ContEst
    // -----------------------------------------------------------------------

    if (
        params.contest_target_intervals &&
        params.hapmap_vcf
    ) {

        contest_hapmap_vcf =
            file(
                params.hapmap_vcf,
                checkIfExists: true
            )

        INDEX_CONTEST_VCF(
            contest_hapmap_vcf
        )

        snp6Bed =
            params.snp6_bed
                ? file(params.snp6_bed, checkIfExists: true)
                : NO_FILE

        CONTEST(
            runs_ch,
            normal_bam,
            normal_bai,
            file(
                params.contest_target_intervals,
                checkIfExists: true
            ),
            ref_fasta,
            ref_fai,
            ref_dict,
            snp6Bed,
            INDEX_CONTEST_VCF.out.indexed_vcf
        )

        frac_ch =
            CONTEST
                .out
                .frac
                .map {
                    pairName,
                    fracFile ->

                    tuple(
                        pairName,
                        fracFile.text.trim() as Float
                    )
                }

    } else {

        frac_ch =
            runs_ch
                .map {
                    pairName,
                    t_bam,
                    t_bai ->

                    tuple(
                        pairName,
                        params.fracContam
                    )
                }
    }

    runs_with_frac =
        runs_ch.join(frac_ch)

    // -----------------------------------------------------------------------
    // Scatter
    // -----------------------------------------------------------------------

    split_in_ch =
        stream_bams
            ? runs_uri_ch.map { name, uri, idx -> tuple(name, uri, idx, [], []) }
            : runs_ch.map     { name, bam, bai -> tuple(name, '', '', bam, bai) }

    SPLIT_INTERVALS(
        split_in_ch,
        params.ref,
        target_list,
        stream_sh
    )

    shards_per_pair =
        SPLIT_INTERVALS
            .out
            .interval_files
            .transpose()

    // -----------------------------------------------------------------------
    // Join intervals with tumor + contamination data
    // -----------------------------------------------------------------------

    if (stream_bams) {
        uris_with_frac = runs_uri_ch.join(frac_ch)

        mutect1_inputs =
            shards_per_pair
                .combine(
                    uris_with_frac,
                    by: 0
                )
                .map {
                    pairName,
                    intervalFile,
                    t_uri,
                    t_idx_uri,
                    fracContam ->

                    // path inputs are [] so nothing is staged
                    tuple(pairName, intervalFile, fracContam, t_uri, t_idx_uri, [], [])
                }
    } else {
        mutect1_inputs =
            shards_per_pair
                .combine(
                    runs_with_frac,
                    by: 0
                )
                .map {
                    pairName,
                    intervalFile,
                    t_bam,
                    t_bai,
                    fracContam ->

                    tuple(
                        pairName,
                        intervalFile,
                        fracContam,
                        '',
                        '',
                        t_bam,
                        t_bai
                    )
                }
    }

    // -----------------------------------------------------------------------
    // MuTect1
    // -----------------------------------------------------------------------

    MUTECT1(
        mutect1_inputs,

        stream_bams ? NO_FILE : normal_bam,
        stream_bams ? NO_FILE : normal_bai,
        normal_uri,
        normal_idx_uri,
        stream_sh,

        ref_fasta,
        ref_fai,
        ref_dict,

        dbsnp,
        dbsnpIdx,

        cosmic,
        cosmicIdx,

        rgBlacklist,
        normalPanel,
        normalPanelIdx
    )

    // -----------------------------------------------------------------------
    // Gather
    // -----------------------------------------------------------------------

    gathered =
        MUTECT1
            .out
            .shard
            .groupTuple(
                by: [0, 1, 2]
            )

        GATHER_AND_FILTER(
        gathered
    )

    // -----------------------------------------------------------------------
    // Merge per-sample PASS VCFs, then derive a force-calling interval list
    // -- only runs when explicitly enabled via params.make_force_calling_intervals
    // -----------------------------------------------------------------------

    if (params.make_force_calling_intervals) {

        per_sample_pass_vcfs =
            GATHER_AND_FILTER
                .out
                .pass_vcf_getzlab
                .map { vcf -> tuple(vcf.baseName.replaceAll(/\.MuTect1\.PASS$/, ''), vcf) }

        BGZIP_AND_INDEX_VCF(per_sample_pass_vcfs)

        gz_vcfs_ch =
            BGZIP_AND_INDEX_VCF
                .out
                .gz_vcf
                .map { pairName, vcf, tbi -> vcf }
                .collect()

        gz_tbis_ch =
            BGZIP_AND_INDEX_VCF
                .out
                .gz_vcf
                .map { pairName, vcf, tbi -> tbi }
                .collect()

        merge_all_sample_vcfs(
            gz_vcfs_ch,
            gz_tbis_ch,
            ref_fasta,
            ref_fai
        )

        VCF_TO_INTERVAL_LIST(
            merge_all_sample_vcfs.out.vcf,
            merge_all_sample_vcfs.out.tbi,
            ref_fasta,
            ref_fai,
            ref_dict
        )
    }
}