from pathlib import Path
import sys
from snakemake.io import multiext

# -----------------------------------------------------------------------------
# HARDCODED CONFIGURATION VALUES (No config.yaml needed!)
# -----------------------------------------------------------------------------
# Define your target SRA accession dataset here
SAMPLES = ["SRR21516335"]  

# Chromosome 22 Reference Paths
REFERENCE_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr22.fa.gz"
REFERENCE_GZ = "genome/chr22.fa.gz"
REFERENCE_FASTA = "genome/chr22.fa"

# Output Directories
ANALYSIS_DIR = Path("analyses")
LOG_DIR = Path("logs")
BENCHMARK_DIR = Path("benchmarks")
GENOME_DIR = Path("genome")

# Conda environment to pull tools from
ANALYSIS_ENV = "cq_test_env"

# Computational Threads
THREADS_HIGH = 4
THREADS_LOW = 1

# Tool Specific Configurations
FASTP_QUAL = 25
BCF_MAX_DEPTH = 2000
BCF_FILTER_NAME = "LowQual"
BCF_FILTER_EXPR = "QUAL<10 || DP<5 || MQ<20.0"
CRAVAT_BUILD = "hg38"
CRAVAT_ANNOTATORS = "civic clinvar pharmgkb"
# -----------------------------------------------------------------------------

shell.executable("/bin/bash")

# Ensure required directories exist right away
for directory in (ANALYSIS_DIR, LOG_DIR / "failures", BENCHMARK_DIR, GENOME_DIR):
    directory.mkdir(parents=True, exist_ok=True)

REFERENCE_FAI = f"{REFERENCE_FASTA}.fai"
REFERENCE_BWA_INDEXES = multiext(REFERENCE_FASTA, ".amb", ".ann", ".bwt", ".pac", ".sa")

RAW_R1 = str(ANALYSIS_DIR / "{sample}" / "{sample}_1.fastq")
RAW_R2 = str(ANALYSIS_DIR / "{sample}" / "{sample}_2.fastq")
RAW_GZ_R1 = str(ANALYSIS_DIR / "{sample}" / "{sample}_1.fastq.gz")
RAW_GZ_R2 = str(ANALYSIS_DIR / "{sample}" / "{sample}_2.fastq.gz")
TRIM_R1 = str(ANALYSIS_DIR / "{sample}" / "{sample}_1.trimmed.fastq.gz")
TRIM_R2 = str(ANALYSIS_DIR / "{sample}" / "{sample}_2.trimmed.fastq.gz")

RAW_FASTQC_R1 = str(ANALYSIS_DIR / "{sample}" / "fastqc_raw" / "{sample}_1_fastqc.html")
RAW_FASTQC_R2 = str(ANALYSIS_DIR / "{sample}" / "fastqc_raw" / "{sample}_2_fastqc.html")
TRIM_FASTQC_R1 = str(ANALYSIS_DIR / "{sample}" / "fastqc_trimmed" / "{sample}_1.trimmed_fastqc.html")
TRIM_FASTQC_R2 = str(ANALYSIS_DIR / "{sample}" / "fastqc_trimmed" / "{sample}_2.trimmed_fastqc.html")

SORTED_BAM = str(ANALYSIS_DIR / "{sample}" / "{sample}.sorted.bam")
MARKDUP_BAM = str(ANALYSIS_DIR / "{sample}" / "{sample}.markdup.bam")
MARKDUP_BAI = str(ANALYSIS_DIR / "{sample}" / "{sample}.markdup.bam.bai")
MARKDUP_METRICS = str(ANALYSIS_DIR / "{sample}" / "{sample}.markdup.metrics.txt")

RAW_BCF = str(ANALYSIS_DIR / "{sample}" / "{sample}.raw.bcf")
FILTERED_BCF = str(ANALYSIS_DIR / "{sample}" / "{sample}.filtered.bcf")
FILTERED_VCF = str(ANALYSIS_DIR / "{sample}" / "{sample}.filtered.vcf")
CRAVAT_SQLITE = str(ANALYSIS_DIR / "{sample}" / "{sample}_annotated.sqlite")

rule all:
    input:
        REFERENCE_FASTA,
        REFERENCE_FAI,
        REFERENCE_BWA_INDEXES,
        expand(MARKDUP_BAM, sample=SAMPLES),
        expand(MARKDUP_BAI, sample=SAMPLES),
        expand(MARKDUP_METRICS, sample=SAMPLES),
        expand(FILTERED_BCF, sample=SAMPLES),
        expand(FILTERED_VCF, sample=SAMPLES),
        expand(CRAVAT_SQLITE, sample=SAMPLES),
        expand(RAW_FASTQC_R1, sample=SAMPLES),
        expand(RAW_FASTQC_R2, sample=SAMPLES),
        expand(TRIM_FASTQC_R1, sample=SAMPLES),
        expand(TRIM_FASTQC_R2, sample=SAMPLES)

rule download_reference:
    output:
        temp(REFERENCE_GZ)
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "download_reference.reference.log")
    benchmark:
        str(BENCHMARK_DIR / "download_reference.reference.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "download_reference.reference.failed"),
        url=REFERENCE_URL
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        mkdir -p "$(dirname "{output}")"
        wget -O "{output}" "{params.url}"
        '''

rule unzip_reference:
    input:
        REFERENCE_GZ
    output:
        REFERENCE_FASTA
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "unzip_reference.reference.log")
    benchmark:
        str(BENCHMARK_DIR / "unzip_reference.reference.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "unzip_reference.reference.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        mkdir -p "$(dirname "{output}")"
        gunzip -c "{input}" > "{output}"
        '''

rule bwa_index_reference:
    input:
        REFERENCE_FASTA
    output:
        multiext(REFERENCE_FASTA, ".amb", ".ann", ".bwt", ".pac", ".sa")
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "bwa_index_reference.reference.log")
    benchmark:
        str(BENCHMARK_DIR / "bwa_index_reference.reference.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "bwa_index_reference.reference.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        bwa index "{input}"
        '''

rule faidx_reference:
    input:
        REFERENCE_FASTA
    output:
        REFERENCE_FAI
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "faidx_reference.reference.log")
    benchmark:
        str(BENCHMARK_DIR / "faidx_reference.reference.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "faidx_reference.reference.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        samtools faidx "{input}"
        '''

rule download_sra:
    output:
        r1=temp(RAW_R1),
        r2=temp(RAW_R2)
    threads:
        THREADS_HIGH
    log:
        str(LOG_DIR / "download_sra.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "download_sra.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "download_sra.{sample}.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        mkdir -p "$(dirname "{output.r1}")"
        fasterq-dump "{wildcards.sample}" --split-files --threads {threads} --outdir "$(dirname "{output.r1}")"
        '''

rule compress_fastqs:
    input:
        r1=RAW_R1,
        r2=RAW_R2
    output:
        r1=RAW_GZ_R1,
        r2=RAW_GZ_R2
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "compress_fastqs.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "compress_fastqs.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "compress_fastqs.{sample}.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        gzip -c "{input.r1}" > "{output.r1}"
        gzip -c "{input.r2}" > "{output.r2}"
        '''

rule fastqc_reads:
    input:
        raw_r1=RAW_GZ_R1,
        raw_r2=RAW_GZ_R2,
        trim_r1=TRIM_R1,
        trim_r2=TRIM_R2
    output:
        raw_r1=RAW_FASTQC_R1,
        raw_r2=RAW_FASTQC_R2,
        trim_r1=TRIM_FASTQC_R1,
        trim_r2=TRIM_FASTQC_R2
    threads:
        THREADS_HIGH
    log:
        str(LOG_DIR / "fastqc_reads.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "fastqc_reads.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "fastqc_reads.{sample}.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        mkdir -p "$(dirname "{output.raw_r1}")" "$(dirname "{output.trim_r1}")"

        fastqc -t {threads} "{input.raw_r1}" "{input.raw_r2}" -o "$(dirname "{output.raw_r1}")"
        fastqc -t {threads} "{input.trim_r1}" "{input.trim_r2}" -o "$(dirname "{output.trim_r1}")"
        '''

rule trim_fastqs:
    input:
        r1=RAW_GZ_R1,
        r2=RAW_GZ_R2
    output:
        r1=temp(TRIM_R1),
        r2=temp(TRIM_R2)
    threads:
        THREADS_HIGH
    log:
        str(LOG_DIR / "trim_fastqs.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "trim_fastqs.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "trim_fastqs.{sample}.failed"),
        cut_right_mean_quality=FASTP_QUAL
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        fastp \
            --thread {threads} \
            --cut_right \
            --cut_right_mean_quality {params.cut_right_mean_quality} \
            --in1 "{input.r1}" \
            --in2 "{input.r2}" \
            --out1 "{output.r1}" \
            --out2 "{output.r2}"
        '''

rule map_and_sort:
    input:
        ref=REFERENCE_FASTA,
        ref_index=multiext(REFERENCE_FASTA, ".amb", ".ann", ".bwt", ".pac", ".sa"),
        ref_fai=REFERENCE_FAI,
        r1=TRIM_R1,
        r2=TRIM_R2
    output:
        temp(SORTED_BAM)
    threads:
        THREADS_HIGH
    log:
        str(LOG_DIR / "map_and_sort.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "map_and_sort.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "map_and_sort.{sample}.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        bwa mem \
            -t {threads} \
            -R '@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}' \
            "{input.ref}" \
            <(gzip -dc "{input.r1}") \
            <(gzip -dc "{input.r2}") \
            | samtools sort -@ {threads} -O bam -o "{output}"
        '''

rule mark_duplicates:
    input:
        bam=SORTED_BAM
    output:
        bam=MARKDUP_BAM,
        metrics=MARKDUP_METRICS
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "mark_duplicates.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "mark_duplicates.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "mark_duplicates.{sample}.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        picard MarkDuplicates \
            I="{input.bam}" \
            O="{output.bam}" \
            M="{output.metrics}" \
            ASSUME_SORT_ORDER=coordinate \
            VALIDATION_STRINGENCY=SILENT
        '''

rule index_markdup_bam:
    input:
        bam=MARKDUP_BAM
    output:
        MARKDUP_BAI
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "index_markdup_bam.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "index_markdup_bam.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "index_markdup_bam.{sample}.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        samtools index -@ {threads} -b "{input.bam}"
        '''

rule call_variants:
    input:
        bam=MARKDUP_BAM,
        bai=MARKDUP_BAI,
        ref=REFERENCE_FASTA
    output:
        temp(RAW_BCF)
    threads:
        THREADS_HIGH
    log:
        str(LOG_DIR / "call_variants.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "call_variants.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "call_variants.{sample}.failed"),
        max_depth=BCF_MAX_DEPTH
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        bcftools mpileup \
            --threads {threads} \
            --max-depth {params.max_depth} \
            -Ou \
            -f "{input.ref}" \
            "{input.bam}" \
            | bcftools call -mv -Ob -o "{output}"
        '''

rule filter_variants:
    input:
        RAW_BCF
    output:
        FILTERED_BCF
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "filter_variants.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "filter_variants.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "filter_variants.{sample}.failed"),
        filter_name=BCF_FILTER_NAME,
        filter_expression=BCF_FILTER_EXPR
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        bcftools filter \
            -s "{params.filter_name}" \
            -e '{params.filter_expression}' \
            -m + \
            -Ob \
            -o "{output}" \
            "{input}"
        '''

rule bcf_to_vcf_for_opencravat:
    input:
        FILTERED_BCF
    output:
        FILTERED_VCF
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "bcf_to_vcf_for_opencravat.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "bcf_to_vcf_for_opencravat.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "bcf_to_vcf_for_opencravat.{sample}.failed")
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        bcftools view -Ov -o "{output}" "{input}"
        '''

rule annotate_variants:
    input:
        vcf=FILTERED_VCF
    output:
        CRAVAT_SQLITE
    threads:
        THREADS_LOW
    log:
        str(LOG_DIR / "annotate_variants.{sample}.log")
    benchmark:
        str(BENCHMARK_DIR / "annotate_variants.{sample}.tsv")
    params:
        failed=str(LOG_DIR / "failures" / "annotate_variants.{sample}.failed"),
        sample_dir=lambda wildcards: str(ANALYSIS_DIR / wildcards.sample),
        run_name=lambda wildcards: f"{wildcards.sample}_annotated",
        genome_build=CRAVAT_BUILD,
        annotators=CRAVAT_ANNOTATORS
    conda:
        ANALYSIS_ENV
    shell:
        r'''
        set +x
        rm -f "{params.failed}"
        trap 'status=$?; if [ $status -ne 0 ]; then mkdir -p "$(dirname "{params.failed}")"; touch "{params.failed}"; fi' EXIT
        exec > >(tee -a "{log}") 2>&1

        mkdir -p "{params.sample_dir}"

        oc_no_email() {{
            printf 'No\n' | oc "$@"
        }}

        oc_no_email run "{input.vcf}" \
            -l "{params.genome_build}" \
            -a {params.annotators} \
            -n "{params.run_name}" \
            -d "{params.sample_dir}"
        '''