#! /usr/bin/env nextflow

// Analysis script for DNAharvester pipeline

nextflow.enable.dsl = 2

// Import subworkflows
include { GUNZIP                     } from './modules/local/gunzip/main'
include { INPUT_CHECK                } from './subworkflows/local/input_check/main'
include { BAM_INPUT                  } from './subworkflows/local/bam_input/main'
include { RAW_FASTQ_QC               } from './subworkflows/local/raw_fastq_qc/main'
include { FASTQ_PROCESSING           } from './subworkflows/local/fastq_processing/main'
include { PROCESSED_FASTQ_QC         } from './subworkflows/local/processed_fastq_qc/main'
include { MAPPING                    } from './subworkflows/local/mapping/main'
include { COMPETITIVE_MAPPING        } from './subworkflows/local/competitive_mapping/main'
include { MICROBIAL_SCREENING        } from './subworkflows/local/microbial_screening/main'
include { ITERATIVE_ASSEMBLY         } from './subworkflows/local/iterative_assembly/main'
include { TAXONOMIC_CLASSIFICATION   } from './subworkflows/local/taxonomic_classification/main'
include { REPEAT_CPG_IDENTIFICATION  } from './subworkflows/local/repeat_cpg_identification/main'
include { RAW_BAM_QC                 } from './subworkflows/local/raw_bam_qc/main'
include { BAM_PROCESSING             } from './subworkflows/local/bam_processing/main'
include { PROCESSED_BAM_QC           } from './subworkflows/local/processed_bam_qc/main'
include { SEXING                     } from './subworkflows/local/sexing/main'
include { RANDOM_SAMPLING_BAM        } from './subworkflows/local/random_sampling_bam/main'
include { VARIANT_CALLING_BCFTOOLS   } from './subworkflows/local/variant_calling/variant_calling_bcftools.nf'
include { VARIANT_CALLING_ANGSD      } from './subworkflows/local/variant_calling/variant_calling_angsd.nf'
include { VARIANT_CALLING_DEEPVARIANT } from './subworkflows/local/variant_calling/variant_calling_deepvariant.nf'
include { MAPPING_METRICS            } from './subworkflows/local/mapping_metrics/main'


workflow {

    // Set the workflow name
    def workflow_name = params.workflow_run_name ?: workflow.runName

    // BAM mode: run the BAM-based workflow steps on already processed BAM files
    def bam_input = params.bam_samplesheet ? true : false

    // The primary workflow for the DNAharvester pipeline
    log.info("""
    Running DNAharvester. Workflow run name: $workflow_name
    """)

    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 1. Prepare input channels
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // Channel to collect all software versions
    ch_all_versions = Channel.empty()

    // Input channels for reference genome
    ch_reference_raw = params.reference ?
        Channel.fromPath(params.reference, checkIfExists: true) : Channel.empty()
    // Unzip the gzipped reference genome if it is gzipped
    if (params.reference.endsWith('.gz')) {
        ch_reference = ch_reference_raw
            .map { file -> tuple([id: file.name.replaceAll(/\.gz$/, '')], file) }
            .collect()
        GUNZIP(ch_reference)
        ch_reference = GUNZIP.out.unzip_fasta
    } else {
        ch_reference = ch_reference_raw
            .map { file -> tuple([id: file.name], file) }
            .collect()
    }

    // Input channel for competitive reference genome
    ch_competitive_reference = params.competitive_reference ?
        Channel.fromPath( params.competitive_reference, checkIfExists: true )
        .map { it -> [[id:it.Name], it] }.collect() : Channel.empty()

    ch_reference.subscribe { tuple -> warnIfLarge(tuple[1], "Reference genome")}
    ch_competitive_reference.subscribe { tuple -> warnIfLarge(tuple[1], "Competitive reference genome")}


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 2. INPUT_CHECK, RAW_FASTQ_QC, FASTQ_PROCESSING and PROCESSED_FASTQ_QC
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // INPUT_CHECK
    INPUT_CHECK ( params.samplesheet, params.bam_samplesheet )
    ch_all_versions = ch_all_versions.mix(INPUT_CHECK.out.versions)

    // BAM_INPUT (BAM mode only)
    if ( bam_input ) {
        BAM_INPUT ( INPUT_CHECK.out.bam, ch_reference )
        ch_all_versions = ch_all_versions.mix(BAM_INPUT.out.versions)
    }

    // RAW_FASTQ_QC
    if ( params.raw_fastq_qc.toBoolean() ) {
        RAW_FASTQ_QC ( INPUT_CHECK.out.reads )
        ch_all_versions = ch_all_versions.mix(RAW_FASTQ_QC.out.versions)
    }

    // FASTQ_PROCESSING
    if ( params.fastq_processing.toBoolean() ) {
        FASTQ_PROCESSING (
            INPUT_CHECK.out.reads,
            params.kraken2_database ? file(params.kraken2_database, checkIfExists: true ) : [],
        )
        ch_all_versions = ch_all_versions.mix(FASTQ_PROCESSING.out.versions)
    }

    // PROCESSED_FASTQ_QC
    if ( params.processed_fastq_qc.toBoolean() ) {
        PROCESSED_FASTQ_QC (
            FASTQ_PROCESSING.out.processed_reads,
            FASTQ_PROCESSING.out.fastp_json
        )
        ch_all_versions = ch_all_versions.mix(PROCESSED_FASTQ_QC.out.versions)
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 3. Mapping/Competitive_Mapping
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.mapping.toBoolean() ) {
        // If competitive reference is provided, run competitive mapping. Else, run standard mapping.
        if (params.competitive_reference && file( params.competitive_reference ).exists()) {
            COMPETITIVE_MAPPING (
                    ch_competitive_reference,
                    ch_reference,
                    FASTQ_PROCESSING.out.processed_reads
            )
            ch_all_versions = ch_all_versions.mix(COMPETITIVE_MAPPING.out.versions)
        } else {
            MAPPING (
                ch_reference,
                FASTQ_PROCESSING.out.processed_reads
            )
            ch_all_versions = ch_all_versions.mix(MAPPING.out.versions)
        }
    }

    // Reference genome index used by the downstream analyses
    if ( bam_input ) {
        ch_fai = BAM_INPUT.out.fai
    } else if ( params.mapping.toBoolean() ) {
        ch_fai = params.competitive_reference ? COMPETITIVE_MAPPING.out.target_fai : MAPPING.out.fai
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 4. REPEAT_CPG_IDENTIFICATION
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.repeat_cpg_identification.toBoolean() ) {
        REPEAT_CPG_IDENTIFICATION ( ch_reference )
        ch_all_versions = ch_all_versions.mix(REPEAT_CPG_IDENTIFICATION.out.versions)
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 5. RAW_BAM_QC, BAM_PROCESSING, PROCESSED_BAM_QC
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // RAW_BAM_QC
    if ( params.raw_bam_qc.toBoolean() ) {
        RAW_BAM_QC (
            params.competitive_reference ? ch_competitive_reference : ch_reference,
            params.competitive_reference ? COMPETITIVE_MAPPING.out.target_bam : MAPPING.out.raw_bam,
            params.competitive_reference ? COMPETITIVE_MAPPING.out.target_bai : MAPPING.out.raw_bai
        )
        ch_all_versions = ch_all_versions.mix(RAW_BAM_QC.out.versions)
    }

    // BAM_PROCESSING
    if ( params.bam_processing.toBoolean() ) {
        BAM_PROCESSING (
            params.competitive_reference ? ch_competitive_reference : ch_reference,
            params.competitive_reference ? COMPETITIVE_MAPPING.out.target_bam : MAPPING.out.raw_bam,
            params.competitive_reference ? COMPETITIVE_MAPPING.out.competitive_fai : MAPPING.out.fai
        )
        ch_all_versions = ch_all_versions.mix(BAM_PROCESSING.out.versions)
    }

    // Final BAM files used by RANDOM_SAMPLING_BAM, VARIANT_CALLING and SEXING:
    // input BAM files in BAM mode, otherwise the deduplicated BAM files from BAM_PROCESSING
    if ( bam_input ) {
        ch_final_bam = BAM_INPUT.out.bam
        ch_final_bai = BAM_INPUT.out.bai
    } else if ( params.bam_processing.toBoolean() ) {
        ch_final_bam = BAM_PROCESSING.out.dedup_sample
        ch_final_bai = BAM_PROCESSING.out.dedup_sample_index
    }

    // PROCESSED_BAM_QC

    // Input channel for BED file used to calculate depth for
    // certain genome regions. Use the repeat masked bed file
    // if repeat_cpg_identification is enabled and no custom BED
    // file is provided. If neither is provided, depth is calculated
    // for the entire reference genome.
    ch_intervals = params.intervals ?
        Channel.fromPath(params.intervals, checkIfExists: true)
            .map { it -> [[id: it.name], it] }.collect() :
        (params.repeat_cpg_identification.toBoolean() ?
            REPEAT_CPG_IDENTIFICATION.out.repma_bed :
            Channel.value([[id: 'null'], file('null')]) // Provide null file
        )

    if ( params.processed_bam_qc.toBoolean() ) {
        PROCESSED_BAM_QC (
            params.competitive_reference ? ch_competitive_reference : ch_reference,
            BAM_PROCESSING.out.merged_bam_lib,
            BAM_PROCESSING.out.merged_bam_lib_index,
            BAM_PROCESSING.out.mq_filtered_bam,
            BAM_PROCESSING.out.mq_filtered_index,
            BAM_PROCESSING.out.rm_short_reads_bam,
            BAM_PROCESSING.out.rm_short_reads_index,
            BAM_PROCESSING.out.dedup_lib,
            BAM_PROCESSING.out.dedup_lib_index,
            BAM_PROCESSING.out.merged_bam_sample,
            BAM_PROCESSING.out.merged_bam_sample_index,
            BAM_PROCESSING.out.dedup_sample,
            BAM_PROCESSING.out.dedup_sample_index,
            ch_intervals
        )
        ch_all_versions = ch_all_versions.mix(PROCESSED_BAM_QC.out.versions)
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 6. MAPPING_METRICS
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.mapping_metrics.toBoolean() ) {
        MAPPING_METRICS (
            workflow_name,
            FASTQ_PROCESSING.out.fastp_json,
            RAW_BAM_QC.out.flagstat,
            params.competitive_reference ? COMPETITIVE_MAPPING.out.raw_flagstat : RAW_BAM_QC.out.flagstat,
            params.readlength == "auto" ? PROCESSED_BAM_QC.out.rm_short_reads_bam_flagstat : PROCESSED_BAM_QC.out.mq_filtered_bam_flagstat,
            PROCESSED_BAM_QC.out.dedup_lib_flagstat,
            BAM_PROCESSING.out.dedup_lib,
            PROCESSED_BAM_QC.out.dedup_sample_flagstat,
            BAM_PROCESSING.out.dedup_sample,
            params.competitive_reference ? COMPETITIVE_MAPPING.out.decoy_flagstat : Channel.empty(),
            PROCESSED_BAM_QC.out.dpstats
        )
        ch_all_versions = ch_all_versions.mix(MAPPING_METRICS.out.versions)
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 7. RANDOM_SAMPLING_BAM
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.random_sampling_bam.toBoolean() ) {
        RANDOM_SAMPLING_BAM (
            ch_final_bam,
            ch_reference,
            ch_fai
        )
        ch_all_versions = ch_all_versions.mix(RANDOM_SAMPLING_BAM.out.versions)
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 8. VARIANT_CALLING - BCFTOOLS and ANGSD
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.variant_calling.toBoolean() ) {
        // Collecting processed BAM and BAI files for all samples
        ch_all_dedup_samples = ch_final_bam
            .join(ch_final_bai)
            .map { meta, bam, bai -> tuple([id: workflow_name], bam, bai) }
            .groupTuple()

        // Per-sample (not joint-cohort) BAM/BAI channel for DeepVariant, which calls
        // and filters each sample independently rather than jointly like BCFTOOLS/ANGSD
        ch_per_sample_dedup = ch_final_bam
            .join(ch_final_bai)

        // Input channel for BED file used to restrict variant calling
        // to certain genome regions. Use the repeat masked bed file
        // if repeat_cpg_identification is enabled and no custom BED
        // file is provided. If neither is provided, variants are called
        // for the entire reference genome.
        ch_regions = params.regions ?
            Channel.fromPath(params.regions, checkIfExists: true)
                .map { it -> [[id: it.name], it] }.collect() :
            (params.repeat_cpg_identification.toBoolean() ?
                REPEAT_CPG_IDENTIFICATION.out.repma_bed :
                Channel.value([[id: 'null'], file('null')]) // Provide null file
            )

        // Variant calling with BCFTOOLS
        if ( params.variant_calling_bcftools.toBoolean() ) {
            VARIANT_CALLING_BCFTOOLS (
                ch_all_dedup_samples,
                ch_reference,
                ch_fai,
                ch_regions
            )
            ch_all_versions = ch_all_versions.mix(VARIANT_CALLING_BCFTOOLS.out.versions)
        }
        // Variant calling with ANGSD
        if ( params.variant_calling_angsd.toBoolean() ) {
            VARIANT_CALLING_ANGSD (
                ch_all_dedup_samples,
                ch_reference,
                ch_fai,
                ch_regions
            )
            ch_all_versions = ch_all_versions.mix(VARIANT_CALLING_ANGSD.out.versions)
        }
        // Variant calling with DeepVariant (per sample - see note on ch_per_sample_dedup above)
        if ( params.variant_calling_deepvariant.toBoolean() ) {
            VARIANT_CALLING_DEEPVARIANT (
                ch_per_sample_dedup,
                ch_reference,
                ch_fai
            )
            ch_all_versions = ch_all_versions.mix(VARIANT_CALLING_DEEPVARIANT.out.versions)
        }
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 9. ITERATIVE_ASSEMBLY
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.iterative_assembly.toBoolean() ) {
        ch_mt_reference = Channel.fromPath( params.mtDNA_reference, checkIfExists: true )
                .map { it -> [[id:it.Name], it] }.collect()

        ITERATIVE_ASSEMBLY (FASTQ_PROCESSING.out.processed_reads, ch_mt_reference)
        ch_all_versions = ch_all_versions.mix(ITERATIVE_ASSEMBLY.out.versions)
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 10. TAXONOMIC_CLASSIFICATION
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.taxonomic_classification.toBoolean() ) {
        ch_reference_database = Channel.fromPath( params.tc_reference_database, checkIfExists: true )
            .map { it -> [[id:it.Name], it] }.collect()

        TAXONOMIC_CLASSIFICATION (ch_reference_database, FASTQ_PROCESSING.out.processed_reads, workflow_name)
        ch_all_versions = ch_all_versions.mix(TAXONOMIC_CLASSIFICATION.out.versions)
    }


    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 11. MICROBIAL_SCREENING
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.microbial_screening.toBoolean() ) {
        ch_ms_reference = Channel.fromPath ( params.ms_reference_database, checkIfExists: true )
            .map { it -> [[id:it.Name], it] }.collect()

        MICROBIAL_SCREENING (
            params.competitive_reference ? COMPETITIVE_MAPPING.out.target_bam : MAPPING.out.raw_bam,
            ch_ms_reference
        )
        ch_all_versions = ch_all_versions.mix(MICROBIAL_SCREENING.out.versions)
    }

    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
    // 12. SEXING
    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    if ( params.sexing.toBoolean() ) {
        SEXING (
            workflow_name,
            ch_final_bam
        )
        ch_all_versions = ch_all_versions.mix(SEXING.out.versions)
    }

    ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

    // output software versions
    ch_all_versions.collectFile(name: "versions.yml", storeDir: "${params.outdir}")

    workflow.onComplete = {
        if( workflow.success ){
            log.info("""
            Thank you for using DNAharvester.

            Results are located in the folder: $params.outdir
            """)
        } else {
            log.info("""
            The pipeline completed unsuccessfully.

            Please read the error message. If you need help to solve your issue,
            feel free to reach out via slack or by opening an issue at
            https://github.com/NBISweden/DNAharvester/issues.
            """)
        }
    }
}


// Warn if a reference genome is larger than 20GB
def warnIfLarge(file, label) {
    if (file.size() > 20L * 1024 * 1024 * 1024) {
        log.warn """
        ${label} '${file.name}' is larger than 20GB. This might take a long time to process.
        Consider increasing resources for indexing and mapping in the `config/<cluster_name>.config` file.
        However, Pipeline will continue with the current settings.
        """
    }
}
