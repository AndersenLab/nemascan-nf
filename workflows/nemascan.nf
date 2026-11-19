nextflow.enable.types = true

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { GENOTYPE_MATRIX               } from '../subworkflows/local/genotype_matrix'
include { GWA_MAPPING                   } from '../subworkflows/local/gwa_mapping'
include { FINE_MAPPING                  } from '../subworkflows/local/fine_mapping'
include { MEDIATION                     } from '../subworkflows/local/mediation'
include { GWA_REPORTING                 } from '../subworkflows/local/gwa_reporting'
include { STRING_TO_FILE as STR2FILE_IT } from '../modules/local/string_to_file'
include { STRING_TO_FILE as STR2FILE_H2 } from '../modules/local/string_to_file'
include { COLLECT_VERSIONS              } from '../modules/local/collect_versions'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

record VcfRecord {
    meta: Map
    vcf: Path
    vcf_index: Path
}
record EqtlRecord {
    eqtl: Path
    expression: Path
}
record BroadRecord {
    meta: Map
    trait: Path
    gwa: Path
    qtl: Path
    h2: Path
    independent_tests: Float
}
record FineMapRecord {
    meta: Map
    gwa: Path
}
record MediationRecord {
    meta: Map
    trait: Path
    eqtl: Path
    expression: Path
    genotype_matrix: Path
    medmulti: Path
    medsingle: Path
    genes: Path
}
record ReportRecord {
    trait_name: String
    report: Path
}
record VersionRecord {
    tool: String
    version: String
}
record GitRecord {
    repo: String
    branch: String
    commit: String
}

workflow NEMASCAN {

    take:
    ch_traits: Channel<Path>
    ch_vcf: Channel<VcfRecord>
    ch_imputed_vcf: Channel<VcfRecord>
    ch_annotation: Channel<Path>
    ch_haplotypes: Channel<Path>
    ch_isogroups: Channel<Path>
    ch_eqtl: Channel<EqtlRecord>
    ch_gwa_method: Channel<String>
    ch_git: Channel<GitRecord>

    main:
    genotype_matrix_call = GENOTYPE_MATRIX (
        ch_traits,
        ch_vcf,
        ch_isogroups
    )
    
    ch_filtered_traits  = genotype_matrix_call.traits
    ch_pruned_vcf       = genotype_matrix_call.pruned_vcf
    ch_strains          = genotype_matrix_call.strains
    ch_strain_issues    = genotype_matrix_call.strain_issues
    ch_genotype_matrix  = genotype_matrix_call.genotype_matrix

    if (params.mapping) {
        gwa_mapping_call = GWA_MAPPING (
            ch_filtered_traits,
            ch_pruned_vcf,
            ch_genotype_matrix,
            ch_gwa_method
        )
        ch_broad_gwa     = gwa_mapping_call.broad_gwa
        ch_chrom_numbers = gwa_mapping_call.chromosome_numbers
        ch_independent_tests = STR2FILE_IT(
            ch_broad_gwa
                .map { row -> row.independent_tests }
                .reduce { a, b -> a + b } 
                .map { row -> record(
                    name:"independent_tests.txt",
                    value: "${row}"
                ) }
        )
        ch_h2 = STR2FILE_H2(
            ch_broad_gwa
                .map { row -> row.h2.splitCsv( sep:"\t", header:false ) }
                .map { row -> "${row[0]}\t${row[1]}" }
                .reduce { a, b -> "${a}\n${b}"}
                .map { row -> record(
                    name:"trait_heritability.tsv",
                    value:row
                ) }
        )

        if (params.mapping && params.finemapping) {
            fine_mapping_call = FINE_MAPPING (
                ch_strains,
                ch_imputed_vcf,
                ch_broad_gwa,
                ch_chrom_numbers,
                ch_annotation,
            )
            ch_finemap_gwa = fine_mapping_call.finemap_gwa
            ch_roi_gt      = fine_mapping_call.roi_genotype_matrix
        } else {
            ch_finemap_gwa = channel.empty( )
            ch_roi_gt      = channel.empty( )
        }

        if (params.mapping && params.mediation) {
            ch_med_results = MEDIATION (
                ch_genotype_matrix,
                ch_broad_gwa,
                ch_eqtl
            )
        } else {
            ch_med_results      = channel.empty( )
        }

        if (params.mapping && params.skip_report == false) {
            ch_gwa_report = GWA_REPORTING (
                ch_strain_issues,
                ch_genotype_matrix,
                ch_broad_gwa,
                ch_finemap_gwa,
                ch_roi_gt,
                ch_med_results,
                ch_haplotypes,
                ch_git
                )
        } else {
            ch_gwa_report = channel.empty( )
            ch_independent_tests = channel.value( null )
            ch_h2 = channel.value( null )
        }
        ch_broad_gwa_nomat = ch_broad_gwa
            .map { row -> record(
                meta: row.meta,
                trait: row.trait,
                gwa: row.gwa,
                qtl: row.qtl,
                h2: row.h2,
                independent_tests: row.independent_tests
            )}
    } else {
        ch_broad_gwa_nomat = channel.empty( )
        ch_independent_tests = channel.value( null )
        ch_h2 = channel.value( null )
        ch_finemap_gwa = channel.empty( )
        ch_med_results = channel.empty( )
        ch_gwa_report = channel.empty( )
    }

    // Compile versions of tools used in the workflow
    ch_versions = channel.topic("versions")
        .map { row -> record(row) }
        .map { row -> "${row.tool}\t${row.version}" }
        .collect ( )

    ch_collect_versions = COLLECT_VERSIONS(
        ch_versions
    )


    emit:
    gt_matrix: Channel<Path> = ch_genotype_matrix
    broad_gwa: Channel<BroadRecord>  = ch_broad_gwa_nomat
    independent_tests: Value<Path> = ch_independent_tests
    h2: Value<Path> = ch_h2
    fine_gwa: Channel<FineMapRecord> = ch_finemap_gwa
    med_results: Channel<MediationRecord> = ch_med_results
    gwa_report: Channel<ReportRecord> = ch_gwa_report
    strain_issues: Channel<Path> = ch_strain_issues
    versions: Value<Path> = ch_collect_versions
}


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
