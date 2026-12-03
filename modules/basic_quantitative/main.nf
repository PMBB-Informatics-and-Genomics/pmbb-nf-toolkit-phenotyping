process BASIC_QUANTITATIVE {
    label 'process_low'
    tag "${config_json.baseName}"
    publishDir "${params.outdir}/phenotypes", mode: 'copy',
        saveAs: { it.endsWith('.manifest.tsv') ? null : it }

    input:
    tuple path(config_json), path(long_tsv)

    output:
    path "*.quant.tsv",             emit: result
    path "*.manifest.tsv",          emit: manifest
    path "quantitative_report.txt", emit: report, optional: true

    script:
    def name = config_json.baseName
    """
    basic_quantitative.py \\
        --input   ${long_tsv} \\
        --config  ${config_json} \\
        --output  ${name}.quant.tsv \\
        --report  quantitative_report.txt

    phenotype_manifest.py \\
        --result  ${name}.quant.tsv \\
        --config  ${config_json} \\
        --output  ${name}.manifest.tsv
    """

    stub:
    def name = config_json.baseName
    """
    touch ${name}.quant.tsv
    printf 'column_name\\tphenotype\\tdata_type\\tcode\\twarnings\\n' > ${name}.manifest.tsv
    """
}
