process PREPROCESS {
    label 'process_low'
    tag "${config_json.baseName}"
    publishDir "${params.outdir}/long_format", mode: 'copy'

    input:
    // data_files: the tables the config reads by absolute path. Declared as inputs
    // so container engines mount them; the script still reads the config's paths.
    tuple path(config_json), path(data_files, stageAs: 'inputs/?/*')
    path sample_list

    output:
    tuple path(config_json), path("*.long.tsv"), emit: with_config
    path "preprocess_report_${config_json.baseName}.txt", emit: report, optional: true

    script:
    def sl_arg = sample_list ? "--sample_list ${sample_list}" : ''
    """
    preprocess.py \\
        --config ${config_json} \\
        --output_dir . \\
        ${sl_arg}
    """

    stub:
    """
    touch ${config_json.baseName}.long.tsv
    """
}
