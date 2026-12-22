process parse_taxonomy {
    tag "taxonomy"
    label 'py_xml'
    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
    path taxonomy_xml

    output:
    path "taxonomy.tab", emit: tab

    script:
    def root_flag = params.include_taxonomy_root ? '--include-root' : ''
    """
    efi_parse_taxonomy.py \\
        --input "${taxonomy_xml}" \\
        --output taxonomy.tab \\
        ${root_flag}
    """
}
