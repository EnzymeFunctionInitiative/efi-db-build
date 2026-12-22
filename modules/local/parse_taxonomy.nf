process parse_taxonomy {
    tag "taxonomy"
    label "py_xml"

    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
        path taxonomy_xml // ENA/NCBI taxonomy.xml[.gz] dump

    output:
        path "taxonomy.tab", emit: tab // 9-column lineage table for SQL import

    script:
    // Control inclusion of root nodes with empty <lineage> independently of verbosity
    def root_flag = params.include_taxonomy_root ? "--include-root" : ""
    """
    # Stream taxonomy.xml and emit sorted 9-column taxonomy.tab
    efi_parse_taxonomy.py \\
        --input "${taxonomy_xml}" \\
        --output taxonomy.tab \\
        ${root_flag}
    """
}
