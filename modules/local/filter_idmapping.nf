process filter_idmapping {
    tag "idmapping"
    label "py_light"

    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
        path idmapping_dat // UniProt idmapping.dat[.gz] cross-reference dump

    output:
        path "idmapping.tab", emit: tab // filtered 3-column foreign ID mapping table

    script:
    """
    # Retain only foreign_id_type rows enabled by params.idmapping_types
    efi_filter_idmapping.py \\
        --input "${idmapping_dat}" \\
        --output idmapping.tab \\
        --enabled-types "${params.idmapping_types}"
    """
}
