process FILTER_IDMAPPING {
    tag "idmapping"
    label 'py_light'
    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
    path idmapping_dat

    output:
    path "idmapping.tab", emit: tab

    script:
    """
    efi_filter_idmapping.py \\
        --input "${idmapping_dat}" \\
        --output idmapping.tab \\
        --enabled-types "${params.idmapping_types}"
    """
}
