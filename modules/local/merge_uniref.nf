process MERGE_UNIREF {
    tag "merge_uniref"
    label 'py_medium'
    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
    path ur50_tab
    path ur90_tab

    output:
    path "uniref.tab", emit: tab

    script:
    """
    TMP_DIR="\${TMPDIR:-./tmp_sort}"
    mkdir -p "\${TMP_DIR}"
    efi_merge_uniref.py \\
        --ur50 "${ur50_tab}" \\
        --ur90 "${ur90_tab}" \\
        --output uniref.tab \\
        --tmpdir "\${TMP_DIR}"
    """
}
