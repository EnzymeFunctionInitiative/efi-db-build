process merge_uniref {
    tag "merge_uniref"
    label "py_medium"

    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
        path ur50_tab // 2-column UniRef50 (rep, member) TSV
        path ur90_tab // 2-column UniRef90 (rep, member) TSV

    output:
        path "uniref.tab", emit: tab // outer-joined 3-column (acc, ur50, ur90) table

    script:
    """
    # Use task TMPDIR when set, falling back to task-local ./tmp_sort for GNU sort
    TMP_DIR="\${TMPDIR:-./tmp_sort}"
    mkdir -p "\${TMP_DIR}"

    # Sort both member maps externally by accession and stream outer join
    efi_merge_uniref.py \\
        --ur50 "${ur50_tab}" \\
        --ur90 "${ur90_tab}" \\
        --output uniref.tab \\
        --tmpdir "\${TMP_DIR}"
    """
}
