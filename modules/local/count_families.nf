process COUNT_FAMILIES {
    tag "${db_name}"
    label 'py_heavy'

    input:
    tuple val(db_name), path(family_tab)
    path uniref_tab
    path pfam_clans_tsv

    output:
    path "family_counts.${db_name}.tab", emit: counts

    script:
    def type_label = (db_name == 'NCBIFAM') ? 'TIGRFAM' : ((db_name == 'CATHGENE3D') ? 'GENE3D' : db_name)
    def ur_arg     = uniref_tab ? "--uniref \"${uniref_tab}\"" : ''
    def clan_arg   = (db_name == 'PFAM' && pfam_clans_tsv) ? "--clans \"${pfam_clans_tsv}\"" : ''
    """
    TMP_DIR="\${TMPDIR:-./tmp_sort}"
    mkdir -p "\${TMP_DIR}"
    efi_count_families.py \\
        --input "${family_tab}" \\
        --output "family_counts.${db_name}.tab" \\
        --type "${type_label}" \\
        --tmpdir "\${TMP_DIR}" \\
        ${ur_arg} ${clan_arg}
    """
}
