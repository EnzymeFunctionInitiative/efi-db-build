process count_families {
    tag "${db_name}"
    label "py_heavy"

    input:
        tuple val(db_name), path(family_tab) // per-database family accession TSV
        path uniref_tab                      // optional merged uniref.tab for seed size counts
        path pfam_clans_tsv                  // optional Pfam-A.clans.tsv (used when db_name == PFAM)

    output:
        path "family_counts.${db_name}.tab", emit: counts // 5-column distinct member and UniRef counts

    script:
    // Normalize NCBIFAM/CATHGENE3D labels to legacy SQL/count family type keys
    def type_label = (db_name == "NCBIFAM")
        ? "TIGRFAM"
        : ((db_name == "CATHGENE3D") ? "GENE3D" : db_name)
    def ur_arg   = uniref_tab ? "--uniref \"${uniref_tab}\"" : ""
    def clan_arg = (db_name == "PFAM" && pfam_clans_tsv) ? "--clans \"${pfam_clans_tsv}\"" : ""
    """
    # Use task TMPDIR when set, falling back to task-local ./tmp_sort for GNU sort
    TMP_DIR="\${TMPDIR:-./tmp_sort}"
    mkdir -p "\${TMP_DIR}"

    # Compute distinct family and clan member counts via external sort
    efi_count_families.py \\
        --input "${family_tab}" \\
        --output "family_counts.${db_name}.tab" \\
        --type "${type_label}" \\
        --tmpdir "\${TMP_DIR}" \\
        ${ur_arg} \\
        ${clan_arg}
    """
}
