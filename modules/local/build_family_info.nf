process build_family_info {
    tag "family_info"
    label "py_light"

    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
        path count_files     // family_counts.<DB>.tab files from count_families
        path pfam_clans_tsv  // optional Pfam-A.clans.tsv metadata
        path interpro_short  // optional InterPro short_names.dat
        path interpro_long   // optional InterPro names.dat
        path ncbifam_meta    // optional NCBIFAM/TIGRFAM metadata TSV
        path match_names_tsv // optional match_names.tsv harvested from match_complete.xml

    output:
        path "family_info.tab", emit: family_info                // unified 6-column family metadata table
        path "PFAM_clans.tab",  emit: pfam_clans, optional: true // Pfam-to-clan mapping when Pfam clans are provided

    script:
    // Guard optional path inputs (passed as empty [] placeholders when absent)
    def pfam_arg   = pfam_clans_tsv  ? "--pfam-clans \"${pfam_clans_tsv}\" --out-pfam-clans PFAM_clans.tab" : ""
    def ip_s_arg   = interpro_short  ? "--interpro-short \"${interpro_short}\"" : ""
    def ip_l_arg   = interpro_long   ? "--interpro-long \"${interpro_long}\"" : ""
    def ncbi_arg   = ncbifam_meta    ? "--ncbifam-meta \"${ncbifam_meta}\"" : ""
    def mnames_arg = match_names_tsv ? "--match-names \"${match_names_tsv}\"" : ""
    def extra_args = params.extra_family_meta
        ? params.extra_family_meta
            .split(",")
            .findAll { it.trim() }
            .collect { "--extra-meta \"${it.trim()}\"" }
            .join(" ")
        : ""
    """
    # Map each staged family_counts.<DB>.tab file to a --counts <DB>=<path> flag
    COUNTS_ARGS=""
    for f in family_counts.*.tab; do
        [ -e "\$f" ] || continue
        db="\${f#family_counts.}"
        db="\${db%.tab}"
        COUNTS_ARGS="\${COUNTS_ARGS} --counts \${db}=\${f}"
    done

    # Assemble family_info.tab (and PFAM_clans.tab when Pfam clan metadata is present)
    efi_build_family_info.py \\
        --family-info-dbs "${params.family_info_dbs}" \\
        --out family_info.tab \\
        \${COUNTS_ARGS} \\
        ${pfam_arg} \\
        ${ip_s_arg} \\
        ${ip_l_arg} \\
        ${ncbi_arg} \\
        ${mnames_arg} \\
        ${extra_args}
    """
}
