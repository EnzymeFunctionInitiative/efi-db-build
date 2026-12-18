process BUILD_FAMILY_INFO {
    tag "family_info"
    label 'py_light'
    publishDir "${params.output_dir}/output", mode: params.publish_mode

    input:
    path count_files
    path pfam_clans_tsv
    path interpro_short
    path interpro_long
    path ncbifam_meta
    path match_names_tsv

    output:
    path "family_info.tab", emit: family_info
    path "PFAM_clans.tab", optional: true, emit: pfam_clans

    script:
    def pfam_arg   = pfam_clans_tsv ? "--pfam-clans \"${pfam_clans_tsv}\" --out-pfam-clans PFAM_clans.tab" : ''
    def ip_s_arg   = interpro_short ? "--interpro-short \"${interpro_short}\"" : ''
    def ip_l_arg   = interpro_long ? "--interpro-long \"${interpro_long}\"" : ''
    def ncbi_arg   = ncbifam_meta ? "--ncbifam-meta \"${ncbifam_meta}\"" : ''
    def mnames_arg = match_names_tsv ? "--match-names \"${match_names_tsv}\"" : ''
    def extra_arg  = params.extra_family_meta ? params.extra_family_meta.split(',').findAll { it.trim() }.collect { "--extra-meta \"${it.trim()}\"" }.join(' ') : ''
    """
    COUNTS_ARGS=""
    for f in family_counts.*.tab; do
        [ -e "\$f" ] || continue
        db="\${f#family_counts.}"
        db="\${db%.tab}"
        COUNTS_ARGS="\${COUNTS_ARGS} --counts \${db}=\${f}"
    done

    efi_build_family_info.py \\
        --family-info-dbs "${params.family_info_dbs}" \\
        \${COUNTS_ARGS} \\
        --out family_info.tab \\
        ${pfam_arg} ${ip_s_arg} ${ip_l_arg} ${ncbi_arg} ${mnames_arg} ${extra_arg}
    """
}
