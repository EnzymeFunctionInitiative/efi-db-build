process parse_match_complete {
    tag "match_complete"
    label 'py_xml'
    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "*.tab"

    input:
    path match_xml
    path entry_list
    path tree_file

    output:
    path "PFAM.tab", optional: true, emit: pfam
    path "INTERPRO.tab", optional: true, emit: interpro
    path "NCBIFAM.tab", optional: true, emit: ncbifam
    path "CATHGENE3D.tab", optional: true, emit: cathgene3d
    path "SSF.tab", optional: true, emit: ssf
    path "family_accession.tab", emit: family_accession
    path "interpro_meta.tab", optional: true, emit: interpro_meta
    path "match_names.tsv", emit: match_names

    script:
    def types_arg = entry_list ? "--types \"${entry_list}\"" : ''
    def tree_arg  = tree_file ? "--tree \"${tree_file}\"" : ''
    def meta_arg  = (entry_list && tree_file) ? "--interpro-meta interpro_meta.tab" : ''
    """
    efi_parse_match_complete.py \\
        --input-file "${match_xml}" \\
        --output-dir . \\
        --databases "${params.match_databases}" \\
        --family-accession family_accession.tab \\
        --match-names match_names.tsv \\
        --lcn-mode "${params.lcn_mode}" \\
        ${types_arg} ${tree_arg} ${meta_arg}
    """
}
