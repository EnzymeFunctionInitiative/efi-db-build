process parse_match_complete {
    tag "match_complete"
    label "py_xml"

    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "*.tab"

    input:
        path match_xml  // InterPro match_complete.xml[.gz]
        path entry_list // optional InterPro entry.list (or [])
        path tree_file  // optional InterPro ParentChildTreeFile.txt (or [])

    output:
        path "PFAM.tab",             emit: pfam,             optional: true // Pfam domain-accession table
        path "INTERPRO.tab",         emit: interpro,         optional: true // InterPro hierarchy-enriched table
        path "NCBIFAM.tab",          emit: ncbifam,          optional: true // NCBIFAM/TIGRFAM table
        path "CATHGENE3D.tab",       emit: cathgene3d,       optional: true // CATH-Gene3D table
        path "SSF.tab",              emit: ssf,              optional: true // SUPERFAMILY (SSF) table
        path "family_accession.tab", emit: family_accession                 // unified 5-column family-accession table
        path "interpro_meta.tab",    emit: interpro_meta,    optional: true // InterPro type/parent/leaf metadata
        path "match_names.tsv",      emit: match_names                      // fallback family names harvested from XML

    script:
    // Emit interpro_meta.tab only when both entry.list and tree files are provided
    def types_arg = entry_list ? "--types \"${entry_list}\"" : ""
    def tree_arg  = tree_file ? "--tree \"${tree_file}\"" : ""
    def meta_arg  = (entry_list && tree_file) ? "--interpro-meta interpro_meta.tab" : ""
    """
    # Stream match_complete.xml once to emit legacy per-DB tables, unified table, and match names
    efi_parse_match_complete.py \\
        --input-file "${match_xml}" \\
        --output-dir . \\
        --databases "${params.match_databases}" \\
        --family-accession family_accession.tab \\
        --match-names match_names.tsv \\
        --lcn-mode "${params.lcn_mode}" \\
        ${types_arg} \\
        ${tree_arg} \\
        ${meta_arg}
    """
}
