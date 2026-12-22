process split_custom_families {
    tag "custom_families"
    label "py_light"

    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "*.tab"

    input:
        path family_accession_tab // 5-column custom family_accession.tab (fam, acc, start, end, db_type)

    output:
        path "per_db/*.tab",         emit: per_db_tabs      // split 4-column per-DB tables for family counting
        path "family_accession.tab", emit: family_accession // normalized unified 5-column family table

    script:
    """
    mkdir -p per_db

    # Ensure normalized output filename regardless of custom input filename
    if [ "${family_accession_tab}" != "family_accession.tab" ]; then
        cp "${family_accession_tab}" family_accession.tab
    fi

    # Split 5-column rows into 4-column per_db/<DB>.tab files keyed by column 5 (db_type)
    awk -F'\\t' 'NF >= 5 && \$5 != "" { print \$1 "\\t" \$2 "\\t" \$3 "\\t" \$4 > ("per_db/" toupper(\$5) ".tab") }' family_accession.tab
    cp per_db/*.tab . 2>/dev/null || true
    """
}
