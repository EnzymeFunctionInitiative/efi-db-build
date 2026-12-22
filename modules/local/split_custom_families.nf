process SPLIT_CUSTOM_FAMILIES {
    tag "custom_families"
    label 'py_light'
    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "*.tab"

    input:
    path family_accession_tab

    output:
    path "per_db/*.tab", emit: per_db_tabs
    path "family_accession.tab", emit: family_accession

    script:
    """
    mkdir -p per_db
    if [ "${family_accession_tab}" != "family_accession.tab" ]; then
        cp "${family_accession_tab}" family_accession.tab
    fi
    awk -F'\\t' 'NF >= 5 && \$5 != "" { print \$1 "\\t" \$2 "\\t" \$3 "\\t" \$4 > ("per_db/" toupper(\$5) ".tab") }' family_accession.tab
    cp per_db/*.tab . 2>/dev/null || true
    """
}
