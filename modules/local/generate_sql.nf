process generate_sql {
    tag "generate_sql"
    label 'py_light'
    publishDir "${params.output_dir}/sql", mode: params.publish_mode, pattern: "*.sql"
    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "colors.tab"

    input:
    path output_tabs, stageAs: 'staged_output/*'
    path colors_tab, stageAs: 'staged_output/colors.tab'
    path schema_file

    output:
    path "*.sql", emit: sql_files
    path "colors.tab", emit: colors_tab

    script:
    def unified_flag = params.include_unified_families ? '' : '--no-unified-families'
    def do_mysql  = params.db_type in ['mysql', 'both']
    def do_sqlite = params.db_type in ['sqlite', 'both']
    """
    cp staged_output/colors.tab colors.tab
    if [ "${do_mysql}" = "true" ]; then
        efi_generate_sql.py \\
            --schema "${schema_file}" \\
            --output mysql-createDbAndImportData.sql \\
            --db-type mysql \\
            --data-dir "${params.sql_output_dir}" \\
            --output-dir staged_output \\
            --sql-family-tables "${params.sql_family_tables}" \\
            --accession-max-len ${params.accession_max_len} \\
            ${unified_flag}
    fi

    if [ "${do_sqlite}" = "true" ]; then
        efi_generate_sql.py \\
            --schema "${schema_file}" \\
            --output sqlite-createDbAndImportData.sql \\
            --db-type sqlite \\
            --data-dir "${params.sql_output_dir}" \\
            --output-dir staged_output \\
            --sql-family-tables "${params.sql_family_tables}" \\
            --accession-max-len ${params.accession_max_len} \\
            ${unified_flag}
    fi
    """
}
