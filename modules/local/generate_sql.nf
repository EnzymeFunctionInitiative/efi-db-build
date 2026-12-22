process generate_sql {
    tag "generate_sql"
    label "py_light"

    publishDir "${params.output_dir}/sql",    mode: params.publish_mode, pattern: "*.sql"
    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "colors.tab"

    input:
        path output_tabs, stageAs: "staged_output/*"          // published .tab files collected for table auto-discovery
        path colors_tab,  stageAs: "staged_output/colors.tab" // static colors.tab asset staged alongside tables
        path schema_file                                      // schemas/efi_tables.json DDL definition

    output:
        path "*.sql",      emit: sql_files  // generated MySQL and/or SQLite DDL + load scripts
        path "colors.tab", emit: colors_tab // staged colors.tab forwarded to output directory

    script:
    // Resolve dialect flags and whether unified family tables are included
    def unified_flag = params.include_unified_families ? "" : "--no-unified-families"
    def do_mysql     = params.db_type in ["mysql", "both"]
    def do_sqlite    = params.db_type in ["sqlite", "both"]
    """
    # Publish colors.tab alongside SQL output tables
    cp staged_output/colors.tab colors.tab

    # Emit MySQL DDL + LOAD DATA LOCAL INFILE script when enabled
    if [ "${do_mysql}" = "true" ]; then
        efi_generate_sql.py \\
            --schema "${schema_file}" \\
            --output mysql-createDbAndImportData.sql \\
            --output-dir staged_output \\
            --db-type mysql \\
            --data-dir "${params.sql_output_dir}" \\
            --sql-family-tables "${params.sql_family_tables}" \\
            --accession-max-len ${params.accession_max_len} \\
            ${unified_flag}
    fi

    # Emit SQLite DDL + .import script when enabled
    if [ "${do_sqlite}" = "true" ]; then
        efi_generate_sql.py \\
            --schema "${schema_file}" \\
            --output sqlite-createDbAndImportData.sql \\
            --output-dir staged_output \\
            --db-type sqlite \\
            --data-dir "${params.sql_output_dir}" \\
            --sql-family-tables "${params.sql_family_tables}" \\
            --accession-max-len ${params.accession_max_len} \\
            ${unified_flag}
    fi
    """
}
