process ingest_custom_annotations {
    tag "${params.dataset_mode}"
    label "py_medium"

    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "{annotations.tab,metadata_schema.tab,dataset_info.tab}"

    input:
        path custom_fastas    // custom proprietary FASTA[.gz] input file(s)
        path custom_metadata  // optional TSV/CSV/JSONL metadata table (or [])
        path custom_schema    // optional metadata_schema.json (or [])
        path base_annotations // optional UniProt annotations.tab for hybrid mode (or [])

    output:
        path "annotations.tab",     emit: tab                           // final merged/custom annotations table
        path "fragment_ids.list",   emit: fragment_ids                  // fragment accessions extracted from metadata
        path "metadata_schema.tab", emit: metadata_schema, optional: true // flattened schema table when schema JSON provided
        path "dataset_info.tab",    emit: dataset_info                  // provenance key-value summary table

    script:
    // Guard optional inputs and preserve custom regex quoting inside Bash
    def meta_arg   = custom_metadata ? "--metadata \"${custom_metadata}\" --metadata-format \"${params.custom_metadata_format}\"" : ""
    def schema_arg = custom_schema ? "--metadata-schema \"${custom_schema}\" --out-metadata-schema metadata_schema.tab" : ""
    def base_arg   = base_annotations ? "--base-annotations \"${base_annotations}\" --collision-policy \"${params.collision_policy}\"" : ""
    def regex_arg  = params.id_regex ? "--id-regex '${params.id_regex}'" : ""
    """
    # Ingest custom FASTA + metadata and resolve any hybrid-mode accession collisions
    efi_ingest_custom_annotations.py \\
        --fasta ${custom_fastas} \\
        --output annotations.tab \\
        --fragment-ids fragment_ids.list \\
        --out-dataset-info dataset_info.tab \\
        --accession-max-len ${params.accession_max_len} \\
        --id-parser "${params.id_parser}" \\
        --dataset-mode "${params.dataset_mode}" \\
        --dataset-name "${params.dataset_name}" \\
        ${regex_arg} \\
        ${meta_arg} \\
        ${schema_arg} \\
        ${base_arg}
    """
}
