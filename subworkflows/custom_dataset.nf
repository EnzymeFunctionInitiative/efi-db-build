include { ingest_custom_annotations } from "../modules/local/ingest_custom_annotations"


workflow CUSTOM_DATASET {
    take:
        custom_fastas_ch    // Channel wrapping list of custom proprietary FASTA[.gz] files
        custom_metadata_ch  // optional TSV/CSV/JSONL metadata file (or [])
        custom_schema_ch    // optional metadata_schema.json (or [])
        base_annotations_ch // optional UniProt annotations.tab in hybrid mode (or [])

    main:
        // Ingest custom sequences + metadata and resolve any hybrid-mode accession collisions
        ingest_custom_annotations(
            custom_fastas_ch,
            custom_metadata_ch,
            custom_schema_ch,
            base_annotations_ch
        )

        // Collect all emitted custom annotation and provenance tables for SQL import
        tabs_ch = ingest_custom_annotations.out.tab
            .mix(ingest_custom_annotations.out.dataset_info)
            .mix(ingest_custom_annotations.out.metadata_schema)

    emit:
        annotations_tab = ingest_custom_annotations.out.tab
        fragment_ids    = ingest_custom_annotations.out.fragment_ids
        all_tabs        = tabs_ch
}
