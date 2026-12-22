include { ingest_custom_annotations } from '../modules/local/ingest_custom_annotations'

workflow CUSTOM_DATASET {
    take:
    ch_custom_fastas
    ch_custom_metadata
    ch_custom_schema
    ch_base_annotations

    main:
    ingest_custom_annotations(
        ch_custom_fastas,
        ch_custom_metadata,
        ch_custom_schema,
        ch_base_annotations
    )

    ch_tabs = ingest_custom_annotations.out.tab
        .mix(ingest_custom_annotations.out.dataset_info)
        .mix(ingest_custom_annotations.out.metadata_schema)

    emit:
    annotations_tab = ingest_custom_annotations.out.tab
    fragment_ids    = ingest_custom_annotations.out.fragment_ids
    all_tabs        = ch_tabs
}
