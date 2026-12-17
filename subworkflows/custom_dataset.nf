include { INGEST_CUSTOM_ANNOTATIONS } from '../modules/local/ingest_custom_annotations'

workflow CUSTOM_DATASET {
    take:
    ch_custom_fastas
    ch_custom_metadata
    ch_custom_schema
    ch_base_annotations

    main:
    INGEST_CUSTOM_ANNOTATIONS(
        ch_custom_fastas,
        ch_custom_metadata,
        ch_custom_schema,
        ch_base_annotations
    )

    ch_tabs = INGEST_CUSTOM_ANNOTATIONS.out.tab
        .mix(INGEST_CUSTOM_ANNOTATIONS.out.dataset_info)
        .mix(INGEST_CUSTOM_ANNOTATIONS.out.metadata_schema)

    emit:
    annotations_tab = INGEST_CUSTOM_ANNOTATIONS.out.tab
    fragment_ids    = INGEST_CUSTOM_ANNOTATIONS.out.fragment_ids
    all_tabs        = ch_tabs
}
