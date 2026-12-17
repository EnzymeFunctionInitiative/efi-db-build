include { PARSE_TAXONOMY    } from '../modules/local/parse_taxonomy'
include { FILTER_IDMAPPING  } from '../modules/local/filter_idmapping'
include { PARSE_ANNOTATIONS } from '../modules/local/parse_annotations'

workflow UNIPROT_ANNOTATIONS {
    take:
    ch_dat_files
    ch_alphafold
    ch_hmp
    ch_gdna
    ch_taxonomy_xml
    ch_idmapping_dat

    main:
    PARSE_ANNOTATIONS(ch_dat_files, ch_alphafold, ch_hmp, ch_gdna)

    ch_tabs = PARSE_ANNOTATIONS.out.tab.mix(PARSE_ANNOTATIONS.out.proteomes)

    if (params.enable_taxonomy) {
        PARSE_TAXONOMY(ch_taxonomy_xml)
        ch_tabs = ch_tabs.mix(PARSE_TAXONOMY.out.tab)
    }

    if (params.enable_idmapping) {
        FILTER_IDMAPPING(ch_idmapping_dat)
        ch_tabs = ch_tabs.mix(FILTER_IDMAPPING.out.tab)
    }

    emit:
    annotations_tab = PARSE_ANNOTATIONS.out.tab
    fragment_ids    = PARSE_ANNOTATIONS.out.fragment_ids
    proteomes_tab   = PARSE_ANNOTATIONS.out.proteomes
    all_tabs        = ch_tabs
}
