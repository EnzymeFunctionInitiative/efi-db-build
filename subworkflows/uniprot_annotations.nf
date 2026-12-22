include { parse_taxonomy    } from '../modules/local/parse_taxonomy'
include { filter_idmapping  } from '../modules/local/filter_idmapping'
include { parse_annotations } from '../modules/local/parse_annotations'

workflow UNIPROT_ANNOTATIONS {
    take:
    ch_dat_files
    ch_alphafold
    ch_hmp
    ch_gdna
    ch_taxonomy_xml
    ch_idmapping_dat

    main:
    parse_annotations(ch_dat_files, ch_alphafold, ch_hmp, ch_gdna)

    ch_tabs = parse_annotations.out.tab.mix(parse_annotations.out.proteomes)

    if (params.enable_taxonomy) {
        parse_taxonomy(ch_taxonomy_xml)
        ch_tabs = ch_tabs.mix(parse_taxonomy.out.tab)
    }

    if (params.enable_idmapping) {
        filter_idmapping(ch_idmapping_dat)
        ch_tabs = ch_tabs.mix(filter_idmapping.out.tab)
    }

    emit:
    annotations_tab = parse_annotations.out.tab
    fragment_ids    = parse_annotations.out.fragment_ids
    proteomes_tab   = parse_annotations.out.proteomes
    all_tabs        = ch_tabs
}
