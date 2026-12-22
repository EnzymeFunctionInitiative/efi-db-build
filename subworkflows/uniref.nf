include { PARSE_UNIREF } from '../modules/local/parse_uniref'
include { MERGE_UNIREF } from '../modules/local/merge_uniref'

workflow UNIREF {
    take:
    ch_uniref_xmls   // tuple(val(tier), path(xml)) for '50' and '90'

    main:
    PARSE_UNIREF(ch_uniref_xmls)

    ch_ur50_map = PARSE_UNIREF.out.map
        .filter { tier, _f -> tier == '50' }
        .map { _tier, f -> f }

    ch_ur90_map = PARSE_UNIREF.out.map
        .filter { tier, _f -> tier == '90' }
        .map { _tier, f -> f }

    MERGE_UNIREF(ch_ur50_map, ch_ur90_map)

    emit:
    uniref_tab = MERGE_UNIREF.out.tab
    fastas     = PARSE_UNIREF.out.fasta   // tuple(val('uniref50'|'uniref90'), path(fasta))
}
