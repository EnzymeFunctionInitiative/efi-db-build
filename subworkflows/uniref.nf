include { parse_uniref } from '../modules/local/parse_uniref'
include { merge_uniref } from '../modules/local/merge_uniref'

workflow UNIREF {
    take:
    ch_uniref_xmls   // tuple(val(tier), path(xml)) for '50' and '90'

    main:
    parse_uniref(ch_uniref_xmls)

    ch_ur50_map = parse_uniref.out.map
        .filter { tier, _f -> tier == '50' }
        .map { _tier, f -> f }

    ch_ur90_map = parse_uniref.out.map
        .filter { tier, _f -> tier == '90' }
        .map { _tier, f -> f }

    merge_uniref(ch_ur50_map, ch_ur90_map)

    emit:
    uniref_tab = merge_uniref.out.tab
    fastas     = parse_uniref.out.fasta   // tuple(val('uniref50'|'uniref90'), path(fasta))
}
