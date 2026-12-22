include { merge_uniref } from "../modules/local/merge_uniref"
include { parse_uniref } from "../modules/local/parse_uniref"


workflow UNIREF {
    take:
        uniref_xmls_ch // tuple(val(tier), path(xml)) for UniRef tiers "50" and "90"

    main:
        // Stream both UniRef50 and UniRef90 XMLs into member maps and representative FASTAs
        parse_uniref(uniref_xmls_ch)

        // Split emitted map channel by tier so merge_uniref receives explicit 50 and 90 paths
        ur50_map_ch = parse_uniref.out.map
            .filter { tier, _f -> tier == "50" }
            .map { _tier, f -> f }

        ur90_map_ch = parse_uniref.out.map
            .filter { tier, _f -> tier == "90" }
            .map { _tier, f -> f }

        // Outer-join sorted member maps into unified 3-column uniref.tab
        merge_uniref(ur50_map_ch, ur90_map_ch)

    emit:
        uniref_tab = merge_uniref.out.tab
        fastas     = parse_uniref.out.fasta // tuple(val("uniref50"|"uniref90"), path(fasta))
}
