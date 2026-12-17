include { PARSE_MATCH_COMPLETE  } from '../modules/local/parse_match_complete'
include { SPLIT_CUSTOM_FAMILIES } from '../modules/local/split_custom_families'
include { COUNT_FAMILIES        } from '../modules/local/count_families'
include { BUILD_FAMILY_INFO     } from '../modules/local/build_family_info'

workflow INTERPRO_FAMILIES {
    take:
    use_match_xml
    ch_match_xml
    ch_entry_list
    ch_tree_file
    ch_custom_families
    ch_uniref_tab
    ch_pfam_clans
    ch_interpro_short
    ch_interpro_long
    ch_ncbifam_meta

    main:
    ch_all_tabs = Channel.empty()
    ch_match_names = Channel.value([])

    if (use_match_xml) {
        PARSE_MATCH_COMPLETE(ch_match_xml, ch_entry_list, ch_tree_file)

        ch_per_db_tabs = PARSE_MATCH_COMPLETE.out.pfam.map { tuple('PFAM', it) }
            .mix(PARSE_MATCH_COMPLETE.out.interpro.map { tuple('INTERPRO', it) })
            .mix(PARSE_MATCH_COMPLETE.out.ncbifam.map { tuple('NCBIFAM', it) })
            .mix(PARSE_MATCH_COMPLETE.out.cathgene3d.map { tuple('CATHGENE3D', it) })
            .mix(PARSE_MATCH_COMPLETE.out.ssf.map { tuple('SSF', it) })

        ch_match_names = PARSE_MATCH_COMPLETE.out.match_names

        ch_all_tabs = ch_all_tabs
            .mix(PARSE_MATCH_COMPLETE.out.pfam)
            .mix(PARSE_MATCH_COMPLETE.out.interpro)
            .mix(PARSE_MATCH_COMPLETE.out.ncbifam)
            .mix(PARSE_MATCH_COMPLETE.out.cathgene3d)
            .mix(PARSE_MATCH_COMPLETE.out.ssf)
            .mix(PARSE_MATCH_COMPLETE.out.family_accession)
            .mix(PARSE_MATCH_COMPLETE.out.interpro_meta)
    } else {
        SPLIT_CUSTOM_FAMILIES(ch_custom_families)
        ch_per_db_tabs = SPLIT_CUSTOM_FAMILIES.out.per_db_tabs
            .flatten()
            .map { f -> tuple(f.baseName.toUpperCase(), f) }

        ch_all_tabs = ch_all_tabs
            .mix(SPLIT_CUSTOM_FAMILIES.out.per_db_tabs.flatten())
            .mix(SPLIT_CUSTOM_FAMILIES.out.family_accession)
    }

    COUNT_FAMILIES(ch_per_db_tabs, ch_uniref_tab, ch_pfam_clans)

    BUILD_FAMILY_INFO(
        COUNT_FAMILIES.out.counts.collect(),
        ch_pfam_clans,
        ch_interpro_short,
        ch_interpro_long,
        ch_ncbifam_meta,
        ch_match_names
    )

    ch_all_tabs = ch_all_tabs
        .mix(BUILD_FAMILY_INFO.out.family_info)
        .mix(BUILD_FAMILY_INFO.out.pfam_clans)

    emit:
    family_info = BUILD_FAMILY_INFO.out.family_info
    pfam_clans  = BUILD_FAMILY_INFO.out.pfam_clans
    all_tabs    = ch_all_tabs
}
