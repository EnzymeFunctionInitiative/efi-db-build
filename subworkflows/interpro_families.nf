include { parse_match_complete  } from '../modules/local/parse_match_complete'
include { split_custom_families } from '../modules/local/split_custom_families'
include { count_families        } from '../modules/local/count_families'
include { build_family_info     } from '../modules/local/build_family_info'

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
        parse_match_complete(ch_match_xml, ch_entry_list, ch_tree_file)

        ch_per_db_tabs = parse_match_complete.out.pfam.map { tuple('PFAM', it) }
            .mix(parse_match_complete.out.interpro.map { tuple('INTERPRO', it) })
            .mix(parse_match_complete.out.ncbifam.map { tuple('NCBIFAM', it) })
            .mix(parse_match_complete.out.cathgene3d.map { tuple('CATHGENE3D', it) })
            .mix(parse_match_complete.out.ssf.map { tuple('SSF', it) })

        ch_match_names = parse_match_complete.out.match_names

        ch_all_tabs = ch_all_tabs
            .mix(parse_match_complete.out.pfam)
            .mix(parse_match_complete.out.interpro)
            .mix(parse_match_complete.out.ncbifam)
            .mix(parse_match_complete.out.cathgene3d)
            .mix(parse_match_complete.out.ssf)
            .mix(parse_match_complete.out.family_accession)
            .mix(parse_match_complete.out.interpro_meta)
    } else {
        split_custom_families(ch_custom_families)
        ch_per_db_tabs = split_custom_families.out.per_db_tabs
            .flatten()
            .map { f -> tuple(f.baseName.toUpperCase(), f) }

        ch_all_tabs = ch_all_tabs
            .mix(split_custom_families.out.per_db_tabs.flatten())
            .mix(split_custom_families.out.family_accession)
    }

    count_families(ch_per_db_tabs, ch_uniref_tab, ch_pfam_clans)

    build_family_info(
        count_families.out.counts.collect(),
        ch_pfam_clans,
        ch_interpro_short,
        ch_interpro_long,
        ch_ncbifam_meta,
        ch_match_names
    )

    ch_all_tabs = ch_all_tabs
        .mix(build_family_info.out.family_info)
        .mix(build_family_info.out.pfam_clans)

    emit:
    family_info = build_family_info.out.family_info
    pfam_clans  = build_family_info.out.pfam_clans
    all_tabs    = ch_all_tabs
}
