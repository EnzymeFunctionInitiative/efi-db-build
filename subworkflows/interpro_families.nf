include { build_family_info     } from "../modules/local/build_family_info"
include { count_families        } from "../modules/local/count_families"
include { parse_match_complete  } from "../modules/local/parse_match_complete"
include { split_custom_families } from "../modules/local/split_custom_families"


workflow INTERPRO_FAMILIES {
    take:
        use_match_xml       // boolean: true to parse match_complete.xml, false to use custom_families_ch
        match_xml_ch        // InterPro match_complete.xml[.gz] (or [] when unused)
        entry_list_ch       // optional InterPro entry.list (or [])
        tree_file_ch        // optional InterPro ParentChildTreeFile.txt (or [])
        custom_families_ch  // optional 5-column custom family_accession.tab (or [])
        uniref_tab_ch       // optional uniref.tab for UniRef50/90 family size counts (or [])
        pfam_clans_ch       // optional Pfam-A.clans.tsv[.gz] (or [])
        interpro_short_ch   // optional InterPro short_names.dat (or [])
        interpro_long_ch    // optional InterPro names.dat (or [])
        ncbifam_meta_ch     // optional NCBIFAM/TIGRFAM metadata TSV (or [])

    main:
        //
        // STEP 1: EXTRACT PER-DATABASE FAMILY TABLES
        //
        if (use_match_xml) {
            parse_match_complete(
                match_xml_ch,
                entry_list_ch,
                tree_file_ch
            )

            // Tag each per-database table with its DB key for parallel counting
            per_db_tabs_ch = parse_match_complete.out.pfam
                .map { f -> tuple("PFAM", f) }
                .mix(parse_match_complete.out.interpro.map { f -> tuple("INTERPRO", f) })
                .mix(parse_match_complete.out.ncbifam.map { f -> tuple("NCBIFAM", f) })
                .mix(parse_match_complete.out.cathgene3d.map { f -> tuple("CATHGENE3D", f) })
                .mix(parse_match_complete.out.ssf.map { f -> tuple("SSF", f) })

            match_names_ch = parse_match_complete.out.match_names

            family_tabs_ch = parse_match_complete.out.pfam
                .mix(parse_match_complete.out.interpro)
                .mix(parse_match_complete.out.ncbifam)
                .mix(parse_match_complete.out.cathgene3d)
                .mix(parse_match_complete.out.ssf)
                .mix(parse_match_complete.out.family_accession)
                .mix(parse_match_complete.out.interpro_meta)
        } else {
            split_custom_families(custom_families_ch)

            // Derive each DB key from the split filename (e.g. PFAM.tab -> PFAM)
            per_db_tabs_ch = split_custom_families.out.per_db_tabs
                .flatten()
                .map { f -> tuple(f.baseName.toUpperCase(), f) }

            match_names_ch = Channel.value([])

            family_tabs_ch = split_custom_families.out.per_db_tabs
                .flatten()
                .mix(split_custom_families.out.family_accession)
        }

        //
        // STEP 2: COUNT FAMILY & CLAN MEMBERSHIPS
        //
        count_families(
            per_db_tabs_ch,
            uniref_tab_ch,
            pfam_clans_ch
        )

        // Collect all per-DB count files into a single value channel for family_info assembly
        count_files_ch = count_families.out.counts.collect()

        //
        // STEP 3: BUILD UNIFIED FAMILY_INFO & PFAM_CLANS TABLES
        //
        build_family_info(
            count_files_ch,
            pfam_clans_ch,
            interpro_short_ch,
            interpro_long_ch,
            ncbifam_meta_ch,
            match_names_ch
        )

        // Combine all family-related .tab outputs for downstream SQL generation
        all_tabs_ch = family_tabs_ch
            .mix(build_family_info.out.family_info)
            .mix(build_family_info.out.pfam_clans)

    emit:
        family_info = build_family_info.out.family_info
        pfam_clans  = build_family_info.out.pfam_clans
        all_tabs    = all_tabs_ch
}
