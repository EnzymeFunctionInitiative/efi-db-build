include { filter_idmapping  } from "../modules/local/filter_idmapping"
include { parse_annotations } from "../modules/local/parse_annotations"
include { parse_taxonomy    } from "../modules/local/parse_taxonomy"


workflow UNIPROT_ANNOTATIONS {
    take:
        dat_files_ch     // Channel wrapping list of UniProtKB .dat[.gz] files
        alphafold_ch     // optional AlphaFold accession_ids.csv (or [])
        hmp_ch           // optional HMP metadata TSV (or [])
        gdna_ch          // optional gDNA taxon ID list (or [])
        taxonomy_xml_ch  // optional ENA/NCBI taxonomy.xml[.gz] (or Channel.empty())
        idmapping_dat_ch // optional UniProt idmapping.dat[.gz] (or Channel.empty())

    main:
        //
        // STEP 1: PARSE UNIPROT ANNOTATIONS & SINGLE-PASS PROTEOMES
        //
        parse_annotations(
            dat_files_ch,
            alphafold_ch,
            hmp_ch,
            gdna_ch
        )

        tabs_ch = parse_annotations.out.tab
            .mix(parse_annotations.out.proteomes)

        //
        // STEP 2: PARSE TAXONOMY & FILTER ID MAPPING (WHEN ENABLED)
        //
        if (params.enable_taxonomy) {
            parse_taxonomy(taxonomy_xml_ch)
            tabs_ch = tabs_ch.mix(parse_taxonomy.out.tab)
        }

        if (params.enable_idmapping) {
            filter_idmapping(idmapping_dat_ch)
            tabs_ch = tabs_ch.mix(filter_idmapping.out.tab)
        }

    emit:
        annotations_tab = parse_annotations.out.tab
        fragment_ids    = parse_annotations.out.fragment_ids
        proteomes_tab   = parse_annotations.out.proteomes
        all_tabs        = tabs_ch
}
