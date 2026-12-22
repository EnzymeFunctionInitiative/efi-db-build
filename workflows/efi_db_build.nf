include { generate_sql        } from "../modules/local/generate_sql"
include { CUSTOM_DATASET      } from "../subworkflows/custom_dataset"
include { INTERPRO_FAMILIES   } from "../subworkflows/interpro_families"
include { SEQUENCE_DBS        } from "../subworkflows/sequence_dbs"
include { UNIPROT_ANNOTATIONS } from "../subworkflows/uniprot_annotations"
include { UNIREF              } from "../subworkflows/uniref"


def resolveInput(override, baseDir, candidates, required = false) {
    // Resolve an input file from an explicit override or ordered candidate names under baseDir.
    // Throws a descriptive Nextflow error when required == true and no file exists;
    // returns null for missing optional files so optCh() can emit [].
    if (override) {
        return file(override, checkIfExists: true)
    }

    for (c in candidates) {
        def f = file("${baseDir}/${c}")
        if (f.exists()) {
            return f
        }
    }

    if (required) {
        error "Required input file not found in '${baseDir}' (tried: ${candidates.join(', ')})"
    }

    return null
}


def optCh(f) {
    // Wrap an optional file into a reusable value channel, or [] as Nextflow's empty-path placeholder.
    return f ? Channel.value(f) : Channel.value([])
}


workflow EFI_DB_BUILD {
    def mode = params.dataset_mode?.toString()?.toLowerCase()
    if (!(mode in ["uniprot", "custom", "hybrid"])) {
        error "Unsupported dataset_mode '${params.dataset_mode}'. Expected: uniprot, custom, or hybrid."
    }

    all_tabs_ch        = Channel.empty()
    combined_fastas_ch = Channel.empty()
    uniref_fastas_ch   = Channel.empty()
    uniref_tab_ch      = Channel.value([])

    //
    // STEP 1: ANNOTATIONS, TAXONOMY, AND ID MAPPING (UNIPROT / CUSTOM / HYBRID)
    //
    def uniprot_dat_files   = []
    def uniprot_fasta_files = []
    base_anno_ch            = Channel.value([])
    frag_ids_ch             = Channel.empty()

    if (mode in ["uniprot", "hybrid"]) {
        def trembl_dat = resolveInput(params.uniprot_trembl_dat, params.input_dir, ["uniprot_trembl.dat.gz", "uniprot_trembl.dat"], true)
        def sprot_dat  = resolveInput(params.uniprot_sprot_dat,  params.input_dir, ["uniprot_sprot.dat.gz",  "uniprot_sprot.dat"],  true)
        uniprot_dat_files = [trembl_dat, sprot_dat]

        def trembl_fa = resolveInput(params.uniprot_trembl_fasta, params.input_dir, ["uniprot_trembl.fasta.gz", "uniprot_trembl.fasta"], true)
        def sprot_fa  = resolveInput(params.uniprot_sprot_fasta,  params.input_dir, ["uniprot_sprot.fasta.gz",  "uniprot_sprot.fasta"],  true)
        uniprot_fasta_files = [trembl_fa, sprot_fa]

        def af_file   = resolveInput(params.alphafold_csv, params.input_dir, ["accession_ids.csv"], false)
        def hmp_file  = resolveInput(params.hmp_tab,       params.input_dir, ["hmp.tab"],           false)
        def gdna_file = resolveInput(params.gdna_tab,      params.input_dir, ["gdna.tab"],          false)

        def tax_xml = params.enable_taxonomy
            ? resolveInput(params.taxonomy_xml, params.input_dir, ["taxonomy.xml.gz", "taxonomy.xml"], true)
            : null
        def idmap_dat = params.enable_idmapping
            ? resolveInput(params.idmapping_dat, params.input_dir, ["idmapping.dat.gz", "idmapping.dat"], true)
            : null

        UNIPROT_ANNOTATIONS(
            Channel.value(uniprot_dat_files),
            optCh(af_file),
            optCh(hmp_file),
            optCh(gdna_file),
            tax_xml ? Channel.value(tax_xml) : Channel.empty(),
            idmap_dat ? Channel.value(idmap_dat) : Channel.empty()
        )

        if (mode == "uniprot") {
            all_tabs_ch = all_tabs_ch.mix(UNIPROT_ANNOTATIONS.out.all_tabs)
            frag_ids_ch = UNIPROT_ANNOTATIONS.out.fragment_ids
        } else {
            // In hybrid mode, pass UniProt annotations.tab to CUSTOM_DATASET to merge and resolve collisions
            base_anno_ch = UNIPROT_ANNOTATIONS.out.annotations_tab
            all_tabs_ch = all_tabs_ch.mix(
                UNIPROT_ANNOTATIONS.out.all_tabs.filter { it.name != "annotations.tab" }
            )
        }
    }

    if (mode in ["custom", "hybrid"]) {
        if (!params.custom_fasta) {
            error "params.custom_fasta is required when dataset_mode is '${mode}'."
        }

        def custom_fa_list = params.custom_fasta
            .toString()
            .split(",")
            .collect { file(it.trim(), checkIfExists: true) }
        def custom_meta   = params.custom_metadata ? file(params.custom_metadata, checkIfExists: true) : null
        def custom_schema = params.custom_metadata_schema ? file(params.custom_metadata_schema, checkIfExists: true) : null

        CUSTOM_DATASET(
            Channel.value(custom_fa_list),
            optCh(custom_meta),
            optCh(custom_schema),
            base_anno_ch
        )

        all_tabs_ch = all_tabs_ch.mix(CUSTOM_DATASET.out.all_tabs)
        frag_ids_ch = CUSTOM_DATASET.out.fragment_ids

        def combined_list = (mode == "hybrid") ? (uniprot_fasta_files + custom_fa_list) : custom_fa_list
        combined_fastas_ch = Channel.value(tuple("combined", combined_list))

        if (mode == "custom") {
            if (params.enable_taxonomy && params.custom_taxonomy_tab) {
                all_tabs_ch = all_tabs_ch.mix(Channel.value(file(params.custom_taxonomy_tab, checkIfExists: true)))
            }
            if (params.enable_idmapping && params.custom_idmapping_tab) {
                all_tabs_ch = all_tabs_ch.mix(Channel.value(file(params.custom_idmapping_tab, checkIfExists: true)))
            }
        }
    } else {
        combined_fastas_ch = Channel.value(tuple("combined", uniprot_fasta_files))
    }

    //
    // STEP 2: UNIREF50 / UNIREF90 CLUSTERING
    //
    if (params.enable_uniref) {
        if (params.custom_uniref_tab) {
            def cur = file(params.custom_uniref_tab, checkIfExists: true)
            uniref_tab_ch = Channel.value(cur)
            all_tabs_ch = all_tabs_ch.mix(Channel.value(cur))
        } else {
            def ur50_xml = resolveInput(params.uniref50_xml, params.input_dir, ["uniref50.xml.gz", "uniref50.xml"], true)
            def ur90_xml = resolveInput(params.uniref90_xml, params.input_dir, ["uniref90.xml.gz", "uniref90.xml"], true)
            ur_xmls_ch = Channel.of(tuple("50", ur50_xml), tuple("90", ur90_xml))

            UNIREF(ur_xmls_ch)

            uniref_tab_ch    = UNIREF.out.uniref_tab
            uniref_fastas_ch = UNIREF.out.fastas
            all_tabs_ch      = all_tabs_ch.mix(UNIREF.out.uniref_tab)
        }
    }

    //
    // STEP 3: INTERPRO & FAMILY TABLES, COUNTS, AND FAMILY_INFO
    //
    if (params.enable_families) {
        def use_match_xml = !params.custom_families_tab
        def match_xml     = use_match_xml ? resolveInput(params.match_complete_xml, params.input_dir, ["match_complete.xml.gz", "match_complete.xml"], true) : null
        def entry_list    = use_match_xml ? resolveInput(params.entry_list,         params.input_dir, ["entry.list"], false) : null
        def tree_file     = use_match_xml ? resolveInput(params.parent_child_tree,  params.input_dir, ["ParentChildTreeFile.txt"], false) : null
        def custom_fam    = params.custom_families_tab ? file(params.custom_families_tab, checkIfExists: true) : null

        def pfam_clans    = resolveInput(params.pfam_clans_tsv,       params.input_dir, ["Pfam-A.clans.tsv.gz", "Pfam-A.clans.tsv"], false)
        def ip_short      = resolveInput(params.interpro_short_names, params.input_dir, ["short_names.dat"], false)
        def ip_long       = resolveInput(params.interpro_names,       params.input_dir, ["names.dat"], false)
        def ncbifam_meta  = resolveInput(params.ncbifam_meta,         params.input_dir, ["hmm_PGAP.tsv", "tigrfams.txt"], false)

        INTERPRO_FAMILIES(
            use_match_xml,
            optCh(match_xml),
            optCh(entry_list),
            optCh(tree_file),
            optCh(custom_fam),
            uniref_tab_ch,
            optCh(pfam_clans),
            optCh(ip_short),
            optCh(ip_long),
            optCh(ncbifam_meta)
        )

        all_tabs_ch = all_tabs_ch.mix(INTERPRO_FAMILIES.out.all_tabs)
    }

    //
    // STEP 4: SEQUENCE DB BACKENDS (BLAST LEGACY, BLAST+, DIAMOND, MMSEQS2)
    //
    def has_backends = params.seqdb_backends?.toString()?.trim()
    if (has_backends || params.build_pdb_blast) {
        SEQUENCE_DBS(
            combined_fastas_ch,
            uniref_fastas_ch,
            frag_ids_ch
        )
    }

    //
    // STEP 5: SQL DDL AND IMPORT GENERATION
    //
    if (params.enable_sql) {
        def schema_f = file(params.schema_file, checkIfExists: true)
        def colors_f = file(params.colors_tab,  checkIfExists: true)

        generate_sql(
            all_tabs_ch.collect(),
            colors_f,
            schema_f
        )
    }
}
