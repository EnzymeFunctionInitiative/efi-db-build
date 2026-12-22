include { UNIPROT_ANNOTATIONS } from '../subworkflows/uniprot_annotations'
include { CUSTOM_DATASET      } from '../subworkflows/custom_dataset'
include { UNIREF              } from '../subworkflows/uniref'
include { INTERPRO_FAMILIES   } from '../subworkflows/interpro_families'
include { SEQUENCE_DBS        } from '../subworkflows/sequence_dbs'
include { generate_sql        } from '../modules/local/generate_sql'

def resolveInput(override, baseDir, candidates, required = false) {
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
    return f ? Channel.value(f) : Channel.value([])
}

workflow EFI_DB_BUILD {
    def mode = params.dataset_mode?.toString()?.toLowerCase()
    if (!(mode in ['uniprot', 'custom', 'hybrid'])) {
        error "Unsupported dataset_mode '${params.dataset_mode}'. Expected: uniprot, custom, or hybrid."
    }

    ch_all_tabs = Channel.empty()
    ch_combined_fastas = Channel.empty()
    ch_uniref_fastas = Channel.empty()
    ch_uniref_tab = Channel.value([])

    // ------------------------------------------------------------------
    // 1. Annotations, Taxonomy, ID Mapping (UniProt / Custom / Hybrid)
    // ------------------------------------------------------------------
    def uniprot_dat_files = []
    def uniprot_fasta_files = []
    ch_base_anno = Channel.value([])
    ch_frag_ids = Channel.empty()

    if (mode in ['uniprot', 'hybrid']) {
        def trembl_dat = resolveInput(params.uniprot_trembl_dat, params.input_dir, ['uniprot_trembl.dat.gz', 'uniprot_trembl.dat'], true)
        def sprot_dat  = resolveInput(params.uniprot_sprot_dat,  params.input_dir, ['uniprot_sprot.dat.gz',  'uniprot_sprot.dat'],  true)
        uniprot_dat_files = [trembl_dat, sprot_dat]

        def trembl_fa = resolveInput(params.uniprot_trembl_fasta, params.input_dir, ['uniprot_trembl.fasta.gz', 'uniprot_trembl.fasta'], true)
        def sprot_fa  = resolveInput(params.uniprot_sprot_fasta,  params.input_dir, ['uniprot_sprot.fasta.gz',  'uniprot_sprot.fasta'],  true)
        uniprot_fasta_files = [trembl_fa, sprot_fa]

        def af_file   = resolveInput(params.alphafold_csv, params.input_dir, ['accession_ids.csv'], false)
        def hmp_file  = resolveInput(params.hmp_tab,       params.input_dir, ['hmp.tab'],           false)
        def gdna_file = resolveInput(params.gdna_tab,      params.input_dir, ['gdna.tab'],          false)

        def tax_xml = params.enable_taxonomy
            ? resolveInput(params.taxonomy_xml, params.input_dir, ['taxonomy.xml.gz', 'taxonomy.xml'], true)
            : null
        def idmap_dat = params.enable_idmapping
            ? resolveInput(params.idmapping_dat, params.input_dir, ['idmapping.dat.gz', 'idmapping.dat'], true)
            : null

        UNIPROT_ANNOTATIONS(
            Channel.value(uniprot_dat_files),
            optCh(af_file),
            optCh(hmp_file),
            optCh(gdna_file),
            tax_xml ? Channel.value(tax_xml) : Channel.empty(),
            idmap_dat ? Channel.value(idmap_dat) : Channel.empty()
        )

        if (mode == 'uniprot') {
            ch_all_tabs = ch_all_tabs.mix(UNIPROT_ANNOTATIONS.out.all_tabs)
            ch_frag_ids = UNIPROT_ANNOTATIONS.out.fragment_ids
        } else {
            // In hybrid mode, pass UniProt annotations.tab to CUSTOM_DATASET to merge & check collisions
            ch_base_anno = UNIPROT_ANNOTATIONS.out.annotations_tab
            ch_all_tabs = ch_all_tabs.mix(
                UNIPROT_ANNOTATIONS.out.all_tabs.filter { it.name != 'annotations.tab' }
            )
        }
    }

    if (mode in ['custom', 'hybrid']) {
        if (!params.custom_fasta) {
            error "params.custom_fasta is required when dataset_mode is '${mode}'."
        }
        def custom_fa_list = params.custom_fasta.toString().split(',').collect { file(it.trim(), checkIfExists: true) }
        def custom_meta    = params.custom_metadata ? file(params.custom_metadata, checkIfExists: true) : null
        def custom_schema  = params.custom_metadata_schema ? file(params.custom_metadata_schema, checkIfExists: true) : null

        CUSTOM_DATASET(
            Channel.value(custom_fa_list),
            optCh(custom_meta),
            optCh(custom_schema),
            ch_base_anno
        )

        ch_all_tabs = ch_all_tabs.mix(CUSTOM_DATASET.out.all_tabs)
        ch_frag_ids = CUSTOM_DATASET.out.fragment_ids

        def combined_list = (mode == 'hybrid') ? (uniprot_fasta_files + custom_fa_list) : custom_fa_list
        ch_combined_fastas = Channel.value(tuple('combined', combined_list))

        if (mode == 'custom') {
            if (params.enable_taxonomy && params.custom_taxonomy_tab) {
                ch_all_tabs = ch_all_tabs.mix(Channel.value(file(params.custom_taxonomy_tab, checkIfExists: true)))
            }
            if (params.enable_idmapping && params.custom_idmapping_tab) {
                ch_all_tabs = ch_all_tabs.mix(Channel.value(file(params.custom_idmapping_tab, checkIfExists: true)))
            }
        }
    } else {
        ch_combined_fastas = Channel.value(tuple('combined', uniprot_fasta_files))
    }

    // ------------------------------------------------------------------
    // 2. UniRef50 / UniRef90 Clustering
    // ------------------------------------------------------------------
    if (params.enable_uniref) {
        if (params.custom_uniref_tab) {
            def cur = file(params.custom_uniref_tab, checkIfExists: true)
            ch_uniref_tab = Channel.value(cur)
            ch_all_tabs = ch_all_tabs.mix(Channel.value(cur))
        } else {
            def ur50_xml = resolveInput(params.uniref50_xml, params.input_dir, ['uniref50.xml.gz', 'uniref50.xml'], true)
            def ur90_xml = resolveInput(params.uniref90_xml, params.input_dir, ['uniref90.xml.gz', 'uniref90.xml'], true)
            ch_ur_xmls = Channel.of(tuple('50', ur50_xml), tuple('90', ur90_xml))
            UNIREF(ch_ur_xmls)
            ch_uniref_tab = UNIREF.out.uniref_tab
            ch_uniref_fastas = UNIREF.out.fastas
            ch_all_tabs = ch_all_tabs.mix(UNIREF.out.uniref_tab)
        }
    }

    // ------------------------------------------------------------------
    // 3. InterPro & Family Tables + Counts + family_info.tab
    // ------------------------------------------------------------------
    if (params.enable_families) {
        def use_match_xml = !params.custom_families_tab
        def match_xml     = use_match_xml ? resolveInput(params.match_complete_xml, params.input_dir, ['match_complete.xml.gz', 'match_complete.xml'], true) : null
        def entry_list    = use_match_xml ? resolveInput(params.entry_list,         params.input_dir, ['entry.list'], false) : null
        def tree_file     = use_match_xml ? resolveInput(params.parent_child_tree,  params.input_dir, ['ParentChildTreeFile.txt'], false) : null
        def custom_fam    = params.custom_families_tab ? file(params.custom_families_tab, checkIfExists: true) : null

        def pfam_clans    = resolveInput(params.pfam_clans_tsv,       params.input_dir, ['Pfam-A.clans.tsv.gz', 'Pfam-A.clans.tsv'], false)
        def ip_short      = resolveInput(params.interpro_short_names, params.input_dir, ['short_names.dat'], false)
        def ip_long       = resolveInput(params.interpro_names,       params.input_dir, ['names.dat'], false)
        def ncbifam_meta  = resolveInput(params.ncbifam_meta,         params.input_dir, ['hmm_PGAP.tsv', 'tigrfams.txt'], false)

        INTERPRO_FAMILIES(
            use_match_xml,
            optCh(match_xml),
            optCh(entry_list),
            optCh(tree_file),
            optCh(custom_fam),
            ch_uniref_tab,
            optCh(pfam_clans),
            optCh(ip_short),
            optCh(ip_long),
            optCh(ncbifam_meta)
        )
        ch_all_tabs = ch_all_tabs.mix(INTERPRO_FAMILIES.out.all_tabs)
    }

    // ------------------------------------------------------------------
    // 4. Sequence DB Backends (BLAST legacy, BLAST+, DIAMOND, MMseqs2)
    // ------------------------------------------------------------------
    def has_backends = params.seqdb_backends?.toString()?.trim()
    if (has_backends || params.build_pdb_blast) {
        SEQUENCE_DBS(ch_combined_fastas, ch_uniref_fastas, ch_frag_ids)
    }

    // ------------------------------------------------------------------
    // 5. SQL DDL + Import Generation
    // ------------------------------------------------------------------
    if (params.enable_sql) {
        def schema_f = file(params.schema_file, checkIfExists: true)
        def colors_f = file(params.colors_tab,  checkIfExists: true)
        generate_sql(ch_all_tabs.collect(), colors_f, schema_f)
    }
}
