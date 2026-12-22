process parse_annotations {
    tag "annotations"
    label "py_medium"

    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "{annotations,proteomes}.tab"

    input:
        path dat_files     // UniProtKB .dat[.gz] files (TrEMBL and Swiss-Prot)
        path alphafold_csv // optional AlphaFold accession_ids.csv (or [])
        path hmp_tab       // optional HMP body-site/oxygen metadata TSV (or [])
        path gdna_tab      // optional gDNA NCBI taxon ID list (or [])

    output:
        path "annotations.tab",   emit: tab                  // 6-column UniProt annotation table
        path "fragment_ids.list", emit: fragment_ids         // fragment accessions excluded from _nf FASTAs
        path "proteomes.tab",     emit: proteomes, optional: true // single-pass DR Proteomes table when enabled

    script:
    // Guard optional inputs and behavior toggles; proteomes.tab shares the same .dat pass
    def af_arg   = alphafold_csv ? "--alphafold \"${alphafold_csv}\"" : ""
    def hmp_arg  = hmp_tab ? "--hmp \"${hmp_tab}\"" : ""
    def gdna_arg = gdna_tab ? "--gdna \"${gdna_tab}\"" : ""
    def pack_arg = params.pack_json ? "--pack-json" : ""
    def gd_arg   = params.omit_zero_gdna ? "" : "--keep-zero-gdna"
    def ec_arg   = params.strip_ec_evidence ? "" : "--keep-ec-evidence"
    def prot_arg = params.enable_proteomes ? "--proteome proteomes.tab" : ""
    """
    # Keep external sort and temporary LMDB files inside task scratch workdir
    TMP_DIR="./tmp_lmdb"
    mkdir -p "\${TMP_DIR}"
    trap 'rm -rf "\${TMP_DIR}"' EXIT

    # Parse UniProtKB .dat records into annotations.tab, fragment_ids.list, and optional proteomes.tab
    efi_parse_annotations.py \\
        --dat ${dat_files} \\
        --annotations annotations.tab \\
        --fragment-ids fragment_ids.list \\
        --metadata-format json \\
        --tmpdir "\${TMP_DIR}" \\
        ${pack_arg} \\
        ${gd_arg} \\
        ${ec_arg} \\
        ${af_arg} \\
        ${hmp_arg} \\
        ${gdna_arg} \\
        ${prot_arg}
    """
}
