process PARSE_ANNOTATIONS {
    tag "annotations"
    label 'py_medium'
    publishDir "${params.output_dir}/output", mode: params.publish_mode, pattern: "{annotations,proteomes}.tab"

    input:
    path dat_files
    path alphafold_csv
    path hmp_tab
    path gdna_tab

    output:
    path "annotations.tab", emit: tab
    path "fragment_ids.list", emit: fragment_ids
    path "proteomes.tab", emit: proteomes, optional: true

    script:
    def af_arg   = alphafold_csv ? "--alphafold \"${alphafold_csv}\"" : ''
    def hmp_arg  = hmp_tab ? "--hmp \"${hmp_tab}\"" : ''
    def gdna_arg = gdna_tab ? "--gdna \"${gdna_tab}\"" : ''
    def pack_arg = params.pack_json ? '--pack-json' : ''
    def gd_arg   = params.omit_zero_gdna ? '' : '--keep-zero-gdna'
    def ec_arg   = params.strip_ec_evidence ? '' : '--keep-ec-evidence'
    // proteomes.tab is extracted in the same pass over the .dat files (DR Proteomes lines)
    def prot_arg = params.enable_proteomes ? '--proteome proteomes.tab' : ''
    """
    TMP_DIR="./tmp_lmdb"
    mkdir -p "\${TMP_DIR}"
    trap 'rm -rf "\${TMP_DIR}"' EXIT
    efi_parse_annotations.py \\
        --dat ${dat_files} \\
        --annotations annotations.tab \\
        --fragment-ids fragment_ids.list \\
        --metadata-format json \\
        --tmpdir "\${TMP_DIR}" \\
        ${pack_arg} ${gd_arg} ${ec_arg} \\
        ${af_arg} ${hmp_arg} ${gdna_arg} ${prot_arg}
    """
}
