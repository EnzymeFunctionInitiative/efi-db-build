process parse_uniref {
    tag "uniref${tier}"
    label 'py_xml'

    input:
    tuple val(tier), path(uniref_xml)

    output:
    tuple val(tier), path("uniref${tier}.tab"), emit: map
    tuple val(tier), path("uniref${tier}.list"), emit: list
    tuple val("uniref${tier}"), path("uniref${tier}.fasta"), emit: fasta

    script:
    def iso_flag = params.strip_rep_isoform ? '' : '--keep-rep-isoform'
    """
    efi_parse_uniref.py \\
        --input "${uniref_xml}" \\
        --out-list "uniref${tier}.list" \\
        --out-map "uniref${tier}.tab" \\
        --out-seq "uniref${tier}.fasta" \\
        ${iso_flag}
    """
}
