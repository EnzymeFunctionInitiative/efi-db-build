process parse_uniref {
    tag "uniref${tier}"
    label "py_xml"

    input:
        tuple val(tier), path(uniref_xml) // UniRef tier ('50'|'90') and input XML[.gz]

    output:
        tuple val(tier),            path("uniref${tier}.tab"),   emit: map   // 2-column (rep, member) accession map
        tuple val(tier),            path("uniref${tier}.list"),  emit: list  // representative accession list
        tuple val("uniref${tier}"), path("uniref${tier}.fasta"), emit: fasta // representative amino acid sequences

    script:
    // By default strip '-N' isoform suffixes on representative accessions for EFI consistency
    def iso_flag = params.strip_rep_isoform ? "" : "--keep-rep-isoform"
    """
    # Stream UniRef XML once to write member map, representative list, and FASTA
    efi_parse_uniref.py \\
        --input "${uniref_xml}" \\
        --out-list "uniref${tier}.list" \\
        --out-map "uniref${tier}.tab" \\
        --out-seq "uniref${tier}.fasta" \\
        ${iso_flag}
    """
}
