process filter_fasta_fragments {
    tag "${prefix}"
    label "py_medium"

    input:
        tuple val(prefix), path(fasta_files, stageAs: "in_fasta/*") // base FASTA file(s) to exclude fragments from
        path fragment_ids                                           // fragment_ids.list containing fragment accessions

    output:
        tuple val("${prefix}_nf"), path("${prefix}_nf.fasta"), emit: fasta // non-fragment FASTA output

    script:
    // Single-quote custom regex patterns so shell metacharacters are not expanded
    def regex_arg = params.id_regex ? "--id-regex '${params.id_regex}'" : ""
    """
    # Stream FASTA sequences and drop records whose extracted accession appears in fragment_ids
    efi_filter_fasta_fragments.py \\
        --id-list "${fragment_ids}" \\
        --in in_fasta/* \\
        --out "${prefix}_nf.fasta" \\
        --mode fasta \\
        --id-parser "${params.id_parser}" \\
        ${regex_arg}
    """
}
