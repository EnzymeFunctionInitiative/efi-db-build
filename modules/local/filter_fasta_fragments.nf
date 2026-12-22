process FILTER_FASTA_FRAGMENTS {
    tag "${prefix}"
    label 'py_medium'

    input:
    tuple val(prefix), path(fasta_files, stageAs: 'in_fasta/*')
    path fragment_ids

    output:
    tuple val("${prefix}_nf"), path("${prefix}_nf.fasta"), emit: fasta

    script:
    def regex_arg = params.id_regex ? "--id-regex '${params.id_regex}'" : ''
    """
    efi_filter_fasta_fragments.py \\
        --id-list "${fragment_ids}" \\
        --in in_fasta/* \\
        --out "${prefix}_nf.fasta" \\
        --mode fasta \\
        --id-parser "${params.id_parser}" \\
        ${regex_arg}
    """
}
