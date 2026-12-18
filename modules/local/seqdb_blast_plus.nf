process SEQDB_BLAST_PLUS {
    tag "${prefix}"
    label 'seqdb'
    label 'blast_plus'
    publishDir "${params.output_dir}/blastplusdb", mode: params.publish_mode

    input:
    tuple val(prefix), path(fasta_file)

    output:
    path "${prefix}.*", emit: db_files

    script:
    def parse_flag = params.blast_parse_seqids ? '-parse_seqids' : ''
    """
    makeblastdb \\
        -in "${fasta_file}" \\
        -dbtype prot \\
        ${parse_flag} \\
        -out "${prefix}" \\
        -title "${prefix}"
    """
}
