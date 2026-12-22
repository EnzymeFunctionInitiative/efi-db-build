process seqdb_blast_plus {
    tag "${prefix}"
    label "seqdb"
    label "blast_plus"

    publishDir "${params.output_dir}/blastplusdb", mode: params.publish_mode

    input:
        tuple val(prefix), path(fasta_file) // FASTA database key and staged sequence file

    output:
        path "${prefix}.*", emit: db_files // BLAST+ formatted protein database volumes

    script:
    // Custom datasets with long arbitrary headers may disable -parse_seqids
    def parse_flag = params.blast_parse_seqids ? "-parse_seqids" : ""
    """
    # Build BLAST+ protein database from staged FASTA
    makeblastdb \\
        -in "${fasta_file}" \\
        -dbtype prot \\
        -out "${prefix}" \\
        -title "${prefix}" \\
        ${parse_flag}
    """
}
