process seqdb_blast_legacy {
    tag "${prefix}"
    label "seqdb"
    label "blast_legacy"

    publishDir "${params.output_dir}/blastdb", mode: params.publish_mode

    input:
        tuple val(prefix), path(fasta_file) // FASTA database key and staged sequence file

    output:
        path "${prefix}.fasta.*",     emit: db_files // legacy BLAST formatted volume files
        path "formatdb.${prefix}.log", emit: log     // formatdb diagnostic log

    script:
    """
    # Pass staged fasta_file directly to -i (avoiding self-symlinks when basename matches -n)
    formatdb \\
        -i "${fasta_file}" \\
        -n "${prefix}.fasta" \\
        -p T \\
        -o T \\
        -v ${params.blast_vol_size_mb} \\
        -l "formatdb.${prefix}.log"
    """
}
