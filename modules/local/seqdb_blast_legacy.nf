process SEQDB_BLAST_LEGACY {
    tag "${prefix}"
    label 'seqdb'
    label 'blast_legacy'
    publishDir "${params.output_dir}/blastdb", mode: params.publish_mode

    input:
    tuple val(prefix), path(fasta_file)

    output:
    path "${prefix}.fasta.*", emit: db_files
    path "formatdb.${prefix}.log", emit: log

    script:
    """
    formatdb \\
        -i "${fasta_file}" \\
        -n "${prefix}.fasta" \\
        -p T \\
        -o T \\
        -v ${params.blast_vol_size_mb} \\
        -l "formatdb.${prefix}.log"
    """
}
