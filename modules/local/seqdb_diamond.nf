process SEQDB_DIAMOND {
    tag "${prefix}"
    label 'seqdb_mt'
    label 'diamond'
    publishDir "${params.output_dir}/diamonddb", mode: params.publish_mode

    input:
    tuple val(prefix), path(fasta_file)

    output:
    path "${prefix}.fasta.dmnd", emit: db_file

    script:
    """
    diamond makedb \\
        --in "${fasta_file}" \\
        -d "${prefix}.fasta" \\
        --threads ${task.cpus}
    """
}
