process seqdb_diamond {
    tag "${prefix}"
    label "seqdb_mt"
    label "diamond"

    publishDir "${params.output_dir}/diamonddb", mode: params.publish_mode

    input:
        tuple val(prefix), path(fasta_file) // FASTA database key and staged sequence file

    output:
        path "${prefix}.fasta.dmnd", emit: db_file // DIAMOND binary protein database

    script:
    """
    # Build multi-threaded DIAMOND database using task CPU allocation
    diamond makedb \\
        --in "${fasta_file}" \\
        -d "${prefix}.fasta" \\
        --threads ${task.cpus}
    """
}
