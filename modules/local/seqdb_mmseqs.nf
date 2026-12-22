process seqdb_mmseqs {
    tag "${prefix}"
    label "seqdb_mt"
    label "mmseqs"

    publishDir "${params.output_dir}/mmseqsdb", mode: params.publish_mode

    input:
        tuple val(prefix), path(fasta_file) // FASTA database key and staged sequence file

    output:
        path "${prefix}*", emit: db_files // MMseqs2 database files and optional k-mer index

    script:
    // Cap index threads and use high --split to avoid OOM/32-bit k-mer overflows on large DBs
    def do_index    = params.mmseqs_createindex ? "true" : "false"
    def idx_threads = Math.min(task.cpus as int, params.mmseqs_threads_cap as int)
    """
    # Create primary MMseqs2 sequence database
    mmseqs createdb "${fasta_file}" "${prefix}"

    # Build optional k-mer index using task scratch rather than /dev/shm
    if [ "${do_index}" = "true" ]; then
        TMP_MM="\${TMPDIR:-./mm_tmp}"
        mkdir -p "\${TMP_MM}"

        mmseqs createindex \\
            "${prefix}" \\
            "\${TMP_MM}" \\
            --threads ${idx_threads} \\
            --split ${params.mmseqs_split}
    fi
    """
}
