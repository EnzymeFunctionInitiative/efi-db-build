process SEQDB_MMSEQS {
    tag "${prefix}"
    label 'seqdb_mt'
    label 'mmseqs'
    publishDir "${params.output_dir}/mmseqsdb", mode: params.publish_mode

    input:
    tuple val(prefix), path(fasta_file)

    output:
    path "${prefix}*", emit: db_files

    script:
    def idx_threads = Math.min(task.cpus as int, params.mmseqs_threads_cap as int)
    def idx_cmd = params.mmseqs_createindex
        ? "TMP_MM=\"\${TMPDIR:-./mm_tmp}\"; mkdir -p \"\${TMP_MM}\"; mmseqs createindex \"${prefix}\" \"\${TMP_MM}\" --threads ${idx_threads} --split ${params.mmseqs_split}"
        : ''
    """
    mmseqs createdb "${fasta_file}" "${prefix}"
    ${idx_cmd}
    """
}
