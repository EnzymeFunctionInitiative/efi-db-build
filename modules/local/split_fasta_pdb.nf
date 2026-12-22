process SPLIT_FASTA_PDB {
    tag "pdb_split"
    label 'py_medium'
    publishDir "${params.output_dir}/pdbblast", mode: params.publish_mode

    input:
    path fasta_file

    output:
    path "fractions/fracfile-*.fa", emit: fractions

    script:
    """
    efi_split_fasta.py \\
        --source "${fasta_file}" \\
        --parts ${params.pdb_split_parts} \\
        --outdir fractions
    """
}
