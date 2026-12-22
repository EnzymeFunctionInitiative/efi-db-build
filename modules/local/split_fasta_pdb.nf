process split_fasta_pdb {
    tag "pdb_split"
    label "py_medium"

    publishDir "${params.output_dir}/pdbblast", mode: params.publish_mode

    input:
        path fasta_file // combined uncompressed FASTA input

    output:
        path "fractions/fracfile-*.fa", emit: fractions // round-robin PDB BLAST sequence fractions

    script:
    """
    # Split combined FASTA round-robin into N fraction files for PDB BLAST preparation
    efi_split_fasta.py \\
        --source "${fasta_file}" \\
        --parts ${params.pdb_split_parts} \\
        --outdir fractions
    """
}
