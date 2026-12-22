process concat_fasta {
    tag "${prefix}"
    label "py_light"

    input:
        tuple val(prefix), path(fasta_files, stageAs: "in_fasta/*") // FASTA[.gz] sources to concatenate

    output:
        tuple val(prefix), path("${prefix}.fasta"), emit: fasta // uncompressed combined FASTA output

    script:
    """
    # Initialize empty output so repeated retries always start clean
    : > "${prefix}.fasta"

    # Stream plain and gzipped FASTA inputs sequentially, preferring pigz when available
    for f in in_fasta/*; do
        [ -e "\$f" ] || continue
        case "\$f" in
            *.gz|*.bgz)
                if command -v pigz >/dev/null 2>&1; then
                    pigz -dc "\$f" >> "${prefix}.fasta"
                else
                    gzip -dc "\$f" >> "${prefix}.fasta"
                fi
                ;;
            *)
                cat "\$f" >> "${prefix}.fasta"
                ;;
        esac
    done
    """
}
