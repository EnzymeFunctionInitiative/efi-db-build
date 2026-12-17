process CONCAT_FASTA {
    tag "${prefix}"
    label 'py_light'

    input:
    tuple val(prefix), path(fasta_files, stageAs: 'in_fasta/*')

    output:
    tuple val(prefix), path("${prefix}.fasta"), emit: fasta

    script:
    """
    : > "${prefix}.fasta"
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
