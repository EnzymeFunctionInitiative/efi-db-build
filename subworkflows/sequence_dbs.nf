include { concat_fasta           } from "../modules/local/concat_fasta"
include { filter_fasta_fragments } from "../modules/local/filter_fasta_fragments"
include { seqdb_blast_legacy     } from "../modules/local/seqdb_blast_legacy"
include { seqdb_blast_plus       } from "../modules/local/seqdb_blast_plus"
include { seqdb_diamond          } from "../modules/local/seqdb_diamond"
include { seqdb_mmseqs           } from "../modules/local/seqdb_mmseqs"
include { split_fasta_pdb        } from "../modules/local/split_fasta_pdb"


workflow SEQUENCE_DBS {
    take:
        combined_sources_ch // tuple(val("combined"), path(list_of_fastas))
        uniref_fastas_ch    // tuple(val("uniref50"|"uniref90"), path(fasta))
        fragment_ids_ch     // path(fragment_ids.list)

    main:
        //
        // STEP 1: PREPARE BASE AND NON-FRAGMENT (_nf) FASTA FILES
        //
        concat_fasta(combined_sources_ch)

        base_fastas_ch = concat_fasta.out.fasta
            .mix(uniref_fastas_ch)

        // Skip _nf filtering when fragment_ids.list is empty and skip_nf_if_no_fragments is true
        nonempty_frags_ch = fragment_ids_ch
            .filter { f -> !params.skip_nf_if_no_fragments || f.size() > 0 }

        filter_fasta_fragments(base_fastas_ch, nonempty_frags_ch.first())

        all_fastas_ch = base_fastas_ch
            .mix(filter_fasta_fragments.out.fasta)

        //
        // STEP 2: BUILD CONFIGURED SEQUENCE SEARCH BACKENDS
        //
        def backends = params.seqdb_backends
            ? params.seqdb_backends
                .split(",")
                .collect { it.trim().toLowerCase() }
                .findAll { it }
            : []

        if ("blast_legacy" in backends) {
            seqdb_blast_legacy(all_fastas_ch)
        }
        if ("blast_plus" in backends) {
            seqdb_blast_plus(all_fastas_ch)
        }
        if ("diamond" in backends) {
            seqdb_diamond(all_fastas_ch)
        }
        if ("mmseqs" in backends) {
            seqdb_mmseqs(all_fastas_ch)
        }

        //
        // STEP 3: OPTIONAL ROUND-ROBIN SPLIT FOR PDB BLAST
        //
        if (params.build_pdb_blast) {
            combined_only_ch = concat_fasta.out.fasta
                .map { _prefix, f -> f }

            split_fasta_pdb(combined_only_ch)
        }
}
