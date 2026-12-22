include { CONCAT_FASTA          } from '../modules/local/concat_fasta'
include { FILTER_FASTA_FRAGMENTS} from '../modules/local/filter_fasta_fragments'
include { SEQDB_BLAST_LEGACY    } from '../modules/local/seqdb_blast_legacy'
include { SEQDB_BLAST_PLUS      } from '../modules/local/seqdb_blast_plus'
include { SEQDB_DIAMOND         } from '../modules/local/seqdb_diamond'
include { SEQDB_MMSEQS          } from '../modules/local/seqdb_mmseqs'
include { SPLIT_FASTA_PDB       } from '../modules/local/split_fasta_pdb'

workflow SEQUENCE_DBS {
    take:
    ch_combined_sources   // tuple(val('combined'), path(list_of_fastas))
    ch_uniref_fastas      // tuple(val('uniref50'|'uniref90'), path(fasta))
    ch_fragment_ids       // path(fragment_ids.list)

    main:
    CONCAT_FASTA(ch_combined_sources)

    ch_base_fastas = CONCAT_FASTA.out.fasta.mix(ch_uniref_fastas)

    ch_nonempty_frags = ch_fragment_ids.filter { f ->
        !params.skip_nf_if_no_fragments || f.size() > 0
    }

    FILTER_FASTA_FRAGMENTS(ch_base_fastas, ch_nonempty_frags.first())

    ch_all_fastas = ch_base_fastas.mix(FILTER_FASTA_FRAGMENTS.out.fasta)

    def backends = params.seqdb_backends
        ? params.seqdb_backends.split(',').collect { it.trim().toLowerCase() }.findAll { it }
        : []

    if ('blast_legacy' in backends) {
        SEQDB_BLAST_LEGACY(ch_all_fastas)
    }
    if ('blast_plus' in backends) {
        SEQDB_BLAST_PLUS(ch_all_fastas)
    }
    if ('diamond' in backends) {
        SEQDB_DIAMOND(ch_all_fastas)
    }
    if ('mmseqs' in backends) {
        SEQDB_MMSEQS(ch_all_fastas)
    }

    if (params.build_pdb_blast) {
        ch_combined_only = CONCAT_FASTA.out.fasta.map { _prefix, f -> f }
        SPLIT_FASTA_PDB(ch_combined_only)
    }
}
