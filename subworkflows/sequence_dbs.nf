include { concat_fasta          } from '../modules/local/concat_fasta'
include { filter_fasta_fragments} from '../modules/local/filter_fasta_fragments'
include { seqdb_blast_legacy    } from '../modules/local/seqdb_blast_legacy'
include { seqdb_blast_plus      } from '../modules/local/seqdb_blast_plus'
include { seqdb_diamond         } from '../modules/local/seqdb_diamond'
include { seqdb_mmseqs          } from '../modules/local/seqdb_mmseqs'
include { split_fasta_pdb       } from '../modules/local/split_fasta_pdb'

workflow SEQUENCE_DBS {
    take:
    ch_combined_sources   // tuple(val('combined'), path(list_of_fastas))
    ch_uniref_fastas      // tuple(val('uniref50'|'uniref90'), path(fasta))
    ch_fragment_ids       // path(fragment_ids.list)

    main:
    concat_fasta(ch_combined_sources)

    ch_base_fastas = concat_fasta.out.fasta.mix(ch_uniref_fastas)

    ch_nonempty_frags = ch_fragment_ids.filter { f ->
        !params.skip_nf_if_no_fragments || f.size() > 0
    }

    filter_fasta_fragments(ch_base_fastas, ch_nonempty_frags.first())

    ch_all_fastas = ch_base_fastas.mix(filter_fasta_fragments.out.fasta)

    def backends = params.seqdb_backends
        ? params.seqdb_backends.split(',').collect { it.trim().toLowerCase() }.findAll { it }
        : []

    if ('blast_legacy' in backends) {
        seqdb_blast_legacy(ch_all_fastas)
    }
    if ('blast_plus' in backends) {
        seqdb_blast_plus(ch_all_fastas)
    }
    if ('diamond' in backends) {
        seqdb_diamond(ch_all_fastas)
    }
    if ('mmseqs' in backends) {
        seqdb_mmseqs(ch_all_fastas)
    }

    if (params.build_pdb_blast) {
        ch_combined_only = concat_fasta.out.fasta.map { _prefix, f -> f }
        split_fasta_pdb(ch_combined_only)
    }
}
