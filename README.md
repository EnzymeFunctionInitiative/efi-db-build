# efi-db-build

Nextflow DSL2 (`>=24.04.0`) + Python (`>=3.10`) database build pipeline for the Enzyme Function Initiative (EFI) Tools.

> **Legacy Pipeline:** For instructions on running the legacy Perl + Slurm `builddb.pl` workflow, see [LEGACY-DATABASE-BUILD.md](LEGACY-DATABASE-BUILD.md).

## Key Features

- **Nextflow 24.04 compatible:** Uses classic DSL2 and standard process-level `publishDir` (`--publish_mode link` default for zero-copy same-filesystem publishing that survives `work/` cleanup).
- **Read-only, bounded-memory streaming:** Processes `.gz` or uncompressed inputs directly via tag-filtered `Bio.SwissProt` parsing (`annotations.tab` + LMDB-indexed AlphaFold lookups in `LmdbKVStore`), streaming XML `iterparse` (`taxonomy.xml`, `uniref50/90.xml`, `match_complete.xml`), and external `LC_ALL=C sort` joins (`merge_uniref`, `count_families`), eliminating `chop_uniref_xml.pl` and multi-hundred-GB `combined.dat` copies.
- **Dual family table generation:** Single streaming pass over `match_complete.xml` emits both legacy per-DB tables (`PFAM.tab`, `INTERPRO.tab`, `NCBIFAM.tab`, `CATHGENE3D.tab`, `SSF.tab`) and the unified 5-column `family_accession.tab` + `interpro_meta.tab` + `match_names.tsv`.
- **Parameterized `family_info.tab`:** Controlled via `--family_info_dbs` (default `PFAM,INTERPRO,NCBIFAM`; extensible to `SSF,CATHGENE3D`, etc.) with automatic metadata resolution (`external meta -> match_names.tsv -> ID`).
- **Pluggable, environment-agnostic sequence DB backends:** `--seqdb_backends` toggles `blast_legacy` (`formatdb`), `blast_plus` (`makeblastdb`), `diamond` (`diamond makedb`), and `mmseqs` (`mmseqs createdb`). All required binaries are expected on `PATH` (or via `-profile apptainer`).
- **Custom & proprietary database support:** `--dataset_mode uniprot|custom|hybrid` with `schemas/metadata_schema.example.json`, parameterized `--accession_max_len`, `--id_parser`, toggleable subworkflows (`--enable_taxonomy`, `--enable_idmapping`, `--enable_uniref`, `--enable_families`), and self-describing `metadata_schema.tab` / `dataset_info.tab` SQL tables.
- **Reproducible `proteomes.tab`:** The `proteome` table (`proteome_id`, `uniprot_id`) is rebuilt every release from UniProt `DR   Proteomes;` lines in the same pass that writes `annotations.tab` (`--enable_proteomes`, default `true`). The legacy build only had a one-off June 2025 snapshot with no build script. For legacy builds, `bin/efi_extract_proteomes.py --dat <uniprot_sprot.dat> <uniprot_trembl.dat> --output proteomes.tab` produces the same file on its own (run it under Slurm, because it reads the full TrEMBL `.dat`).

## Quickstart

### Environment Setup (`env.sh`)

The pipeline does not load environment modules (`module load`) internally and expects dependencies (`nextflow >= 24.04.0`, `python3 >= 3.10` with packages from `requirements.txt` / `python/pyproject.toml` such as `biopython`, `lmdb`, `lxml`, and `pyyaml`, plus whichever sequence DB tools are enabled in `--seqdb_backends`: `formatdb`, `makeblastdb`, `diamond`, `mmseqs`) to be available on `PATH`.

Create a virtual environment and copy [env.sh.example](env.sh.example) to `env.sh` (both `.venv/` and `env.sh` are gitignored), customize it for your cluster or workstation, and source it before running Nextflow:

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
cp env.sh.example env.sh
# edit env.sh with your site's module load / PATH / venv activation commands
source env.sh
```

On Slurm clusters where compute nodes do not inherit login-node modules, pass `--env_script /path/to/env.sh` to Nextflow so compute jobs source your environment automatically (or pass `-profile slurm,apptainer`).

### 1. Standard UniProt + InterPro Build (Slurm)

```bash
source env.sh
nextflow run main.nf -profile slurm \
  --input_dir /path/to/raw_inputs \
  --output_dir /path/to/efi_release \
  --sql_output_dir /path/to/efi_release/output
```

Optional overrides:
- Include `SSF` and `CATHGENE3D` in `family_info.tab` and SQL:
  `--family_info_dbs PFAM,INTERPRO,NCBIFAM,SSF,CATHGENE3D --sql_family_tables PFAM,INTERPRO,NCBIFAM,SSF,CATHGENE3D`
- Use Apptainer containers instead of host `PATH` binaries:
  `-profile slurm,apptainer`

### 2. Custom / Proprietary Dataset Build

```bash
source env.sh
nextflow run main.nf -profile slurm \
  --dataset_mode custom \
  --dataset_name proprietary_enzymes \
  --custom_fasta /path/to/sequences.fasta.gz \
  --custom_metadata /path/to/metadata.tsv \
  --custom_metadata_schema schemas/metadata_schema.example.json \
  --accession_max_len 64 \
  --id_parser first_token \
  --blast_parse_seqids false \
  --enable_taxonomy false \
  --enable_idmapping false \
  --enable_uniref false \
  --enable_families false \
  --seqdb_backends blast_plus,diamond,mmseqs \
  --output_dir /path/to/custom_release
```

## Legacy Bug Fixes (`# LEGACY_FIX:`)

All behavioral fixes relative to legacy `EFITools/scripts/db_tools/` are annotated with `# LEGACY_FIX:` comments in `python/src/efi_db_build/`:

| Area | Fix |
|---|---|
| `count_families.py` | Fixes off-by-one `num_members` undercount (singletons were `0`) and excludes empty `""` UniRef50/90 seeds from inflating cluster counts by `+1`. |
| `parse_annotations.py` | Fixes `CC` comment-block bleed across non-`CATALYTIC ACTIVITY` topics, joins multi-`EC` entries with `"; "` instead of overwriting, preserves `gn_gene` across `GN` continuation lines, replaces raw `s/\\//g` with canonical JSON serialization, and makes `gd="0"` omission explicit under `--pack-json`. **Retains** `&` → `and` (and `<`/`>`) sanitization for Cytoscape XGMML compatibility. |
| `parse_match_complete.py` | Emits all `<lcn>` domain intervals by default (`--lcn-mode all|last`), fixes `interpro_meta.tab` `is_leaf` for root entries with children, and harvests `match_names.tsv` from `<match name="...">`. |
| `build_family_info.py` | Fixes `NCBIFAM`/`TIGRFAM` 8-column bug (emits 6 columns with fallback chain), removes stray `\'` escaping on InterPro names, and widens `family_info.family` to `VARCHAR(24)`. |
| `parse_taxonomy.py` | Guards undefined rank attributes and decouples root/empty-lineage exclusion (`--include-root`) from `-verbose`. |
| `parse_uniref.py` / `merge_uniref.py` | Replaces chunked XML DOM parsing with streaming `iterparse` and external `LC_ALL=C sort` merge-join; skips members lacking UniProtKB accessions. |
| `filter_fasta_fragments.py` / `split_fasta.py` | Replaces fragile accession regex with explicit `--id-parser`, and flushes the final buffered FASTA record in `split_fasta.py`. |
| `generate_sql.py` | Removes duplicate `taxonomy_id` in `annotations`, fixes `LOAD DATA LOCAL INFILE` spacing, bundles `assets/colors.tab`, and emits DDL only for produced tables. |
| `extract_proteomes.py` | Replaces the unscripted one-off `proteomes.tab` (loaded by legacy SQL from a hardcoded stale path) with a reproducible extraction from `DR   Proteomes;` lines (primary accession only, duplicate proteome components collapsed per entry). |

## Running Tests

```bash
# Python unit tests (stdlib unittest or pytest)
PYTHONPATH=python/src python3 -m unittest discover -s python/tests -v

# Nextflow smoke tests (local synthetic fixtures)
nextflow run main.nf -profile local,test
nextflow run main.nf -profile local,custom_test
```
