# Legacy EFI Database Build (`EFITools/builddb.pl`)

This document is an operational continuity runbook for running the **legacy Perl + Slurm** EFI database build pipeline (`<EFITOOLS_DIR>/scripts/db_tools/builddb.pl`). For the Nextflow + Python replacement, see [README.md](README.md).

### Overview of the Process

| Step | What | Where it runs |
|---|---|---|
| 1 | Download raw UniProt / InterPro / Pfam / taxonomy / AlphaFold inputs | Data-transfer node (Globus / FTP) |
| 2 | Run `builddb.pl` (submits the Slurm job graph) | Slurm |
| 3 | Monitor jobs and recover known failures | Login node |
| 4 | Generate the main SQL with `builddb.pl --make-sql`, create and load the MySQL database | MySQL client |
| 5 | **Separate post-load step:** build `ena.tab` with the external ENA application (requires the loaded `idmapping` table), then generate and load the ENA SQL with `builddb.pl --build-ena --make-sql` | External app + MySQL client |
| 6 | Verify and clean up | Login node |

---

## Prerequisites & Configuration

### 1. Software & Cluster Environment
- **Scheduler:** Slurm cluster with a compute partition (referred to below as `<QUEUE>`, e.g., `efi`) and large-memory nodes (up to `250 GB` RAM per job).
- **Perl (`>=5.28`):** Modules `EFI::SchedulerApi`, `EFI::Util::FileHandle`, `EFI::Database`, `EFI::Annotations`, `EFI::Config` (from `<EFITOOLS_DIR>/lib`), plus CPAN modules `XML::LibXML`, `XML::Twig`, `XML::Parser`, `JSON`, `List::MoreUtils`, `DBI`, `DBD::mysql`.
- **Sequence DB Tools:** Legacy BLAST (`formatdb` / `blastall`, e.g., `BLAST 2.2.26`) and `diamond` (`diamond makedb`).
- **Database Client:** `mysql` and `mysqladmin` CLI clients with `LOCAL INFILE` enabled (`--local-infile=1` if required by client/server config).
- **Storage Footprint:** Plan for **~2.5–3.5 TB** free disk space under `<BUILD_DIR>` during the run (raw inputs + ~715 GB `build/combined/` + ~96 GB `build/uniref/` + ~66 GB `build/pdbblast/fractions/` + ~125 GB `output/*.tab` + ~233 GB `blastdb/` + ~220 GB `diamonddb/`).

### 2. Configuration File (`<EFITOOLS_DIR>/conf/build.conf`)
Ensure `<EFITOOLS_DIR>/conf/build.conf` (or a custom `--config-file`) is populated before running `builddb.pl`:

```ini
[database]
uniref90_db=uniref90.fasta
uniref50_db=uniref50.fasta
uniprot_db=combined.fasta
host=<DB_HOST>
user=<DB_USER>

[cluster]
np=48
queue=<QUEUE>
mem_queue=<MEM_QUEUE>
scheduler=slurm
serial=no

[build]
db_home=<DB_HOME>
support=<SUPPORT_DIR>
taxonomy_url=ftp://ftp.ebi.ac.uk/pub/databases/ena/taxonomy/taxonomy.xml.gz
uniprot_url=ftp://ftp.uniprot.org/pub/databases/uniprot/current_release
interpro_url=ftp://ftp.ebi.ac.uk/pub/databases/interpro/current_release
pfam_info_url=ftp://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.clans.tsv.gz
clan_info_url=ftp://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-C.gz
alphafold_url=https://ftp.ebi.ac.uk/pub/databases/alphafold/accession_ids.csv
tigrfams_url=https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/TIGRFAMs_improvements_2018-10-11.tsv

[idmapping]
GI=enabled
EMBL-CDS=enabled
EMBL=enabled
UniParc=enabled
RefSeq=enabled
PDB=enabled

[environment.build]
module load Perl
source <PERL_ENV_SCRIPT>
module unload BLAST
module load <BLAST_LEGACY_MODULE>
module load <DIAMOND_MODULE>
```

> **Important:** Verify `env | grep EBROOT` before starting. If `EBROOTUNIPROT`, `EBROOTINTERPRO`, or `EBROOTPFAM` are set in your environment, `builddb.pl` silently redirects inputs to those EasyBuild paths instead of `<BUILD_DIR>/input/`.

### 3. Static Support Files (`<SUPPORT_DIR>`)
`<SUPPORT_DIR>` (referenced by `[build] support=` in `build.conf`) must contain:
- `hmp.tab` — Human Microbiome Project body site/oxygen metadata keyed by NCBI taxon ID (column 6).
- `gdna.tab` — Single-column list of NCBI taxon IDs with genomic DNA availability.
- `proteomes.tab` — 2-column `proteome_id<TAB>uniprot_id` TSV (no header, ~5.4 GB) loaded into the `proteome` MySQL table. **Required:** the main SQL script loads it, and the import aborts if the file is missing. See [The `proteomes.tab` support file](#the-proteomestab-support-file) below.

> **Note:** `colors.tab` (SSN cluster color palette) no longer needs to be imported as part of the database build.

#### The `proteomes.tab` support file

- **What it is:** UniProt proteome membership, one row per (proteome, UniProt accession) pair, e.g. `UP000091929<TAB>A0A150IIS2`. An accession that belongs to several proteomes appears on several rows.
- **Provenance:** The copy in `<SUPPORT_DIR>` is a **one-off snapshot built in June 2025** (UniProt release of that time). EFITools contains **no script** that creates it, and `builddb.pl` does not rebuild it. It is reused as-is for every legacy build, so it gets more out of date with each new UniProt release (new accessions have no proteome rows, and removed accessions are still listed).
- **How `builddb.pl` uses it:** `--make-sql` emits a `proteome` table block (`proteome_id VARCHAR(20)`, `uniprot_id VARCHAR(10)`, indexes on both columns) with a `LOAD DATA LOCAL INFILE` statement. Check that this statement points to `<SUPPORT_DIR>/proteomes.tab` (Step 4.2).
- **Regenerating it for the current release (recommended):** The underlying data is the `DR   Proteomes; UPxxxxxxxxx; <component>.` lines in the UniProtKB `.dat` files. The [efi-db-build](README.md) repository has a standalone extractor (Python 3.10+, standard library only) that writes the same 2-column format. Run it as a Slurm job (it reads the full ~630 GB TrEMBL `.dat` file; expect several hours), not on the login node:
  ```bash
  #!/bin/bash
  #SBATCH --partition=<QUEUE>
  #SBATCH --job-name=extract_proteomes
  #SBATCH --time=24:00:00
  module load <PYTHON_3_10_MODULE>
  python3 <EFI_DB_BUILD_DIR>/bin/efi_extract_proteomes.py \
      --dat <BUILD_DIR>/input/uniprot_sprot.dat <BUILD_DIR>/input/uniprot_trembl.dat \
      --output <BUILD_DIR>/output/proteomes.tab
  ```
  (Passing `<BUILD_DIR>/build/combined/combined.dat` instead of the two files gives the same rows in a different order.) Then either replace `<SUPPORT_DIR>/proteomes.tab` with the new file, or point the `proteome` `LOAD DATA` statement at `<BUILD_DIR>/output/proteomes.tab`. The Nextflow pipeline produces this file automatically as part of its annotations step.

---

## Step 1 — Downloading & Placing Raw Datasets

Create a working directory `<BUILD_DIR>` (e.g., `YYYY_MM`) and its `input/` subdirectory:

```bash
mkdir -p <BUILD_DIR>/input
```

Download the following files into `<BUILD_DIR>/input/` using Globus (**EMBL-EBI Public Data** endpoint) or `curl`/`lftp`:

| Source Path (EMBL-EBI / AlphaFold / NCBI) | Local Path (`<BUILD_DIR>/input/`) | Approx. Uncompressed Size | Used By |
|---|---|---|---|
| `/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.dat.gz` | `uniprot_sprot.dat.gz` | ~4 GB | `1-process-inputs.sh` → `5-annotations.sh` |
| `/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz` | `uniprot_sprot.fasta.gz` | ~290 MB | `1-process-inputs.sh` → `9-processFasta-*` |
| `/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_trembl.dat.gz` | `uniprot_trembl.dat.gz` | ~630 GB | `1-process-inputs.sh` → `5-annotations.sh` |
| `/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_trembl.fasta.gz` | `uniprot_trembl.fasta.gz` | ~80 GB | `1-process-inputs.sh` → `9-processFasta-*` |
| `/pub/databases/uniprot/current_release/knowledgebase/idmapping/idmapping.dat.gz` | `idmapping.dat.gz` | ~68 GB | `4-idmapping.sh` |
| `/pub/databases/uniprot/current_release/uniref/uniref50/uniref50.xml.gz` | `uniref50.xml.gz` | ~160 GB | `6-buildUniref.sh` |
| `/pub/databases/uniprot/current_release/uniref/uniref90/uniref90.xml.gz` | `uniref90.xml.gz` | ~230 GB | `6-buildUniref.sh` |
| `/pub/databases/alphafold/accession_ids.csv` | `accession_ids.csv` | ~9 GB | `5-annotations.sh` |
| `/pub/databases/interpro/current_release/match_complete.xml.gz` | `match_complete.xml.gz` | ~440 GB | `3-finalFiles.sh` |
| `/pub/databases/interpro/current_release/entry.list` | `entry.list` | ~4 MB | `3-finalFiles.sh` |
| `/pub/databases/interpro/current_release/ParentChildTreeFile.txt` | `ParentChildTreeFile.txt` | ~700 KB | `3-finalFiles.sh` |
| `/pub/databases/interpro/current_release/names.dat` | `names.dat` | ~3.4 MB | `8-buildCounts.sh` |
| `/pub/databases/interpro/current_release/short_names.dat` | `short_names.dat` | ~1.6 MB | `8-buildCounts.sh` |
| `/pub/databases/Pfam/current_release/Pfam-A.clans.tsv.gz` | `Pfam-A.clans.tsv.gz` | ~3.1 MB | `8-buildCounts.sh` |
| `/pub/databases/ena/taxonomy/taxonomy.xml.gz` | `taxonomy.xml.gz` | ~6.3 GB | `2-taxonomy.sh` |
| *(Optional)* TIGRFAMs metadata TSV | `tigrfams.txt` | <1 MB | `8-buildCounts.sh` *(see Step 3)* |

**Operational notes on inputs:**
- **Pfam filename:** The actual filename is `Pfam-A.clans.tsv.gz` (older notes sometimes misspell it as `Pfam-A.class.tsv.gz`).
- **Taxonomy source:** Download `taxonomy.xml.gz` from the **ENA taxonomy** directory (`/pub/databases/ena/taxonomy/taxonomy.xml.gz`), which uses the `<taxonSet>` schema expected by `make_taxonomy_table.pl`. Do **not** leave `taxonomy.xml` missing when starting `builddb.pl` (Job 2 will fail immediately).
- **Files NOT read by `builddb.pl`:** `uniref100.xml.gz`, `uniref100.fasta`, and `uniparc/` are **not** used by `builddb.pl`; do not waste space downloading them for a standard legacy build.
- **Alternative FTP download script:** If Globus is unavailable, you can generate download scripts (to run on a node with outbound internet access) via:
  ```bash
  perl <EFITOOLS_DIR>/scripts/db_tools/builddb.pl \
      --dir <BUILD_DIR> \
      --download-only \
      --config-file <EFITOOLS_DIR>/conf/build.conf
  # Generates <BUILD_DIR>/build/0-download_all-up.sh and 0-download_all-ip.sh
  ```

---

## Step 2 — Running `builddb.pl`

> **Warning:** Stage 1 (`1-process-inputs.sh`) runs `gunzip input/*.gz` **in-place**, deleting `.gz` archives as it decompresses them. Make sure `input/` has enough disk space and do not re-compress files mid-run.

Run `builddb.pl` from any node with Slurm `sbatch` access (use `--no-submit` first if you want to inspect generated `.sh` scripts before submitting):

```bash
perl <EFITOOLS_DIR>/scripts/db_tools/builddb.pl \
    --dir <BUILD_DIR> \
    --db-name <DB_NAME> \
    --scheduler slurm \
    --queue <QUEUE> \
    --config-file <EFITOOLS_DIR>/conf/build.conf
```

### Common CLI Flags
- `--no-submit`: Generates all Slurm scripts in `<BUILD_DIR>/build/` without calling `sbatch`.
- `--dry-run`: Prints actions without writing scripts or submitting jobs.
- `--skip-if-exists`: Skips steps whose output file already exists (checked at script-generation time, not runtime).
- `--build-uniprot` / `--build-interpro` / `--build-counts`: Run only a subset of stages.
- `--exclude-trembl` / `--exclude-idmapping`: Build Swiss-Prot-only or skip `idmapping.tab` for smaller test runs.
- `--make-sql`: Only writes SQL import scripts and exits (no Slurm jobs submitted).

### Generated Slurm Job Graph
When run with default flags (`BUILD_UNIPROT | BUILD_INTERPRO | BUILD_COUNTS`), `builddb.pl` submits 15 Slurm jobs (~24 hours wall-clock for the batch portion):

| Job Script | Slurm Mem | Dependency | What It Runs |
|---|---|---|---|
| `1-process-inputs.sh` | `5 GB` | None | `gunzip input/*.gz`; copies TrEMBL + appends Swiss-Prot into `build/combined/combined.{fasta,dat}`; copies `hmp.tab` and strips whitespace on `gdna.tab` into `build/support/`. |
| `2-taxonomy.sh` | `100 GB` *(often OOMs; see Step 3)* | `afterok:1` | `make_taxonomy_table.pl` (`taxonomy.xml` → `output/taxonomy.tab`). |
| `3-finalFiles.sh` | `20 GB` | `afterok:1` | Runs `make_family_tables_fast_regex_legacy.pl` (`PFAM.tab`, `INTERPRO.tab`, `NCBIFAM.tab`, `CATHGENE3D.tab`, `SSF.tab`) then `make_family_tables_fast_regex_one_table.pl` (`family_accession.tab`, `interpro_meta.tab`). |
| `4-idmapping.sh` | `5 GB` | `afterok:1` | `import_id_mapping.pl` (`idmapping.dat` → `output/idmapping.tab`). |
| `5-annotations.sh` | `250 GB` | `afterok:4` | `make_annotations_table.pl` (`combined.dat` + `accession_ids.csv` + `hmp.tab` + `gdna.tab` → `output/annotations.tab` + `build/fragment_ids.tab`). |
| `6-buildUniref.sh` | `150 GB` | `afterok:1` | For `50` and `90`: `chop_uniref_xml.pl` (splits into 200k-entry XML chunks) → `make_uniref_table.pl` (`uniref{50,90}.{tab,list,fasta}`); then `merge_uniref_tables.pl` → `output/uniref.tab`. |
| `7-remove-fragments.sh` | `15 GB` | `afterok:5,6` | Extracts `is_fragment == 1` IDs from `output/annotations.tab` (`build/remove_frags/fragment_ids.list`) and runs `remove_ids_from_file.pl` on `combined.fasta`, `uniref90.fasta`, and `uniref50.fasta` to produce `*_nf.fasta`. |
| `8-buildCounts.sh` | `250 GB` | `afterok:3,6` | Runs 5× `count_families.pl` (`build/family_counts.*.tab`), 3× `create_family_info.pl` + concatenation → `output/family_info.tab`, and `cut -f1,2 Pfam-A.clans.tsv` → `output/PFAM_clans.tab`. |
| `9-processFasta-*.sh` (6 jobs) | `100 GB` each | `afterok:7` | Parallel for `combined`, `combined_nf`, `uniref90`, `uniref90_nf`, `uniref50`, `uniref50_nf`: temporarily moves FASTA into `blastdb/`, runs `formatdb -p T -o T -v 10000`, moves FASTA back, runs `diamond makedb` into `diamonddb/`. |
| `9-processFasta-pdb-split.sh` | `100 GB` | `afterok:9a..9f` | Runs `splitfasta.pl -parts 200` on `combined.fasta` into `build/pdbblast/fractions/`. *(Runs even without `--build-pdb-blast` due to a Perl precedence bug.)* |

---

## Step 3 — Monitoring & Known Failure Recovery

### Monitoring Jobs
```bash
squeue -u "$USER"
sacct -j <JOB_ID> --format=JobID,JobName,State,ExitCode,MaxRSS,Elapsed
ls -ltr <BUILD_DIR>/build/progress/
```

### Known Issues & Manual Recovery Procedures

1. **`2-taxonomy.sh` fails with OOM (`Killed` / `oom_kill`) at 100 GB:**
   - `make_taxonomy_table.pl` loads the entire ~6.3 GB `taxonomy.xml` into an `XML::LibXML` DOM tree, requiring >100 GB RAM.
   - **Fix:** Edit `<BUILD_DIR>/build/2-taxonomy.sh`:
     - Change `#SBATCH --mem=100gb` to `#SBATCH --mem=200gb` (or submit to `<MEM_QUEUE>`).
     - Remove the `#SBATCH --dependency=afterok:<JOB1>` line if Job 1 has already finished (or already purged from Slurm history).
     - Resubmit: `sbatch <BUILD_DIR>/build/2-taxonomy.sh`.
     - Ignore non-fatal `Use of uninitialized value $rank in string eq` warnings in `.stderr`.

2. **`3-finalFiles.sh` logs `Unknown option: tigrfam` in `.stderr`:**
   - **Expected/harmless:** `builddb.pl` passes `--tigrfam` to `make_family_tables_fast_regex_legacy.pl`, which rejects the flag, prints that warning, and falls back to generating all 5 default tables (`PFAM.tab`, `INTERPRO.tab`, `NCBIFAM.tab`, `CATHGENE3D.tab`, `SSF.tab`) inside `output/`. Verify `output/NCBIFAM.tab` is non-empty.

3. **`build/tigrfams_family_info.tab` is 0 bytes:**
   - `8-buildCounts.sh` passes `--input input/tigrfams.txt` to `create_family_info.pl`. If `tigrfams.txt` was not downloaded manually, `tigrfams_family_info.tab` is empty and `output/family_info.tab` contains only Pfam and InterPro entries. (If `tigrfams.txt` *is* supplied, note that `create_family_info.pl` outputs 8 columns instead of 6 for `tigrfam`, so strip the last 2 empty columns before loading `family_info.tab`.)

4. **Missing `build/12-createDbAndImportData.sql`:**
   - `builddb.pl` only writes `12-createDbAndImportData-counts.sql` during the main build run; `12-runDatabaseActions-all.sh` references `12-createDbAndImportData.sql`, which is **not generated** until you run `--make-sql` (Step 4).

5. **Parallel `9-processFasta-*.sh` jobs share `blastdb/formatdb.log` and `progress/completed.9-processFasta`:**
   - Check individual `build/progress/completed.formatdb.*.fasta` files and `build/9-processFasta-*.sh.stderr.*` logs to confirm all 6 FASTAs finished cleanly.

---

## Step 4 — Generating & Loading SQL

### 1. Generate the Base SQL Script
After all batch jobs finish, generate `mysql-createDbAndImportData.sql`:

```bash
perl <EFITOOLS_DIR>/scripts/db_tools/builddb.pl \
    --dir <BUILD_DIR> \
    --db-name <DB_NAME> \
    --make-sql \
    --db-type mysql \
    --config-file <EFITOOLS_DIR>/conf/build.conf
```

This writes `<BUILD_DIR>/build/mysql-createDbAndImportData.sql` and `<BUILD_DIR>/build/mysql-runDatabaseActions-all.sh` (note that `12-createDbAndImportData-counts.sql` was already written during Step 2).

### 2. Review `mysql-createDbAndImportData.sql`
Skim `<BUILD_DIR>/build/mysql-createDbAndImportData.sql` before loading. In particular, check that every `LOAD DATA LOCAL INFILE '...'` path points at a file that exists for **this** release (a missing file aborts the `mysql` client mid-script). Check in particular that the `proteome` block loads `<SUPPORT_DIR>/proteomes.tab` (or a regenerated copy; see [The `proteomes.tab` support file](#the-proteomestab-support-file)). Uncomment the `GENE3D` / `SSF` blocks if you need those tables loaded.

> **Note:** Older copies of `builddb.pl` emitted a duplicate `taxonomy_id` column/index in `CREATE TABLE annotations` and a malformed `proteome` `LOAD DATA` statement, which had to be hand-edited. Both are fixed in the current `builddb.pl`; if you are using an older checkout, update it first.

### 3. Create the MySQL Database & Import Tables
```bash
mysqladmin -u <DB_USER> -p -h <DB_HOST> create <DB_NAME>

mysql --local-infile=1 -u <DB_USER> -p -h <DB_HOST> <DB_NAME> \
    < <BUILD_DIR>/build/mysql-createDbAndImportData.sql

mysql --local-infile=1 -u <DB_USER> -p -h <DB_HOST> <DB_NAME> \
    < <BUILD_DIR>/build/12-createDbAndImportData-counts.sql
```

> **Note:** Check `family_counts` vs. `12-createDbAndImportData-counts.sql` destination: `12-createDbAndImportData-counts.sql` loads `family_info` and `PFAM_clans` into `<DB_NAME>` (and is also typically imported into the EFI web-server database if separate).

---

## Step 5 — ENA Table (Separate Post-Load Step)

The ENA genomic-context table (`ena` / `ena.tab`, used for genome neighborhood analysis) is **not** produced by the `builddb.pl` Slurm jobs. It is built by a **separate, external application** that processes the raw ENA data files.

> **Important:** The external ENA application performs millions of UniProt ↔ ENA ID lookups against the `idmapping` table, so it **requires the main MySQL database (Step 4) to be fully built and loaded first** — in particular the `idmapping` table. Do not start this step until the Step 4 import has completed successfully.

1. **Confirm the prerequisite:** the `idmapping` table is loaded in `<DB_NAME>`:
   ```sql
   SELECT COUNT(*) FROM idmapping;
   ```
2. **Build `ena.tab`** by running the external ENA application against the raw ENA data and pointing it at `<DB_NAME>` for `idmapping` lookups. (This is a long-running job; run it on Slurm, not the login node.) Output: a 7-column TSV matching `ena(ID, AC, NUM, TYPE, DIRECTION, start, stop)`.
3. **Place or symlink** the result at `<BUILD_DIR>/output/ena.tab`:
   ```bash
   ln -s <ENA_OUTPUT_DIR>/ena.tab <BUILD_DIR>/output/ena.tab
   ```
4. **Generate the ENA-specific SQL script:**
   ```bash
   perl <EFITOOLS_DIR>/scripts/db_tools/builddb.pl \
       --dir <BUILD_DIR> \
       --db-name <DB_NAME> \
       --build-ena \
       --make-sql \
       --db-type mysql \
       --config-file <EFITOOLS_DIR>/conf/build.conf
   ```
   With `--build-ena --make-sql`, `builddb.pl` writes only `<BUILD_DIR>/build/mysql-createDbAndImportData-ena.sql` (the main `mysql-createDbAndImportData.sql` from Step 4 is not overwritten). It also regenerates `mysql-runDatabaseActions-all.sh`, which includes both the ENA and base imports guarded by `build/progress/` completion flags; importing the ENA SQL directly (below) is simpler.
5. **Import into MySQL:**
   ```bash
   mysql --local-infile=1 -u <DB_USER> -p -h <DB_HOST> <DB_NAME> \
       < <BUILD_DIR>/build/mysql-createDbAndImportData-ena.sql
   ```
   The script drops and recreates the `ena` table and builds the `ena_acnum_Index (AC, NUM)` and `ena_ID_Index (ID)` indexes.

---

## Step 6 — Post-Build Verification & Cleanup

1. **Verify `output/` files exist and are non-empty:**
   `annotations.tab`, `taxonomy.tab`, `uniref.tab`, `idmapping.tab`, `PFAM.tab`, `INTERPRO.tab`, `NCBIFAM.tab`, `CATHGENE3D.tab`, `SSF.tab`, `family_info.tab`, `PFAM_clans.tab`, and (after Step 5) `ena.tab`.
2. **Verify sequence databases:**
   - `blastdb/`: 6 `.pal` files + `.NN.{phr,pin,psd,psi,psq}` volumes for `combined`, `combined_nf`, `uniref90`, `uniref90_nf`, `uniref50`, `uniref50_nf`.
   - `diamonddb/`: 6 `.fasta.dmnd` files matching the same 6 sets.
3. **Verify MySQL row counts:**
   ```sql
   SELECT COUNT(*) FROM annotations;
   SELECT COUNT(*) FROM taxonomy;
   SELECT COUNT(*) FROM uniref;
   SELECT COUNT(*) FROM idmapping;
   SELECT COUNT(*) FROM PFAM;
   SELECT COUNT(*) FROM INTERPRO;
   SELECT COUNT(*) FROM TIGRFAMs;
   SELECT COUNT(*) FROM family_info;
   SELECT COUNT(*) FROM proteome;
   SELECT COUNT(*) FROM ena;      -- after Step 5
   SELECT * FROM version;
   ```
4. **Cleanup temporary intermediates (once verified):**
   After MySQL import and sequence DB checks pass, `<BUILD_DIR>/build/combined/`, `<BUILD_DIR>/build/uniref/`, `<BUILD_DIR>/build/pdbblast/`, and `<BUILD_DIR>/build/remove_frags/` (~950+ GB) can be deleted; keep `output/`, `blastdb/`, `diamonddb/`, and the `.sql`/log files for provenance.

---

## Appendix — Known Legacy Data Quirks

Be aware of the following behaviors when comparing legacy outputs against the rewritten Nextflow pipeline:
- `count_families.pl` has an off-by-one bug undercounting each family's `num_members` by 1 (reporting `0` for singletons) and counts empty `""` UniRef50/90 seeds as a distinct cluster (`+1` inflation).
- `make_family_tables_fast_regex_legacy.pl` records only the **last** `<lcn>` domain interval per `<match>` (dropping earlier repeats), whereas `make_family_tables_fast_regex_one_table.pl` records all `<lcn>` intervals (but marks root InterPro entries with children as `is_leaf = 1`).
- `make_annotations_table.pl` keeps only the last `EC=` line, can blank `gn_gene` on `GN` continuation lines, and carries `CC` state across non-`CATALYTIC ACTIVITY` `-!-` comment blocks.
- `create_family_info.pl` escapes apostrophes in InterPro names as `\'`.
- `splitfasta.pl` drops the final sequence in `combined.fasta` if PDB splitting is run.
