# EMBL-EBI / ENA Globus Sync

This workflow runs unattended syncs from the **EMBL-EBI Public Data** Globus collection to your HPC **Guest Collection** (`EFI_GUEST_COLLECTION_ID`) using a Globus service account. It is split into two independent processes:

* **`base`** — Syncs data needed to build the base EFI tools database (UniProt, AlphaFold, InterPro, Pfam, Taxonomy).
* **`ena`** — Syncs ENA sequence and WGS directories (`con-std_latest`, `wgs/public`, `wgs/suppressed`).

## 1. Directory Setup

Create the project directory structure (`bin/`, `conf/`, and `logs/`):

```bash
mkdir -p ~/globus_ebi_sync/{bin,conf,logs}
```

Expected layout:

```text
~/globus_ebi_sync/
├── README.md
├── bin/
│   └── sync_ebi_globus.sh      # Main sync script (executable)
├── conf/
│   ├── efi_base_manifest.txt   # Base EFI tools data (16 files)
│   ├── ena_manifest.txt        # ENA directories (3 directories)
│   └── globus_ebi.env          # Credentials & collection IDs (optional location)
└── logs/                       # Auto-populated with batch files and run logs
```

Make sure the script is executable:

```bash
chmod +x ~/globus_ebi_sync/bin/sync_ebi_globus.sh
```

## 2. Credentials File Location

The script looks for your environment/credentials file in this order:

1. `conf/globus_ebi.env` (relative to the parent of `bin/`)
2. `${HOME}/.globus_ebi.env`

It uses the first file it finds and logs which path was loaded. Lock down permissions on whichever file you use:

```bash
chmod 600 ~/globus_ebi_sync/conf/globus_ebi.env
# or
chmod 600 ~/.globus_ebi.env
```

Required variables inside the `.env` file:

* `GLOBUS_CLI_CLIENT_ID`
* `GLOBUS_CLI_CLIENT_SECRET`
* `EBI_COLLECTION_ID` (UUID of the EMBL-EBI Public Data collection)
* `EFI_GUEST_COLLECTION_ID` (UUID of your HPC Guest Collection)
* `SOURCE_PREFIX` (leave as `""` unless the EBI collection root is `/pub` instead of `/`)

## 3. Where to Run From

The script resolves `SCRIPT_HOME`, `CONF_DIR`, and `LOG_DIR` relative to `bin/`, and **downloads files into your current working directory** (`$(pwd)`). Always `cd` into your target download directory first, then invoke the script:

```bash
cd /path/to/target/download/dir
~/globus_ebi_sync/bin/sync_ebi_globus.sh <base|ena>
```

Before submitting a real transfer, the script displays the current directory and prompts you to confirm (`[y/N]`). Because `base` and `ena` write to distinct relative paths under your target directory (`/pub/databases/ena/...` vs. everything else), you can run them into the same root directory or completely separate ones.

> **Note:** Globus evaluates destination paths relative to the Guest Collection's root. Make sure your current working directory aligns with a valid path under `EFI_GUEST_COLLECTION_ID`.

## 4. Command-Line Usage

### First-time check (recommended)
Verify that your service account can read the source and write to your destination before submitting a transfer:

```bash
source ~/globus_ebi_sync/conf/globus_ebi.env
globus ls "${EFI_GUEST_COLLECTION_ID}:/"
globus ls "${EBI_COLLECTION_ID}:${SOURCE_PREFIX}/pub/databases/uniprot/current_release/"
```

*(If the second command returns `NotFound`, try `/databases/uniprot/current_release/` and update your manifests or `SOURCE_PREFIX` accordingly.)*

### Dry run (preview without transferring)
Generates the batch file in `logs/` and prints every source-to-destination mapping without submitting a Globus task:

```bash
cd /path/to/target/download/dir
~/globus_ebi_sync/bin/sync_ebi_globus.sh base --dry-run
~/globus_ebi_sync/bin/sync_ebi_globus.sh ena --dry-run
```

### Run the syncs
Submit either process independently:

```bash
cd /path/to/target/download/dir

# Base EFI tools database sync
~/globus_ebi_sync/bin/sync_ebi_globus.sh base

# ENA data sync
~/globus_ebi_sync/bin/sync_ebi_globus.sh ena
```

Enter `y` when prompted to confirm downloading into the current directory.

By default, the script runs with:
* `--sync-level mtime` — skips unchanged files on subsequent runs.
* `--delete` — deletes files on the destination that no longer exist on the source (within synced directories).
* `--skip-source-errors` — skips missing/unreadable source items and continues the rest of the batch.
* `--preserve-timestamp` & `--verify-checksum` — keeps source modification times and verifies data integrity.

## 5. Monitoring and Logs

* **Local logs & batch files:** Every run writes its own timestamped files in `logs/`:
  * Base sync: `efi-base-sync_<TIMESTAMP>.log` and `efi-base-sync_batch_<TIMESTAMP>.txt`
  * ENA sync: `efi-ena-sync_<TIMESTAMP>.log` and `efi-ena-sync_batch_<TIMESTAMP>.txt`
* **Globus task status:** Because `globus transfer` submits asynchronously to Globus, the script exits as soon as the task is queued. Tasks are labeled `efi-base-sync-<TIMESTAMP>` or `efi-ena-sync-<TIMESTAMP>`. Check progress with:
  ```bash
  globus task list
  globus task show <TASK_ID>
  ```
  You can also monitor progress in the Globus web app under **Activity**.
