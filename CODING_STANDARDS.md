# Nextflow & Python Coding Standard

Follow these conventions when writing or modifying Nextflow workflows/modules and Python scripts in this repository. When editing an existing file, match its local conventions unless refactoring as part of the task.

---

## 1. Nextflow (`.nf` and `.config`)

### 1.1 Indentation & Spacing
- Use **4 spaces** per indentation level (no tabs).
- **Blank lines:**
  - Leave **1–2 blank lines** between top-level declarations (`include`, `def`, `process`, `workflow`).
  - Leave a **blank line before and after** every logical block inside `workflow` bodies, `script:` blocks, and helper functions (e.g., before a comment introducing the next pipeline step).
  - Inside a `process`, separate directive groups (`tag`/`label`/`cpus`/`memory`/`publishDir`/`errorStrategy`), `input:`, `output:`, and `script:` with blank lines.
- **Block alignment inside `process`:**
  - Directives and `input:` / `output:` / `script:` headers: **4 spaces**.
  - Items under `input:` and `output:`: **8 spaces**.
  - Groovy prep statements and the `"""..."""` shell block under `script:`: **4 spaces**.
- **Block alignment inside `workflow`:**
  - Entry `workflow { ... }` and `workflow.onComplete { ... }` bodies: **4 spaces**.
  - Named subworkflows (`workflow NAME { ... }`): `take:`, `main:`, `emit:` at **4 spaces**; their contents at **8 spaces**.

### 1.2 Imports (`include`)
- Place all `include` statements at the top of the file.
- Use a single line for 1–4 symbols separated by `; `. For larger import lists, use a multi-line block sorted alphabetically:
  ```groovy
  include {
      all_by_all_blast;
      blastreduce;
      create_blast_db;
      sort_and_split_fasta
  } from "../../shared/nextflow/blast.nf"
  ```

### 1.3 Naming Conventions
- **Named workflows:** `UPPER_SNAKE_CASE` (e.g., `ALL_BY_ALL`, `IMPORT_AND_FILTER`, `COLOR_AND_RETRIEVE`).
- **Processes:** `lower_snake_case`, verb-first (e.g., `filter_ids`, `compute_clusters`, `get_sequences`).
- **Groovy helper functions (`def`):** `camelCase` (e.g., `memoryBudget`, `prepareJobName`, `normalizeAllByAllEngine`) to distinguish them from `snake_case` processes.
- **Variables & channels:** `lower_snake_case`. Use a `_ch` suffix when helpful to distinguish a channel from a scalar or path (e.g., `repnode_pct_ch`, `msa_ch`, `input_file_ch`).
- **Process labels:** `APP_<tool>` for tool-scoped resource profiles (`APP_duckdb`, `APP_cd_hit`, `APP_muscle`) and `TASK_<name>` for task-scoped profiles (`TASK_axa`, `TASK_create_ssn`, `TASK_import_BLAST`).

### 1.4 Process Structure & Shell Scripts
- Order directives and blocks consistently:
  1. `tag`
  2. `label`
  3. `cpus` / `memory` (when parameterized on the process)
  4. `publishDir`
  5. `errorStrategy`
  6. `input:`
  7. `output:`
  8. `script:`
- Prefer explicit `script:` headers, with Groovy `def` prep variables placed directly below `script:` and above `"""`.
- Format multi-line CLI invocations with `\` line continuations and one flag per 4-space-indented line. Place **required arguments before optional/extra arguments** (`${extra_args}` last):
  ```groovy
  script:
  def extra_args = params.all_by_all_extra_args ?: ""
  """
  blastp \
      -query ${frac} \
      -db ${blast_db_name} \
      -num_threads ${task.cpus} \
      -out ${frac}.tab \
      ${extra_args}
  """
  ```
- Inside `"""..."""`, use `${var}` (with braces) for Nextflow/Groovy interpolations, `$projectDir/...` for repo-relative script paths, and escape shell variables and command substitutions (`\$VAR`, `\${VAR}`, `\$(...)`).
- When passing memory limits to tools (DuckDB, CD-HIT, MMseqs2), use `memoryBudget(task.memory)` from `pipelines/shared/nextflow/util.nf` so tools stay safely below scheduler memory allocations.

### 1.5 Channels, `emit:`, and Return Values
- **Process outputs:**
  - Processes with **multiple outputs** must name every output with `emit:` (`path "edgelist.txt", emit: edgelist`). Prefer unquoted identifiers (`emit: foo`).
  - Single-output processes may omit `emit:` unless a named handle improves readability at call sites.
- **Subworkflow `emit:` blocks:**
  - Expose outputs explicitly. Re-bind when renaming (`cluster_stats = cluster_data.stats`), or emit bare local channel names when they already match the public output name (`fasta_file`, `cluster_colors`).
- **Conditional branches (`if` / `else`):**
  - Always assign the same output channel variables in every branch so downstream code and `emit:` blocks never receive `null`.
  - Use `Channel.empty()` for unused subworkflow outputs and `Channel.value([])` as an empty placeholder for optional `path` process inputs.
  - Guard optional `path` inputs passed as `Channel.value([])` either in Groovy (`def arg = opt_file ? "--flag ${opt_file}" : ""`) or in Bash (`if [ -n "${opt_file}" ] && [ -f "${opt_file}" ]; then ...`).
- **Value vs. queue channels & operator chaining:**
  - Convert single-item outputs to reusable value channels (`.first()`, `.collect()`, or `Channel.value(...)`) before combining with multi-item queue channels.
  - Break multi-step channel transformations onto separate 4-space-indented lines starting with `.`:
    ```groovy
    residues_ch = counted_residues_ch
        .map { aa, threshold, pos_file, pct_file, seq_type -> tuple(seq_type, aa, pos_file, pct_file) }
        .groupTuple(by: [0, 1])
    ```
- **Entry workflows:**
  - Call `writeRunInfo()` as the first statement in `workflow { ... }` and `writeRunCompletion()` inside `workflow.onComplete { ... }`.

### 1.6 Configuration & Parameters (`conf/default_params.config`)
- Declare **all** workflow parameters in `conf/default_params.config` with sensible defaults (`null` for optional/unset parameters) and an aligned inline `//` comment documenting purpose and valid values.

### 1.7 Comments
- Use `//` for Nextflow/Groovy comments and `#` for Bash comments inside `"""..."""`.
- Place a brief `//` comment above each logical step in `workflow` `main:` blocks. In long multi-phase workflows, separate major phases with 3-line step banners:
  ```groovy
  //
  // STEP 1: PARSE THE SSN
  //
  ```
- Document non-trivial Groovy helper functions (`def`) with a leading `//` comment block directly inside the function body explaining purpose, edge cases, and return/null behavior.
- Use aligned trailing `//` comments on `input:` / `output:` lines when a process takes or produces many files whose roles are not obvious from filenames.

---

## 2. Python (`.py`)

### 2.1 Indentation, Spacing & Line Wrapping
- Follow PEP 8 with **4 spaces** per indentation level (no tabs).
- **Blank lines:**
  - **2 blank lines** between top-level functions, classes, and the `if __name__ == "__main__":` block.
  - **1 blank line** between methods inside a class.
  - **1 blank line before and after** logical blocks inside functions (initialization, validation, computation loop, file I/O, `return`).
- Wrap long `parser.add_argument(...)` calls, function signatures, and multi-argument calls onto separate 4-space-indented lines with trailing commas on the last argument.
- Prefer double quotes (`"..."`) for strings, docstrings, and f-strings (single quotes are fine inside strings or SQL snippets to avoid escaping).

### 2.2 Imports
- Place all imports at the top of the file in 3 groups separated by a single blank line, alphabetized within each group:
  1. Standard library (`argparse`, `json`, `os`, `re`, `sys`, ...)
  2. Third-party libraries (`duckdb`, `igraph`, `matplotlib`, `pandas`, `pyarrow`, ...)
  3. Local/project modules (`pyEFI`, `shared_args`, `network`, ...)

### 2.3 Naming & Type Annotations
- `snake_case` for functions, variables, and module filenames; `PascalCase` for classes; `UPPER_SNAKE_CASE` for module-level constants.
- CLI flags use `--kebab-case` (mapping to `args.snake_case`).
- Annotate function parameters and return types (e.g., `def check_args(args: argparse.Namespace) -> argparse.Namespace:`). Prefer built-in generic types (`dict[str, list[str]]`, `tuple[dict, dict]`) on Python 3.9+, or match the file's existing `typing` style when making minimal edits.

### 2.4 CLI Script Structure
- Executable scripts in `bin/` include `#!/usr/bin/env python3`.
- Keep script structure uniform:
  1. Imports and module constants
  2. Argument parsing and validation:
     - Reusable/shared CLI scripts: `add_args(parser)`, `create_parser() -> argparse.ArgumentParser`, and `check_args(args: argparse.Namespace) -> argparse.Namespace`
     - Standalone pipeline scripts: either the same `create_parser()` + `check_args()` split, or a single `get_args() -> argparse.Namespace`
  3. Modular processing functions (or classes)
  4. `if __name__ == "__main__":` entry point that parses/validates args and invokes the processing functions (avoid putting large blocks of business logic directly under `__main__`)
- **Argument validation (`check_args`):**
  - Check all required files/conditions using a `fail = False` flag so every error is printed before exiting (`exit(1)` or `sys.exit(...)`), rather than failing on only the first missing path.
  - Normalize validated paths with `os.path.abspath(...)`.
- **File I/O:**
  - Always use `with open(...) as fh:` context managers.
  - Write pretty-printed JSON with `json.dump(data, fh, indent=4)` followed by a trailing newline (`fh.write("\n")`).

### 2.5 Docstrings & Comments
- Use **NumPy-style docstrings** on classes and non-trivial functions/methods, with `"""` on its own opening and closing lines:
  ```python
  def get_node_id_mapping(id_map_file: str) -> tuple[dict, dict, int]:
      """
      Load a file mapping node index to sequence ID and metanode size.

      Parameters
      ----------
          id_map_file
              Path to the TSV file containing the mapping

      Returns
      -------
          dict mapping node index to sequence ID
          dict mapping node index to metanode size
          maximum node index value
      """
  ```
- Trivial boilerplate helpers (`create_parser`) may use a one-line docstring or omit it.
- Place `#` comments directly above logical blocks (preceded by a blank line) to explain **why** — domain rules, input/output column formats, edge-case handling, or multi-step SQL queries. Do not add comments that merely restate obvious code.
