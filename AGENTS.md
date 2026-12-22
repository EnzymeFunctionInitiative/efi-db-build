# Repository Agent Instructions

## 1. Core Governance & Accountability
- **Human Ownership:** You act strictly as a development instrument. Never add yourself to `Co-authored-by:` Git trailers, `CITATION.cff`, or license headers.
- **No Committed Session Logs:** Never commit raw prompts, chat transcripts, or temporary planning scratchpads to the repository.
- **Protected Branch Guardrail:** Never modify files or create commits directly on `main`, `master`, or default release branches unless explicitly instructed to hotfix in place.
- **Data & Infrastructure Boundaries:**
  - Never hardcode or output local filesystem paths (e.g., `/home/...`, `/dev/shm/...`), internal Slurm partition/node names, or institutional credentials.
  - Never read, index, or copy large external datasets, reference databases, or binary artifacts into the workspace unless explicitly instructed.

## 2. Issue Execution Workflow
When assigned a GitHub issue or refactoring task, follow these stages in order:

1. **Branch & Issue Preflight (Stop & Confirm):**
   - Run `git branch --show-current` before reading files or making edits.
   - **If on `main` or `master`:** Stop immediately. Warn the user that the workspace is on a protected branch and ask whether to create a new feature branch (suggesting a name like `issue-<num>-<short-slug>`) or stay on the current branch.
   - **If on an existing non-default branch:** State the active branch name and ask whether to continue on it or cut a new branch before proceeding.
   - **Issue Number Check:** Extract the issue number from the prompt or branch name (e.g., `issue-42` or `42-fix-parser`). If no issue number can be inferred, ask for it before starting work (or confirm if the task is unlinked)
2. **Scope & Plan First:**
   - Read only the files directly relevant to the issue. Do not scan unrelated legacy scripts, build directories, or large data files.
   - Before modifying code, a concise **3–6 bullet execution plan** identifying target files, expected behavior changes, and edge cases. 
3. **Minimal, Idiomatic Changes:**
   - Keep diffs focused strictly on the issue scope. Do not perform unrequested formatting sweeps or drive-by refactors.
   - Preserve existing public APIs, CLI flags, and exit-code contracts unless the issue explicitly specifies changing them.
4. **Verify Before Finishing:**
   - Run the project's test suite, linter, and static analysis checks locally.
   - For changes touching bioinformatics, numerical, or data-transformation logic, run regression tests proving output equivalence against baseline fixtures (or explicitly flag what could not be verified).

## 3. Git Commit Conventions
- Keep commits atomic and scoped to logical units of work.
- Do **not** run `git push` unless explicitly instructed.
- Append a provenance trailer block (separated from the commit body by a blank line) to any commit containing substantial AI-generated changes:
  ```text
  Assisted-by: <Model Name> via <Client/Harness>
  Verification: <test/linter commands run, or "unverified">
  Human-Reviewed: <yes | no | partial>
  Refs: #<issue-number>
  ```

## 4. Coding Standards (Nextflow & Python)
See `CODING_STANDARDS.md` for the complete style reference. When making minimal edits to existing files, match local conventions unless refactoring is requested.

### Nextflow (`*.nf`, `*.config`)
- **Spacing & layout:** 4-space indentation (no tabs); leave blank lines between top-level declarations, inside `process` blocks (directives, `input:`, `output:`, `script:`), and before/after logical blocks in workflows, functions, and scripts.
- **Naming & labels:** `UPPER_SNAKE_CASE` named workflows, `lower_snake_case` processes and variables/channels (`_ch` suffix when helpful), `camelCase` Groovy helpers (`def`), and `APP_<tool>` / `TASK_<name>` process labels.
- **Scripts & CLI calls:** Use explicit `script:` blocks, one flag per 4-space-indented line with `\` continuations, and place required arguments before optional/extra arguments (`${extra_args}` last). Use `${var}` for Groovy/Nextflow interpolation, escape Bash variables/substitutions (`\$VAR`, `\${VAR}`, `\$(...)`), and pass tool memory limits through `memoryBudget(task.memory)`.
- **Channels & returns:** Name every output with `emit:` on multi-output processes and expose outputs explicitly in subworkflow `emit:` blocks. Assign all output channel variables in every `if`/`else` branch using `Channel.empty()` for unused outputs and `Channel.value([])` for optional `path` inputs (guarded in Groovy or Bash). Convert single-item outputs to value channels (`.first()`, `.collect()`, `Channel.value(...)`) before combining with queue channels, and call `writeRunInfo()` / `writeRunCompletion()` in entry workflows.
- **Parameters & comments:** Declare all workflow parameters in `conf/default_params.config` (`null` when unset) with inline `//` comments. Use `//` comments above workflow steps, 3-line step banners in long multi-phase workflows, and leading `//` comment blocks inside non-trivial helper functions.

### Python (`*.py`)
- **Spacing & imports:** Follow PEP 8 with 4-space indentation; 2 blank lines between top-level defs/classes/`if __name__ == "__main__":`, 1 blank line between class methods, and blank lines before/after logical blocks inside functions. Group imports in 3 alphabetized blocks (stdlib, third-party, local).
- **Naming & typing:** `snake_case` functions/variables/modules, `PascalCase` classes, `UPPER_SNAKE_CASE` constants, `--kebab-case` CLI flags, and type annotations on function parameters and return types.
- **CLI structure & I/O:** Structure scripts with `add_args`/`create_parser`/`check_args` (or `get_args`) and keep business logic out of `if __name__ == "__main__":`. In `check_args`, validate all conditions with a `fail = False` flag before exiting and normalize paths with `os.path.abspath(...)`. Use `with open(...)` context managers and end written JSON/text files with a trailing newline.
- **Docstrings & comments:** Use NumPy-style docstrings (`Parameters` / `Returns`) on classes and non-trivial functions/methods, and `#` comments above logical blocks explaining *why*.

