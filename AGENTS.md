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

