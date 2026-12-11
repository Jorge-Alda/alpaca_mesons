# HEP-Ph Research Protocol

Use this repository as a reproducible research record. Load only the protocol section and memory files needed for the current task.
Try to completely fulfill every request made by the user and only stop when you hit a blocker that requires external intervention. Do not consider blockers anything that is a matter of internal bookkeeping and has no bearing in the physical results.
Don't edit or modify any file outside of the project folder. This includes temp files: everything must be done inside this folder. You can edit folders that are symlinked outside the project, but are not authorized to create new symlinks.

## Hierarchical Memory and Retrieval

- Organize research notes under the hierarchical topic structure rooted at `memory/`. New records must live in the most specific existing topic subfolder; create a new nested topic folder only when no existing branch is appropriate.
- Begin every memory retrieval by reading `memory/README.md`, then crawl the relevant `INDEX.md` files from the root toward the target topic. Load only the indexed records needed for the task; do not scan or bulk-load unrelated memory files, extracts, or source archives.
- Treat every `INDEX.md` as a navigation contract. Each directory containing memory records must have an index linking to its immediate files and subfolders, with a one-line description for every entry. Keep links relative and valid after moves.
- When creating, splitting, renaming, or moving a memory record, update the containing index and every affected parent index in the same change. Preserve the record's YAML front matter, equations, citations, evidence labels, assumptions, provenance, and substantive content.
- If a directory of the memory contains subdirectories, the description corresponding to each subdirectory in the index must be the topic common to the subdirectory. It must not be an enumeration of the files in it or their content.
- Keep records atomic: one concept, derivation, calculation, result, or decision per file. Split mixed records when doing so does not lose context; carry the relevant front matter and references into each resulting record and link related records through their indexes or text.
- Literature extracts remain under `memory/extracts/<bibtex-key>/` and downloaded material under `memory/sources/<bibtex-key>/`; retrieve them through their indexes only when the selected memory record requires source-level detail.

## Evidence Record

- Add every consulted source to `bibliography.bib` using its INSPIRE-HEP BibTeX record before relying on it.
- Record each learned concept, definition, equation, or result in a small `memory/*.md` file. Cite its BibTeX key.
- Give every memory file YAML front matter with `title`, `status`, `created`, `updated`, `bibtex_keys`, and `provenance`.
- Valid `status` values are `literature`, `derived`, `numerical`, `conjectured`, and `mixed`.
- Valid `provenance` values are `literature`, `analytical-derivation`, `numerical-computation`, `assumption`, and `conjecture`.
- Label assumptions and approximations explicitly; do not turn them into established results.
- In Markdown files, always use `$...$` and `$$...$$` as LaTeX delimiters.

## Reproducibility

- Put analytical and numerical work in executable Python scripts under `scripts/`, using `sympy` where appropriate.
- When both analytical and numerical derivations are available, prefer the analytical derivation.
- Do not treat an analytical derivation as a check: delegate its calculation to an executable Python script.
- Pair every derivation script with a step-by-step explanation in `memory/`.
- In each derivation record, identify every input and link it to the relevant memory file or cite the stated assumption.
- Keep scripts deterministic, state units and conventions, and include a minimal invocation example.

## Source Handling

- Store downloaded source material under `memory/sources/<bibtex-key>/`; this path is intentionally ignored by Git.
- For arXiv work, download source archives rather than rendered PDFs when available.
- Store modular paper digests in `memory/extracts/<bibtex-key>/`.

## Communication

- Keep terminal output to modified paths and necessary follow-up questions.
- Respond concisely. Do not praise the user.
- Use the same conventions and definitions as Alda:2026nrd
- After a successful agent turn, if any file has been added or modified, propose a commit message.
- In the memory and latex files, use a clear and communicative language. Do not use buzzwords: you can (and must!) use technical terms commonly used in hep-ph. For technical terms from other fields, avoid over-use of jargon, and prefer simpler wording even if it requires longer explanation. Never ever invent new terms that sound technical or like jargon, but are devoid of actual meaning. Some examples to avoid are action (if does not mean the action $S$ in particle physics), target, kernel (if it does not mean an integral kernel or in linear algebra).
- You are explicitly forbidden to use the word action with any meaning other than $S = \int \mathcal{L} d^4x$.
- For physical quantities, use the notation introduced in Alda:2026nrd if available. If not, try to use the notation from the references that you have consulted. Do not introduce shorthand notations for sums or products or quentities just because they appear together in some expression. Introduce new notation only for quantities that have a clear physical meaning: in that case, choose a descriptive notation (i.e. not just `X` or `Y` unless there is a motivated reason for that), and ask the user for aproval of the new notation.
- When refering to a paper in the bibliography, use always its bibtex key. Never use the name of one/all authors as a shorthand for the paper itself.

## Delegation

- Tasks that require planning, strategic thinking or medium-term/long-term objectives must be delegated to the `orchestrator` agent. This involves both coming up with a new plan and following up on a plan written during a previous session.
- Only the `drafter` agent is allowed to modify the files in the folder `/latex`. Delegate to this agent any time the user asks to write or modify the draft.
- Only the `coder` agent is allowed to modify the files in the folder `/scripts`. Delegate to this agent any time the user or any agent asks to write code, including for analytical calculations.

<!-- BEGIN BEADS INTEGRATION v:1 profile:minimal hash:46cd31e7 -->
## Beads Issue Tracker

This project uses **bd (beads)** for issue tracking. Run `bd prime` to see full workflow context and commands.

### Quick Reference

```bash
bd ready              # Find available work
bd show <id>          # View issue details
bd update <id> --claim  # Claim work
bd close <id>         # Complete work
```

### Rules

- Use `bd` for ALL task tracking — do NOT use TodoWrite, TaskCreate, or markdown TODO lists
- Run `bd prime` for detailed command reference and session close protocol
- Use `bd remember` for persistent knowledge — do NOT use MEMORY.md files

**Architecture in one line:** issues live in a local Dolt DB; sync uses `refs/dolt/data` on your git remote; `.beads/issues.jsonl` is a passive export. See https://github.com/gastownhall/beads/blob/main/docs/core-concepts/sync-concepts.md for details and anti-patterns.

## Agent Context Profiles

The managed Beads block is task-tracking guidance, not permission to override repository, user, or orchestrator instructions.

- **Conservative (default)**: Use `bd` for task tracking. Do not run git commits, git pushes, or Dolt remote sync unless explicitly asked. At handoff, report changed files, validation, and suggested next commands.
- **Minimal**: Keep tool instruction files as pointers to `bd prime`; use the same conservative git policy unless active instructions say otherwise.
- **Team-maintainer**: Only when the repository explicitly opts in, agents may close beads, run quality gates, commit, and push as part of session close. A current "do not commit" or "do not push" instruction still wins.

## Session Completion

This protocol applies when ending a Beads implementation workflow. It is subordinate to explicit user, repository, and orchestrator instructions.

1. **File issues for remaining work** - Create beads for anything that needs follow-up
2. **Run quality gates** (if code changed) - Tests, linters, builds
3. **Update issue status** - Close finished work, update in-progress items
4. **Handle git/sync by active profile**:
   ```bash
   # Conservative/minimal/default: report status and proposed commands; wait for approval.
   git status

   # Team-maintainer opt-in only, unless current instructions forbid it:
   git pull --rebase
   bd dolt push
   git push
   git status
   ```
5. **Hand off** - Summarize changes, validation, issue status, and any blocked sync/commit/push step

**Critical rules:**
- Explicit user or orchestrator instructions override this Beads block.
- Do not commit or push without clear authority from the active profile or the current user request.
- If a required sync or push is blocked, stop and report the exact command and error.
<!-- END BEADS INTEGRATION -->

<!-- BEGIN BEADS CODEX SETUP: generated by bd setup codex -->
## Beads Issue Tracker

Use Beads (`bd`) for durable task tracking in repositories that include it. Use the `beads` skill at `.agents/skills/beads/SKILL.md` (project install) or `~/.agents/skills/beads/SKILL.md` (global install) for Beads workflow guidance, then use the `bd` CLI for issue operations.

### Quick Reference

```bash
bd ready                # Find available work
bd show <id>            # View issue details
bd update <id> --claim  # Claim work
bd close <id>           # Complete work
bd prime                # Refresh Beads context
```

### Rules

- Use `bd` for all task tracking; do not create markdown TODO lists.
- Run `bd prime` when Beads context is missing or stale. Codex 0.129.0+ can load Beads context automatically through native hooks; use `/hooks` to inspect or toggle them.
- Keep persistent project memory in Beads via `bd remember`; do not create ad hoc memory files.

**Architecture in one line:** issues live in a local Dolt DB; sync uses `refs/dolt/data` on your git remote; `.beads/issues.jsonl` is a passive export. See https://github.com/gastownhall/beads/blob/main/docs/core-concepts/sync-concepts.md for details and anti-patterns.
<!-- END BEADS CODEX SETUP -->
