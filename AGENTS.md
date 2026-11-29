# RTKLIB development policies

These permanent policies apply to all work in this repository.

## Upstream compatibility and algorithm changes

- Preserve compatibility with upstream RTKLIB, including its interfaces, data
  formats, and established build workflows.
- Minimize changes to existing RTKLIB algorithms. Keep changes focused on the
  approved problem and preserve established behavior outside that scope.
- Obtain explicit owner approval before modifying any RTKLIB algorithm,
  including numerical methods and physical models. Investigation and proposals
  may proceed before approval; implementation of algorithm changes must wait.
- Provide scientific and mathematical justification for numerical and physical
  model corrections. Explain the relevant equations, assumptions, units,
  conventions, numerical considerations, and expected corrected behavior, as
  applicable. Support corrections with validation evidence and relevant sources.
- Add regression tests in the repository's native test framework for confirmed
  defects. Tests must reproduce the defect and check the corrected behavior.
- Use textbook-quality comments for new algorithms. Explain their purpose,
  mathematical or physical basis, assumptions, important numerical choices,
  and limitations so an experienced engineer can understand the reasoning.
- Avoid unrelated refactoring and formatting changes.

## Git operations

- Never perform Git operations that change repository or remote state. In
  particular, never stage files, commit, push, create or change branches, reset,
  or rebase.
- Read-only Git inspection is permitted unless the current task prohibits it.
- The owner performs all Git operations that change repository state manually.

## Reporting policy

- Write all investigation, audit, implementation, and validation reports as
  Markdown files (`.md`) under `/codex-reports`, outside the repository.
- Before writing a report, verify that `/codex-reports` is mounted and writable.
  If it is unavailable, explain the limitation in chat; do not save reports in
  the repository or another fallback location.
- Use unique filenames beginning with sequential three-digit prefixes:
  `000_`, `001_`, `002_`, and so on, followed by a descriptive name and `.md`.
  Inspect existing report filenames and increment the highest existing prefix
  by one; start at `000` when no reports exist.
- Never overwrite previous reports or reuse an existing prefix.
- After each report, provide a concise, self-contained chat summary that
  distinguishes confirmed defects, unverified concerns, non-blocking
  limitations, and recommendations. Include the key impact, validation
  evidence, and any decisions or actions needed from the owner. The owner does
  not routinely read full reports, so the summary must stand on its own.

### First environment validation report

The first report following container initialization must be:

`/codex-reports/000_rtklib_development_environment_validation.md`

Do not create this report, including a placeholder, until the development
container has been launched and its environment verified.
