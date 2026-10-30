# Instructions for coding agents (Claude Code, Codex, others)

Read `docs/DEVELOPMENT.md` first. The rules below are not optional.

1. Plan before code: state the audit id(s) from `docs/audit.tsv`, files to touch, output contract, and the test that will prove the change.
2. Never declare a task done until gates G0–G4 pass locally (commands in `docs/DEVELOPMENT.md`). Paste the final lines of each gate in your summary.
3. Output changes start in `assets/contracts.yaml`. Stage names `raw`, `qc_pass`, `host_removed` are fixed.
4. Every multi-threaded tool receives `${task.cpus}`. Light single-threaded processes keep the 1-CPU default.
5. Do not edit `validation/acceptance_criteria.yaml` in the same change as any validation result.
6. Do not mark an audit row `tested` unless the named test exists and exercises that requirement with an expected value.
7. Prefer extending `tests/minidata` (known-by-construction answers) over adding untested features.
8. Report what you could not verify, by audit id.

Reusable procedure: `.claude/skills/stage-gated-feature/SKILL.md`.
