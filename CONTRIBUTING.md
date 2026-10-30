# Contributing

Issues and pull requests are welcome.

- **Bugs:** open an issue with the command, Nextflow version, profile, and the `.nextflow.log` excerpt.
- **Pull requests:** keep each PR to one change and follow [docs/DEVELOPMENT.md](docs/DEVELOPMENT.md): contract first, test with an expected value, gates G0–G4 passing, `docs/audit.tsv` updated.
- **New genes:** add the KO to `assets/ghg_kos.tsv`, its criteria to `validation/acceptance_criteria.yaml` under a new criteria tag, and planted cases to the simulated community.
- **Validation criteria:** never edit `acceptance_criteria.yaml` in the same PR as results. Changes need a new `criteria-vN` tag and a reason in `CHANGELOG.md`.
