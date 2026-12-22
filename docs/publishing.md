# Publishing checklist

## Before the first push

- [ ] Replace `YOUR_GITHUB_USERNAME` everywhere: `grep -rl YOUR_GITHUB_USERNAME . | xargs sed -i 's/YOUR_GITHUB_USERNAME/<you>/g'`
- [ ] Check name, affiliation and ORCID in `CITATION.cff` and `LICENSE`
- [x] Save the protocol as `validation/PROTOCOL.md`
- [ ] Confirm no reads, databases or unpublished results are in the folder: `git status --ignored`
- [ ] Run `pytest -q tests` and `bash tests/stub/run_stub_tests.sh`

## First push

```bash
git init -b main
git add .
git commit -m "ont-ghg-meta v0.1.0: pipeline, validation framework, CI"
git remote add origin https://github.com/<you>/<repo>.git   # create the empty repo on GitHub first
git push -u origin main
```

Then check the Actions tab: both CI jobs should be green.

## Pre-register the criteria

```bash
git tag -a criteria-v1 1bc1bf4 -m "Acceptance criteria v1, committed 2026-10-30 08:23 UTC. This tag was made in December 2026, after results existed; see validation/PROTOCOL.md for what the dates show."
git push origin criteria-v1
```

## Release and DOI

1. Log in to Zenodo with GitHub and switch on this repository (Zenodo → GitHub settings).
2. On GitHub: Releases → Draft a new release → tag `v0.1.0` → publish.
3. Zenodo archives the release and mints a DOI. Add the DOI badge to the README and the `doi:` field to `CITATION.cff`.

## Later releases

- Bump `version` in `CITATION.cff`, add a `CHANGELOG.md` entry, tag `vX.Y.Z`, publish a release.
- Update the validation status table in `README.md` only from scored results logged in `validation/README.md`.

## Keep private until you decide

Push as a **private** repository first if the validation or manuscript is unpublished; switch to public when ready (Settings → Danger Zone → Change visibility).
