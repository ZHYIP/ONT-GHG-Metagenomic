# Release steps for the repository owner

Only the owner can do these: they need your GitHub and Zenodo login. Do them in this order. Steps marked **final** cannot be
taken back.

## 1. Once: the tools image

1. GitHub → Actions → "Containers" → Run workflow, "publish" not ticked. It builds the image, runs `-profile test,docker` and
   checks every answer. Fix what fails before you go on.
2. Run it again with "publish" ticked. **Final**: our first upload (2026-12-27) was public at once, and a public package cannot be
   made private again [1]. Do this once per tag, because a second upload replaces the image that others already use.
3. Open the package page without being logged in. If it is not there: your profile → Packages → `ont-ghg-meta-tools` → Package
   settings → Change visibility → Public.
4. Copy the digest from the log into the table in [containers/README.md](../containers/README.md).

## 2. Once: connect Zenodo

Log in at zenodo.org with GitHub → account menu → GitHub → switch this repository on. Do this **before** the next release:
Zenodo reacts to new releases only, so v0.6.1 and older get no DOI this way. [2]

Zenodo reads the title, abstract, authors, keywords and licence from `CITATION.cff`, and the version from the release tag. If a
`.zenodo.json` exists it wins and `CITATION.cff` is not read at all [3]. We therefore keep no `.zenodo.json`: one file, one truth.

## 3. Each release

1. Same version in `nextflow.config` (`manifest.version`) and `CITATION.cff`, today's date in `date-released`; `CHANGELOG.md`:
   rename `[Unreleased]`. `pytest -q tests` fails if the two versions differ.
2. Gates G0 to G4 pass (`docs/DEVELOPMENT.md`), and the Containers workflow passes.
3. GitHub → Releases → Draft a new release → new tag `vX.Y.Z` → paste the changelog section → Publish.
4. Zenodo → GitHub → this repository: the release shows a DOI after a few minutes. If it shows an error instead, the message
   names the field in `CITATION.cff`. **Final after 30 days**: until then you can delete the record or replace its files
   yourself; after that only its access can be restricted, and files change only for copyright or personal data [4].
5. Look on the record page for the DOI of this version and the one for all versions (that Zenodo gives both is not in the sources
   below). Put the one for all versions into `CITATION.cff` (`doi:`) and as a badge into the README, with the next commit. A paper
   cites the DOI of the version it used.

Never move or reuse a tag that has a DOI. The tags `criteria-v1`, `env-hypotheses-v1` and `mocks-v1` are evidence of what was
fixed when: never move them either.

## 4. The curated database

A record of its own, made by hand: [database_release.md](database_release.md).

## 5. Bioconda: not now

Bioconda takes packages specific to bioinformatics, from a tarball at a stable address with a checksum, a licence and a test [5].
We could meet that, but there is nothing to install: the scripts in `bin/` are steps of this workflow, with no use of their own,
and Nextflow already fetches the workflow, its scripts and the tools by version. A recipe would be a second copy to keep in step
with every release. Look at it again when people ask for the counting step alone (`bin/ghg_read_counts.py` on their own DIAMOND
hits); that would be a small `noarch: python` package.

## Sources

Read on 2026-12-24 in the source repositories of the services; the web pages themselves may have changed their wording.

1. github/docs 4810584, `content/packages/learn-github-packages/configuring-a-packages-access-control-and-visibility.md`
2. inveniosoftware/invenio-github 8d02789, `invenio_github/templates` ("Flip the switch", "Create a release"). That older
   releases get no DOI is our reading of "each new release".
3. zenodo/zenodo-rdm 5d34445, `site/zenodo_rdm/vcs/release.py`, `build_metadata`; fields: `vcs/schemas.py`, `CitationMetadataSchema`
4. zenodo/zenodo-rdm 5d34445, `site/zenodo_rdm/assets/semantic-ui/js/zenodo_rdm/src/support/faqData.js`
5. bioconda/bioconda-docs cc786f1, `source/contributor/guidelines.rst`
