# Releasing

Publishing a GitHub release uploads the package to PyPI and archives the repository on Zenodo.

## Once, before the first release

1. **PyPI:** under [Publishing](https://pypi.org/manage/account/publishing/), add a pending GitHub publisher:

   | Field | Value |
   |---|---|
   | PyPI project name | `universal-effective-medium-theory` |
   | Owner | `ariahosseini` |
   | Repository name | `Universal-Effective-Medium-Theory` |
   | Workflow name | `release.yml` |
   | Environment name | `pypi` |

2. **Zenodo:** sign in with GitHub, open the [GitHub page](https://zenodo.org/account/settings/github/), and switch this repository on. Only releases made after that get a DOI.

## Each release

1. Set `version` in `pyproject.toml` and merge it. PyPI never accepts the same version twice.
2. Publish a GitHub release tagged `v` plus that version, such as `v0.1.0`. The upload stops if they differ.
3. After the first release, add the Zenodo DOI for all versions to `README.md` and `CITATION.cff`.

`.zenodo.json` sets the title, authors and description of the Zenodo record. Zenodo uses it instead of `CITATION.cff`.
