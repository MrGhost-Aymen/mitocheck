# Releasing mitocheck

Steps for the first public release (0.1.0). Run them in WSL from the `mitocheck` folder.

## 1. Clean the folder and put the test workflow in place

Delete the leftovers of test runs, and move the GitHub Actions workflow to the folder GitHub reads it from
(remote tools are not allowed to write inside `.github/`, so it was saved in `ci/`):

```bash
rm -rf examples/_old_run examples/aymen_genomes examples/example_report/work* examples/work
mkdir -p .github/workflows && mv ci/tests.yml .github/workflows/tests.yml && rmdir ci
```

## 2. Put your GitHub user name in two files

Replace the placeholder with your GitHub user name:

```bash
sed -i 's/OLD_NAME/your-github-name/g' CITATION.cff pyproject.toml README.md
```

## 3. Create the repository on GitHub

On github.com: **New repository** → name `mitocheck`, **Public**, and do **not** add a README, licence or .gitignore
(they are already here).

## 4. First commit and push

```bash
git init -b main
git add .
git commit -m "mitocheck 0.1.0"
git remote add origin https://github.com/your-github-name/mitocheck.git
git push -u origin main
```

GitHub asks for a login: use your user name and a personal access token (Settings → Developer settings → Personal
access tokens) as the password, or use `gh auth login` if the GitHub CLI is installed.

After the push, open the **Actions** tab: the `tests` workflow installs miniprot and BLAST+ from bioconda and runs the
tests on Python 3.9 and 3.12. It should turn green in a few minutes.

## 5. Connect Zenodo (once)

1. Log in at https://zenodo.org with your GitHub account.
2. Go to **Account → GitHub**, find `mitocheck` in the list and switch it **On**.

From now on, every GitHub release is archived on Zenodo with its own DOI. The title, authors and licence come from
`.zenodo.json`.

## 6. Make the release

On GitHub: **Releases → Draft a new release** → tag `v0.1.0`, title `mitocheck 0.1.0`, paste the 0.1.0 section of
`CHANGELOG.md` as the description → **Publish release**.

Within a few minutes Zenodo shows the archive and its DOI. Then:

- add the DOI badge to `README.md` (Zenodo gives the Markdown on the record page)
- add the DOI to `CITATION.cff` (`doi: 10.5281/zenodo.XXXXXXX`)
- put the GitHub URL and the DOI in the manuscript's Availability of data and materials section

## 7. Next: bioconda

Bioconda builds from a tagged GitHub release. Once 0.1.0 is out, a recipe (`meta.yaml`) is submitted as a pull
request to https://github.com/bioconda/bioconda-recipes. After it is merged, users install with
`conda install -c bioconda mitocheck`, and the tool can be wrapped for Galaxy.
