# Releasing mitocheck 0.2.0 (plastid mode)

Run these in WSL from the `mitocheck` folder. 0.1.0 is already on GitHub and Zenodo, so this is an update.

## 1. Test

```bash
pip install -e .
python -m pytest tests/        # 4 tests: 2 mitochondrial, 2 plastid; needs miniprot and BLAST+ on PATH
mitocheck --version            # should print 0.2.0
```

## 2. Commit and push

```bash
git add -A
git status                     # check that no large or private file is staged
git commit -m "mitocheck 0.2.0: plastid mode (--organelle plastid)"
git push
```

## 3. GitHub release (makes the new Zenodo version)

On GitHub: **Releases → Draft a new release** → tag `v0.2.0`, title `mitocheck 0.2.0`, paste the 0.2.0 section of
`CHANGELOG.md` as the description → **Publish release**.

The Zenodo–GitHub link archives the release as a new version of the 0.1.0 record (10.5281/zenodo.25105524). The new
version gets its own DOI on its Zenodo page; cite that one for this exact code, or the concept DOI for "latest".

## 4. After the release

- Check the Zenodo record: version 0.2.0, title and description from `.zenodo.json`.
- If a Bioconda recipe exists, bump its version and sha256 to the v0.2.0 tarball.
