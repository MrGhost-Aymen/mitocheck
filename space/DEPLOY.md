# Putting the mitocheck web app online (Hugging Face Spaces, free)

The four files in this folder are the whole web app: `README.md` (Space settings), `Dockerfile`, `app.py` and
`example_NC_001660.1.gb`. The Dockerfile installs miniprot 0.18, BLAST+ and mitocheck v0.1.0 from GitHub.

## 1. Create the Space

1. Make a free account at https://huggingface.co (or log in).
2. Click your avatar → **New Space**.
3. **Space name:** `mitocheck` · **License:** MIT · **Space SDK:** Docker → **Blank** template ·
   **Hardware:** CPU basic (free) · **Public**.
4. Click **Create Space**.

## 2. Upload the files

On the new Space page: **Files** → **Add file** → **Upload files** → drag in the four files from this folder
(`README.md` replaces the one Hugging Face created) → **Commit changes to main**.

The Space builds by itself (5–10 minutes the first time; the **Logs** tab shows progress) and then shows the app.
Click **Try the example** to check it works.

## 3. Link it from orgenomics.org

The app lives at `https://huggingface.co/spaces/HF_USER/mitocheck`, and the bare app at
`https://HF_USER-mitocheck.hf.space` (replace `HF_USER` with your Hugging Face user name, in lower case).

Add a page on orgenomics.org with this HTML (it works on InfinityFree, because the tool runs on Hugging Face):

```html
<h2>mitocheck: check your plant mitogenome</h2>
<p>Upload a GenBank or FASTA mitochondrial genome. The check runs on Hugging Face; the first run after a quiet period
takes about a minute to start.</p>
<iframe src="https://HF_USER-mitocheck.hf.space" style="width:100%;height:1400px;border:0" loading="lazy"></iframe>
<p><a href="https://github.com/MrGhost-Aymen/mitocheck">Source code</a> ·
<a href="https://doi.org/10.5281/zenodo.25105524">Cite (Zenodo DOI)</a></p>
```

## Notes

- A free Space goes to sleep after about two days without visitors and wakes on the next visit.
- To update the app to a new mitocheck release, change `@v0.1.0` in the Dockerfile and upload it again.
