"""mitocheck web app (Hugging Face Space).

Upload one or more plant mitochondrial genomes (GenBank or FASTA, one file per genome) and get the mitocheck
report: genes present but not annotated, misnamed, plastid-derived, pseudogenised or unexpectedly absent.
"""
from __future__ import annotations

import csv
import html
import io
import os
import shutil
import tempfile
import zipfile
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

import gradio as gr

import mitocheck
from mitocheck.cli import main as mitocheck_main

MAX_FILES = 10
MAX_MB = 30
THREADS = str(max(1, (os.cpu_count() or 2)))
EXAMPLE = Path(__file__).with_name("example_NC_001660.1.gb")
OK_SUFFIX = {".gb", ".gbk", ".gbff", ".genbank", ".fa", ".fasta", ".fna", ".fas", ".txt"}

INTRO = f"""
# mitocheck <span style="font-size:0.55em;color:#666">v{mitocheck.__version__}</span>

Check the **protein-coding gene content** of plant mitochondrial genomes before you submit them, or before you use public
ones. mitocheck searches the 44 mitochondrial protein genes of land plants with miniprot, rechecks disputed genes with
tblastn, and compares what it finds with your annotation and with related genomes from a verified atlas of 1,684
land-plant mitogenomes.

**Input:** one file per genome: annotated **GenBank** (a multi-chromosome genome is one multi-record file) or an
unannotated **FASTA** assembly. Up to {MAX_FILES} files of {MAX_MB} MB each. A genome takes about 15–60 s.
Uploaded files are deleted after the run.

[Source code](https://github.com/MrGhost-Aymen/mitocheck) ·
[Cite: 10.5281/zenodo.25105524](https://doi.org/10.5281/zenodo.25105524) ·
[orgenomics.org](https://orgenomics.org)
"""

GROUPS = ["(from the file)", "angiosperm", "gymnosperm", "fern_lycophyte", "bryophyte"]


def _read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run(files, organism, group, order, family, progress=gr.Progress()):
    if not files:
        raise gr.Error("Upload at least one GenBank or FASTA file, or click 'Try the example'.")
    paths = [Path(f if isinstance(f, str) else f.name) for f in files]
    if len(paths) > MAX_FILES:
        raise gr.Error(f"Please upload at most {MAX_FILES} files per run.")
    for p in paths:
        if p.stat().st_size > MAX_MB * 1024 * 1024:
            raise gr.Error(f"{p.name} is larger than {MAX_MB} MB.")
        if p.suffix.lower() not in OK_SUFFIX:
            raise gr.Error(f"{p.name}: expected a GenBank (.gb, .gbk, .gbff) or FASTA (.fa, .fasta, .fna) file.")

    work = Path(tempfile.mkdtemp(prefix="mc_web_"))
    try:
        inputs = []
        for p in paths:  # copy under a clean name: one file = one genome
            dest = work / "in" / p.name
            dest.parent.mkdir(exist_ok=True)
            shutil.copy(p, dest)
            inputs.append(str(dest))
        out = work / "out"
        args = ["run", *inputs, "-o", str(out), "-t", THREADS]
        if organism.strip():
            args += ["--organism", organism.strip()]
        if group and group != GROUPS[0]:
            args += ["--group", group]
        if order.strip():
            args += ["--order", order.strip()]
        if family.strip():
            args += ["--family", family.strip()]

        progress(0.1, desc="Searching 44 genes and checking the annotation")
        log = io.StringIO()
        try:
            with redirect_stdout(log), redirect_stderr(log):
                mitocheck_main(args)
        except SystemExit as e:
            raise gr.Error(f"mitocheck stopped: {e.code}")
        except Exception as e:  # show the message, not a stack trace
            raise gr.Error(f"mitocheck failed: {e}")
        progress(0.9, desc="Writing the report")

        report = (out / "mitocheck_report.html").read_text(encoding="utf-8")
        frame = (f'<iframe srcdoc="{html.escape(report, quote=True)}" '
                 'style="width:100%;height:900px;border:1px solid #ddd;border-radius:6px"></iframe>')
        issues = _read_tsv(out / "mitocheck_issues.tsv")
        rows = [[r["genome_id"], r["gene"], r["issue_level"], r["issue"]] for r in issues]
        summary = _read_tsv(out / "mitocheck_summary.tsv")
        n_high = sum(int(s["high_issues"]) for s in summary)
        n_check = sum(int(s["check_issues"]) for s in summary)
        headline = (f"**{len(summary)} genome(s) checked: {n_high} HIGH and {n_check} CHECK finding(s).** "
                    "Details are in the report below; all tables are in the download.")

        keep = Path(tempfile.mkdtemp(prefix="mc_zip_"))
        zpath = keep / "mitocheck_results.zip"
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
            for f in sorted(out.glob("mitocheck_*")):
                z.write(f, f.name)
        return headline, frame, rows, str(zpath)
    finally:
        shutil.rmtree(work, ignore_errors=True)


def example():
    return [str(EXAMPLE)], "", GROUPS[0], "", ""


with gr.Blocks(title="mitocheck") as demo:
    gr.Markdown(INTRO)
    with gr.Row():
        with gr.Column(scale=3):
            files = gr.File(label="Genome files (GenBank or FASTA, one file per genome)", file_count="multiple",
                            type="filepath")
        with gr.Column(scale=2):
            organism = gr.Textbox(label="Organism (needed for FASTA)", placeholder="e.g. Artemisia herba-alba")
            group = gr.Dropdown(GROUPS, value=GROUPS[0], label="Group")
            with gr.Row():
                order = gr.Textbox(label="Order", placeholder="e.g. Asterales")
                family = gr.Textbox(label="Family", placeholder="e.g. Asteraceae")
            gr.Markdown("<span style='font-size:0.85em;color:#666'>Taxonomy is read from GenBank files; give it for "
                        "FASTA input so genes can be compared with relatives.</span>")
    with gr.Row():
        go = gr.Button("Check genomes", variant="primary")
        ex = gr.Button("Try the example (Marchantia, NC_001660.1)")
    headline = gr.Markdown()
    findings = gr.Dataframe(headers=["Genome", "Gene", "Level", "Finding"], label="Findings", wrap=True,
                            interactive=False, column_widths=["17%", "8%", "8%", "67%"])
    download = gr.File(label="Download all results (HTML report, tables, GFF3)")
    report = gr.HTML()

    ex.click(example, outputs=[files, organism, group, order, family]).then(
        run, inputs=[files, organism, group, order, family], outputs=[headline, report, findings, download])
    go.click(run, inputs=[files, organism, group, order, family], outputs=[headline, report, findings, download])

if __name__ == "__main__":
    demo.queue(default_concurrency_limit=1, max_size=20).launch(server_name="0.0.0.0", server_port=7860,
                                                                theme=gr.themes.Soft())
