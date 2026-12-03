"""Pipeline registry for the web platform (SCRUM3-35, 37, 38).

Each pipeline lists the fields of its New run form and the sections of its
results page. Adding a pipeline means adding one entry here; the pages read
everything from this registry.
"""
import io
import sys
from pathlib import Path

import pandas as pd

# Reuse the column rules from the ChIP-seq samplesheet validator (SCRUM3-8).
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "bin"))
from validate_samplesheet import ASSAYS, CONDITIONS, REQUIRED_COLUMNS  # noqa: E402

GR_INDUCED_GENES = ["FKBP5", "TSC22D3", "PER1", "DUSP1", "ZBTB16",
                    "KLF9", "ERRFI1", "SGK1", "ANGPTL4"]
NEGATIVE_CONTROL_GENES = ["GAPDH"]

PIPELINES = {
    "chip-gr": {
        "label": "ChIP-seq: GR binding",
        "version": "1.0.0",
        "fields": [
            {"id": "run_name", "label": "Run name", "type": "text", "required": True},
            {"id": "dataset", "label": "Dataset", "type": "dropdown",
             "options": ["smoke", "full"], "default": "smoke"},
            {"id": "samplesheet", "label": "Samplesheet (CSV)", "type": "upload", "required": True},
            {"id": "genome_size", "label": "MACS3 genome size", "type": "text",
             "default": "1700000", "help": "Use hs for the full GRCh38 run, 1700000 for the smoke set."},
            {"id": "threads", "label": "Threads", "type": "number", "default": 2},
        ],
        "results": [
            {"title": "Read quality per sample",
             "question": "Did each sample give enough good reads?",
             "kind": "qc", "source": "SCRUM3-9", "files": ["alignment_stats.tsv"]},
            {"title": "Peaks per IP",
             "question": "Does GR bind at 0 minutes, and at 15 minutes?",
             "kind": "peaks", "source": "SCRUM3-12", "files": ["peak_counts.tsv"]},
            {"title": "Gained and lost sites",
             "question": "Which sites gain or lose GR at 15 minutes, and by how much?",
             "kind": "volcano", "source": "SCRUM3-14", "files": ["de_results_annotated.tsv|de_results.tsv"]},
            {"title": "Replicate agreement",
             "question": "Do the replicates agree?",
             "kind": "pca", "source": "SCRUM3-17", "files": ["ip_scaling_pca.tsv", "pca_variance.tsv"]},
            {"title": "Signal around gained sites",
             "question": "What does the signal look like around the gained sites, at each time?",
             "kind": "image", "source": "SCRUM3-19", "files": ["gained_profile.png"]},
            {"title": "Named genes",
             "question": "Is there a gained site within 50 kb of these genes?",
             "kind": "genes", "source": "SCRUM3-18", "files": ["de_results_annotated.tsv"]},
            {"title": "Motifs at the strongest sites",
             "question": "Which motif marks the strongest sites?",
             "kind": "motifs", "source": "SCRUM3-22", "files": ["sea.tsv"]},
            {"title": "Downloads", "question": "The tables behind this page.",
             "kind": "files",
             "files": ["alignment_stats.tsv", "peak_counts.tsv", "consensus_peaks.bed",
                       "counts.tsv", "de_results_annotated.tsv", "nearest_genes.tsv",
                       "gained_peaks.bed", "library_sizes.tsv", "size_factors.tsv",
                       "ip_scaling_pca.tsv", "sea.tsv", "multiqc_report.html"]},
        ],
    },
    "variant-calling": {
        "label": "Variant calling",
        "version": "1.0.0",
        "fields": [
            {"id": "run_name", "label": "Run name", "type": "text", "required": True},
            {"id": "samplesheet", "label": "Samplesheet (CSV)", "type": "upload", "required": True},
            {"id": "threads", "label": "Threads", "type": "number", "default": 2},
        ],
        # Fill in once the variant-calling outputs are fixed.
        "results": [
            {"title": "Downloads", "question": "Output files of this run.",
             "kind": "files", "files": ["*.vcf.gz", "*.tsv", "multiqc_report.html"]},
        ],
    },
}


def pipeline_options():
    return [{"label": p["label"], "value": key} for key, p in PIPELINES.items()]


def check_samplesheet(pipeline, csv_bytes):
    """Check an uploaded samplesheet's structure. Returns a list of problems.

    FASTQ paths are not checked here: the files live on Explorer or S3, not on
    the web server. The pipeline's own validator checks them when the run starts.
    """
    try:
        sheet = pd.read_csv(io.BytesIO(csv_bytes), dtype=str, keep_default_na=False,
                            encoding="utf-8-sig")
    except Exception as exc:  # pandas raises several error types
        return [f"Could not read the CSV: {exc}"]

    if pipeline != "chip-gr":
        return [] if len(sheet) else ["The samplesheet has no rows."]

    missing = REQUIRED_COLUMNS - set(sheet.columns)
    if missing:
        return [f"Missing columns: {', '.join(sorted(missing))}"]

    sheet = sheet.apply(lambda col: col.str.strip())
    problems = []
    dup = sheet["sample_id"][sheet["sample_id"].duplicated()]
    problems += [f"Duplicate sample_id: {s}" for s in dup]
    rows = sheet.drop_duplicates("sample_id").set_index("sample_id")

    for sid, row in rows.iterrows():
        if row["condition"] not in CONDITIONS:
            problems.append(f"{sid}: condition must be one of {', '.join(sorted(CONDITIONS))}")
        if row["assay"] not in ASSAYS:
            problems.append(f"{sid}: assay must be ip or input")
        if not row["replicate"].isdigit() or int(row["replicate"]) < 1:
            problems.append(f"{sid}: replicate must be a whole number from 1")
        if row["assay"] == "ip":
            ctl = row["control_id"]
            if ctl not in rows.index:
                problems.append(f"{sid}: control_id {ctl or '(empty)'} is not a sample")
            elif rows.loc[ctl, "assay"] != "input":
                problems.append(f"{sid}: control {ctl} is not an input")
            elif (rows.loc[ctl, "condition"], rows.loc[ctl, "replicate"]) != (row["condition"], row["replicate"]):
                problems.append(f"{sid}: control {ctl} has a different condition or replicate")

    ip_conditions = set(rows.loc[rows["assay"] == "ip", "condition"])
    problems += [f"No IP samples for {c}" for c in sorted(CONDITIONS - ip_conditions)]
    return problems
