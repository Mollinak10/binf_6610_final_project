"""Find and summarise a run's output tables (SCRUM3-38). pandas only, no Dash."""
import fnmatch
from pathlib import Path

import pandas as pd


def find_file(root, pattern):
    """First file under root whose name matches pattern, or None."""
    root = Path(root)
    if not root.is_dir():
        return None
    hits = sorted(p for p in root.rglob("*") if p.is_file() and fnmatch.fnmatch(p.name, pattern))
    return hits[0] if hits else None


def find_files(root, patterns):
    found = []
    for pattern in patterns:
        root_path = Path(root)
        if root_path.is_dir():
            found += sorted(p for p in root_path.rglob("*")
                            if p.is_file() and fnmatch.fnmatch(p.name, pattern))
    return list(dict.fromkeys(found))


def read_table(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, na_values=[""])


def status_counts(de):
    order = ["gained", "lost", "unchanged", "no_padj"]
    counts = de["status"].value_counts()
    return pd.DataFrame({"status": order, "peaks": [int(counts.get(s, 0)) for s in order]})


def genes_near_gained(de, genes, window=50_000):
    """For each gene: gained peaks whose nearest TSS is that gene, within window bp.

    Needs the nearest-gene columns from SCRUM3-18. Returns None if they are missing.
    """
    gene_col = next((c for c in ["nearest_gene", "gene_name", "gene"] if c in de.columns), None)
    dist_col = next((c for c in ["distance_to_tss", "distance", "tss_distance"] if c in de.columns), None)
    if gene_col is None or dist_col is None:
        return None
    gained = de[(de["status"] == "gained") & (pd.to_numeric(de[dist_col], errors="coerce").abs() <= window)]
    rows = []
    for gene in genes:
        hits = gained[gained[gene_col] == gene]
        best = hits.loc[hits["log2FoldChange"].idxmax()] if len(hits) else None
        rows.append({
            "gene": gene,
            "gained_sites_within_50kb": len(hits),
            "best_peak": best["peak_id"] if best is not None else "",
            "best_log2FC": round(float(best["log2FoldChange"]), 2) if best is not None else None,
            "distance_to_tss": int(best[dist_col]) if best is not None else None,
        })
    return pd.DataFrame(rows)


def top_motifs(sea, n=10):
    """SEA's motifs ranked by log E-value (SEA prints E < 1e-300 as 0)."""
    sea = sea[~sea.iloc[:, 0].astype(str).str.startswith("#")]
    key = "LOG_EVALUE" if "LOG_EVALUE" in sea.columns else "EVALUE"
    sea = sea.assign(_k=pd.to_numeric(sea[key], errors="coerce")).sort_values("_k")
    cols = [c for c in ["ID", "ALT_ID", "CONSENSUS", "TP%", "FP%", "ENR_RATIO", "EVALUE", "LOG_EVALUE"]
            if c in sea.columns]
    return sea[cols].head(n).reset_index(drop=True)
