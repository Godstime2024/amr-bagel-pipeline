#!/usr/bin/env python3
"""
AMR-BAGEL Pipeline (Rumen Metagenomics Edition)
================================================
Antimicrobial Resistance + Bacteriocin detection for 13 rumen samples.
Uses ABRicate, AMRFinderPlus (proper BLAST/HMM tools) and BAGEL4 for
bacteriocin mining.  Generates CON vs SCFP comparative figures.

Requirements:
    conda install -c bioconda abricate ncbi-amrfinderplus
    pip install biopython requests pandas matplotlib seaborn

Usage:
    # Full run on HPC (ABRicate + AMRFinderPlus + BAGEL4 web)
    python amr_bagel_pipeline.py \\
        --assembly-dir  functional_results/assemblies \\
        --protein-dir   functional_results/predicted_genes \\
        --metadata      metadata_13.csv \\
        --output        amr_bagel_results

    # Single sample
    python amr_bagel_pipeline.py \\
        --assembly-dir  functional_results/assemblies \\
        --protein-dir   functional_results/predicted_genes \\
        --metadata      metadata_13.csv \\
        --sample        RUM_KSU_17 \\
        --output        amr_bagel_results

    # Offline (skip BAGEL4 web, local bacteriocin screen only)
    python amr_bagel_pipeline.py ... --offline

    # Skip AMR tools if already run (visualize/merge only)
    python amr_bagel_pipeline.py ... --merge-only
"""

import os
import sys
import csv
import time
import json
import glob
import shutil
import argparse
import subprocess
import requests
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord


# ──────────────────────────────────────────────
# CONFIGURATION
# ──────────────────────────────────────────────

BAGEL4_BASE_URL = "http://bagel4.molgenrug.nl"
BAGEL4_SUBMIT   = f"{BAGEL4_BASE_URL}/bagel4/run_bagel4.php"
BAGEL4_STATUS   = f"{BAGEL4_BASE_URL}/bagel4/check_status.php"
BAGEL4_RESULT   = f"{BAGEL4_BASE_URL}/bagel4/get_results.php"

ABRICATE_DBS = ["card", "resfinder", "ncbi", "argannot"]

# Bacteriocin HMM-profile keywords for local protein screening
# These are searched against Prodigal protein HEADERS + sequences
BACTERIOCIN_KEYWORDS = {
    "Lantibiotics (Class I)":   ["lanA", "lanB", "lanC", "lanM", "lanT", "lanP",
                                  "nisA", "nisB", "nisC", "nisin", "mersacidin",
                                  "lacticin", "mutacin", "gallidermin"],
    "Pediocin-like (Class II)": ["pedA", "pedB", "sakA", "sakB",
                                  "leucocin", "pediocin", "enterocin",
                                  "plantaricin", "divercin", "carnobacteriocin"],
    "Circular (Class III)":     ["garvicin", "acidocin", "carnocyclin",
                                  "enterocin_AS-48", "circularin"],
    "Microcins":                ["mcmA", "mccA", "mccB", "microcin", "colicin"],
    "Bacteriolysins":           ["lysozyme", "helveticin", "enterolysin",
                                  "zoocin", "millericin"],
    "Sactipeptides":            ["subtilosin", "ruminococcin", "thuricin",
                                  "sporulation_killing"],
    "Lasso peptides":           ["lasso", "microcin_J25", "capistruin"],
    "RiPP / Other":             ["bottromycin", "thiopeptide", "cyanobactin",
                                  "lanthipeptide", "sactipeptide"],
}

PALETTE = ["#2E86AB", "#A23B72", "#F18F01", "#C73E1D",
           "#3B1F2B", "#44BBA4", "#E94F37", "#393E41",
           "#5B8C5A", "#8B5CF6", "#D97706", "#059669"]


# ──────────────────────────────────────────────
# UTILITIES
# ──────────────────────────────────────────────

def load_metadata(metadata_path):
    """Load metadata CSV → dict {sample_id: treatment_group}."""
    meta = {}
    with open(metadata_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(",")
            if len(parts) >= 2:
                meta[parts[0].strip()] = parts[1].strip()
    print(f"  Loaded metadata: {len(meta)} samples "
          f"({sum(1 for v in meta.values() if v == 'CON')} CON, "
          f"{sum(1 for v in meta.values() if v == 'SCFP')} SCFP)")
    return meta


def find_assembly(assembly_dir, sample):
    """Locate assembly.fasta for a sample."""
    path = os.path.join(assembly_dir, sample, "assembly.fasta")
    if os.path.isfile(path):
        return path
    return None


def find_proteins(protein_dir, sample):
    """Locate Prodigal protein .faa for a sample."""
    path = os.path.join(protein_dir, f"{sample}_proteins.faa")
    if os.path.isfile(path):
        return path
    return None


def run_cmd(cmd, desc=""):
    """Run a shell command, return (returncode, stdout, stderr)."""
    if desc:
        print(f"    {desc}")
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.returncode != 0 and result.stderr:
        print(f"    [WARN] {result.stderr.strip()[:200]}")
    return result.returncode, result.stdout, result.stderr


def tool_available(name):
    """Check if a command-line tool is on PATH."""
    return shutil.which(name) is not None


# ──────────────────────────────────────────────
# STEP 1 — ABRicate SCREENING
# ──────────────────────────────────────────────

def run_abricate(assembly_path, sample, out_dir, threads=8):
    """Run ABRicate against multiple databases for one sample."""
    results = {}
    for db in ABRICATE_DBS:
        db_dir = os.path.join(out_dir, "abricate", db)
        os.makedirs(db_dir, exist_ok=True)
        outfile = os.path.join(db_dir, f"{sample}.tsv")

        if os.path.isfile(outfile) and os.path.getsize(outfile) > 0:
            print(f"    [SKIP] ABRicate {db} — already exists")
            results[db] = outfile
            continue

        cmd = (f"abricate --db {db} --minid 80 --mincov 60 "
               f"--threads {threads} {assembly_path} > {outfile}")
        rc, _, _ = run_cmd(cmd, desc=f"ABRicate ({db}) ...")
        if rc == 0 and os.path.isfile(outfile):
            results[db] = outfile
        else:
            print(f"    [ERROR] ABRicate {db} failed for {sample}")
    return results


# ──────────────────────────────────────────────
# STEP 2 — AMRFinderPlus
# ──────────────────────────────────────────────

def run_amrfinder(assembly_path, protein_path, sample, out_dir, threads=8):
    """Run AMRFinderPlus on assembly nucleotide + protein predictions."""
    amrf_dir = os.path.join(out_dir, "amrfinder")
    os.makedirs(amrf_dir, exist_ok=True)
    outfile = os.path.join(amrf_dir, f"{sample}.tsv")

    if os.path.isfile(outfile) and os.path.getsize(outfile) > 0:
        print(f"    [SKIP] AMRFinderPlus — already exists")
        return outfile

    # AMRFinderPlus requires --gff when both --nucleotide and --protein are used.
    # Run nucleotide-only mode since we don't have GFF annotations.
    cmd = f"amrfinder --threads {threads} --plus"
    if assembly_path:
        cmd += f" --nucleotide {assembly_path}"
    cmd += f" --output {outfile}"

    rc, _, _ = run_cmd(cmd, desc="AMRFinderPlus ...")
    if rc == 0 and os.path.isfile(outfile):
        return outfile
    print(f"    [ERROR] AMRFinderPlus failed for {sample}")
    return None


# ──────────────────────────────────────────────
# STEP 3 — BAGEL4 BACTERIOCIN DETECTION
# ──────────────────────────────────────────────

def submit_to_bagel4(fasta_path, email="gtaiwo@nmsu.edu"):
    """Submit nucleotide FASTA to BAGEL4 web server. Returns job ID or None."""
    print(f"    Submitting to BAGEL4 web server ...")
    with open(fasta_path, "rb") as fh:
        files   = {"file": (os.path.basename(fasta_path), fh, "text/plain")}
        payload = {"email": email, "type": "nucleotide"}
        try:
            resp = requests.post(BAGEL4_SUBMIT, files=files, data=payload, timeout=120)
            resp.raise_for_status()
        except requests.RequestException as e:
            print(f"    [WARN] BAGEL4 submission error: {e}")
            return None
    job_id = resp.text.strip()
    if job_id:
        print(f"    Job submitted — ID: {job_id}")
        return job_id
    print(f"    [WARN] No job ID returned")
    return None


def poll_bagel4(job_id, interval=30, max_wait=1800):
    """Poll BAGEL4 until done or timeout."""
    elapsed = 0
    while elapsed < max_wait:
        try:
            resp = requests.get(BAGEL4_STATUS, params={"id": job_id}, timeout=30)
            status = resp.text.strip().lower()
        except requests.RequestException:
            status = "error"
        if status == "done":
            print(f"    BAGEL4 job complete ({elapsed}s)")
            return True
        if status in ("error", "failed"):
            print(f"    BAGEL4 job failed ({status})")
            return False
        time.sleep(interval)
        elapsed += interval
    print(f"    BAGEL4 timed out ({max_wait}s)")
    return False


def fetch_bagel4_results(job_id):
    """Fetch BAGEL4 JSON results."""
    try:
        resp = requests.get(BAGEL4_RESULT, params={"id": job_id}, timeout=60)
        resp.raise_for_status()
        return resp.json()
    except Exception as e:
        print(f"    [WARN] Could not fetch BAGEL4 results: {e}")
        return {}


def run_bagel4_web(assembly_path, sample, out_dir, email="gtaiwo@nmsu.edu"):
    """Submit one sample to BAGEL4 web and save results."""
    bagel_dir = os.path.join(out_dir, "bagel4")
    os.makedirs(bagel_dir, exist_ok=True)
    json_path = os.path.join(bagel_dir, f"{sample}_bagel4.json")

    if os.path.isfile(json_path) and os.path.getsize(json_path) > 0:
        print(f"    [SKIP] BAGEL4 web — already exists")
        with open(json_path) as f:
            return json.load(f)

    job_id = submit_to_bagel4(assembly_path, email=email)
    if not job_id:
        return {}
    if not poll_bagel4(job_id):
        return {}
    data = fetch_bagel4_results(job_id)
    if data:
        with open(json_path, "w") as f:
            json.dump(data, f, indent=2)
    return data


def local_bacteriocin_screen(protein_path, sample):
    """
    Keyword scan on Prodigal PROTEIN sequences and headers.
    More meaningful than scanning raw nucleotide — gene names appear
    in Prodigal headers and protein motifs are actual functional signatures.
    """
    rows = []
    records = list(SeqIO.parse(protein_path, "fasta"))
    for rec in records:
        # Search both the header description and the sequence
        searchable = (rec.description + " " + str(rec.seq)).lower()
        for family, keywords in BACTERIOCIN_KEYWORDS.items():
            hits = [kw for kw in keywords if kw.lower() in searchable]
            if hits:
                rows.append({
                    "Sample":             sample,
                    "Protein_ID":         rec.id,
                    "Bacteriocin_Family": family,
                    "Keywords_Hit":       ", ".join(hits),
                    "Count":              len(hits),
                })
    return rows


# ──────────────────────────────────────────────
# STEP 4 — MERGE RESULTS
# ──────────────────────────────────────────────

def merge_abricate(out_dir, samples):
    """Merge ABRicate results across samples into per-database summaries."""
    merged_dir = os.path.join(out_dir, "merged")
    os.makedirs(merged_dir, exist_ok=True)

    all_hits = []
    for db in ABRICATE_DBS:
        db_dir = os.path.join(out_dir, "abricate", db)
        if not os.path.isdir(db_dir):
            continue

        # ABRicate summary
        tsv_files = glob.glob(os.path.join(db_dir, "*.tsv"))
        if tsv_files:
            summary_cmd = f"abricate --summary {' '.join(tsv_files)}"
            rc, stdout, _ = run_cmd(summary_cmd, desc=f"ABRicate summary ({db})")
            if rc == 0 and stdout:
                summary_path = os.path.join(merged_dir, f"abricate_{db}_summary.tsv")
                with open(summary_path, "w") as f:
                    f.write(stdout)

        # Collect individual hits with sample column
        for tsv in tsv_files:
            sample = os.path.basename(tsv).replace(".tsv", "")
            try:
                df = pd.read_csv(tsv, sep="\t")
                if not df.empty:
                    df.insert(0, "Sample", sample)
                    df["Database"] = db
                    all_hits.append(df)
            except Exception:
                continue

    if all_hits:
        combined = pd.concat(all_hits, ignore_index=True)
        combined.to_csv(os.path.join(merged_dir, "all_abricate_hits.tsv"),
                        sep="\t", index=False)
        print(f"  Merged ABRicate: {len(combined)} total hits across {len(all_hits)} files")
        return combined
    return pd.DataFrame()


def merge_amrfinder(out_dir, samples):
    """Merge AMRFinderPlus results across samples."""
    merged_dir = os.path.join(out_dir, "merged")
    os.makedirs(merged_dir, exist_ok=True)

    all_hits = []
    amrf_dir = os.path.join(out_dir, "amrfinder")
    if not os.path.isdir(amrf_dir):
        return pd.DataFrame()

    for tsv in sorted(glob.glob(os.path.join(amrf_dir, "*.tsv"))):
        sample = os.path.basename(tsv).replace(".tsv", "")
        try:
            df = pd.read_csv(tsv, sep="\t")
            if not df.empty:
                df.insert(0, "Sample", sample)
                all_hits.append(df)
        except Exception:
            continue

    if all_hits:
        combined = pd.concat(all_hits, ignore_index=True)
        combined.to_csv(os.path.join(merged_dir, "all_amrfinder_hits.tsv"),
                        sep="\t", index=False)

        # Gene count matrix
        gene_col = "Gene symbol" if "Gene symbol" in combined.columns else "gene_symbol"
        if gene_col in combined.columns:
            matrix = combined.groupby(["Sample", gene_col]).size().unstack(fill_value=0)
            matrix.to_csv(os.path.join(merged_dir, "amr_gene_matrix.tsv"), sep="\t")

        # Drug class matrix
        class_col = "Subclass" if "Subclass" in combined.columns else "subclass"
        if class_col in combined.columns:
            class_matrix = combined.groupby(["Sample", class_col]).size().unstack(fill_value=0)
            class_matrix.to_csv(os.path.join(merged_dir, "amr_drugclass_matrix.tsv"), sep="\t")

        print(f"  Merged AMRFinderPlus: {len(combined)} total hits")
        return combined
    return pd.DataFrame()


def merge_bacteriocin(all_bact_rows, out_dir):
    """Merge bacteriocin screening results."""
    merged_dir = os.path.join(out_dir, "merged")
    os.makedirs(merged_dir, exist_ok=True)

    if all_bact_rows:
        df = pd.DataFrame(all_bact_rows)
        df.to_csv(os.path.join(merged_dir, "bacteriocin_screen.tsv"),
                  sep="\t", index=False)
        print(f"  Merged bacteriocin screen: {len(df)} hits")
        return df
    return pd.DataFrame()


# ──────────────────────────────────────────────
# STEP 5 — VISUALIZATION (CON vs SCFP)
# ──────────────────────────────────────────────

def plot_amr_by_treatment(amrfinder_df, metadata, out_dir):
    """Grouped bar chart: AMR drug classes by treatment (CON vs SCFP)."""
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    if amrfinder_df.empty:
        print("  [SKIP] No AMRFinderPlus data for treatment plot")
        return

    class_col = "Subclass" if "Subclass" in amrfinder_df.columns else "subclass"
    if class_col not in amrfinder_df.columns:
        return

    df = amrfinder_df.copy()
    df["Treatment"] = df["Sample"].map(metadata).fillna("Unknown")
    df = df[df["Treatment"].isin(["CON", "SCFP"])]

    if df.empty:
        return

    # Count hits per treatment per drug class
    counts = df.groupby(["Treatment", class_col]).size().reset_index(name="Hits")

    # Normalize by number of samples per group
    n_con  = sum(1 for v in metadata.values() if v == "CON")
    n_scfp = sum(1 for v in metadata.values() if v == "SCFP")
    counts["Mean_Hits"] = counts.apply(
        lambda r: r["Hits"] / n_con if r["Treatment"] == "CON" else r["Hits"] / n_scfp,
        axis=1)

    pivot = counts.pivot(index=class_col, columns="Treatment", values="Mean_Hits").fillna(0)
    pivot = pivot.sort_values(by=pivot.columns.tolist(), ascending=False)

    # Keep top 20 classes for readability
    if len(pivot) > 20:
        pivot = pivot.head(20)

    fig, ax = plt.subplots(figsize=(10, max(5, len(pivot) * 0.4)))
    pivot.plot.barh(ax=ax, color=["#2E86AB", "#F18F01"], edgecolor="white", width=0.7)
    ax.set_xlabel("Mean AMR Hits per Sample", fontsize=11)
    ax.set_title("AMR Drug Classes: CON vs SCFP", fontsize=13, fontweight="bold")
    ax.legend(title="Treatment", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    path = os.path.join(fig_dir, "amr_drugclass_CON_vs_SCFP.png")
    plt.savefig(path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  Saved {path}")


def plot_amr_heatmap(amrfinder_df, metadata, out_dir):
    """Heatmap of AMR gene counts per sample, annotated by treatment."""
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    if amrfinder_df.empty:
        return

    class_col = "Subclass" if "Subclass" in amrfinder_df.columns else "subclass"
    if class_col not in amrfinder_df.columns:
        return

    pivot = amrfinder_df.pivot_table(
        index="Sample", columns=class_col,
        aggfunc="size", fill_value=0)

    if pivot.empty:
        return

    # Sort samples by treatment group
    pivot["_trt"] = pivot.index.map(metadata).fillna("Unknown")
    pivot = pivot.sort_values("_trt")
    trt_labels = pivot["_trt"].values
    pivot = pivot.drop(columns=["_trt"])

    # Row colors for treatment
    row_colors = ["#2E86AB" if t == "CON" else "#F18F01" for t in trt_labels]

    fig, ax = plt.subplots(figsize=(max(10, len(pivot.columns) * 0.6),
                                     max(5, len(pivot) * 0.5)))
    sns.heatmap(pivot, annot=True, fmt="d", cmap="YlOrRd",
                linewidths=0.5, linecolor="white",
                cbar_kws={"label": "Hit Count"}, ax=ax)

    # Add treatment color bar on the left
    for i, color in enumerate(row_colors):
        ax.add_patch(plt.Rectangle((-0.8, i), 0.6, 1,
                     fill=True, color=color, transform=ax.get_yaxis_transform(),
                     clip_on=False))

    ax.set_title("AMR Drug Classes x Samples (Blue=CON, Orange=SCFP)",
                 fontsize=12, fontweight="bold")
    plt.xticks(rotation=35, ha="right", fontsize=8)
    plt.yticks(fontsize=9)
    plt.tight_layout()
    path = os.path.join(fig_dir, "amr_heatmap_by_sample.png")
    plt.savefig(path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  Saved {path}")


def plot_amr_richness(amrfinder_df, metadata, out_dir):
    """Box plot: AMR gene richness (unique genes) per treatment group."""
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    if amrfinder_df.empty:
        return

    gene_col = "Gene symbol" if "Gene symbol" in amrfinder_df.columns else "gene_symbol"
    if gene_col not in amrfinder_df.columns:
        return

    richness = amrfinder_df.groupby("Sample")[gene_col].nunique().reset_index()
    richness.columns = ["Sample", "AMR_Richness"]
    richness["Treatment"] = richness["Sample"].map(metadata).fillna("Unknown")

    fig, ax = plt.subplots(figsize=(6, 5))
    sns.boxplot(data=richness, x="Treatment", y="AMR_Richness",
                palette={"CON": "#2E86AB", "SCFP": "#F18F01"},
                width=0.5, ax=ax)
    sns.stripplot(data=richness, x="Treatment", y="AMR_Richness",
                  color="black", size=6, alpha=0.7, ax=ax)
    ax.set_ylabel("Unique AMR Genes", fontsize=11)
    ax.set_title("AMR Gene Richness: CON vs SCFP", fontsize=13, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    path = os.path.join(fig_dir, "amr_richness_boxplot.png")
    plt.savefig(path, dpi=200)
    plt.close()
    print(f"  Saved {path}")


def plot_amr_total_load(amrfinder_df, metadata, out_dir):
    """Bar chart: total AMR hits per sample, colored by treatment."""
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    if amrfinder_df.empty:
        return

    counts = amrfinder_df.groupby("Sample").size().reset_index(name="Total_Hits")
    counts["Treatment"] = counts["Sample"].map(metadata).fillna("Unknown")
    counts = counts.sort_values(["Treatment", "Sample"])

    colors = ["#2E86AB" if t == "CON" else "#F18F01" for t in counts["Treatment"]]

    fig, ax = plt.subplots(figsize=(10, 5))
    bars = ax.bar(range(len(counts)), counts["Total_Hits"], color=colors, edgecolor="white")
    ax.set_xticks(range(len(counts)))
    ax.set_xticklabels(counts["Sample"], rotation=45, ha="right", fontsize=9)
    ax.set_ylabel("Total AMR Hits", fontsize=11)
    ax.set_title("Total AMR Load per Sample", fontsize=13, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)

    # Legend
    con_patch  = mpatches.Patch(color="#2E86AB", label="CON")
    scfp_patch = mpatches.Patch(color="#F18F01", label="SCFP")
    ax.legend(handles=[con_patch, scfp_patch], fontsize=9)

    plt.tight_layout()
    path = os.path.join(fig_dir, "amr_total_load_barplot.png")
    plt.savefig(path, dpi=200)
    plt.close()
    print(f"  Saved {path}")


def plot_bacteriocin_summary(bact_df, metadata, out_dir):
    """Stacked bar chart of bacteriocin families by treatment."""
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    if bact_df.empty:
        print("  [SKIP] No bacteriocin hits to plot")
        return

    df = bact_df.copy()
    df["Treatment"] = df["Sample"].map(metadata).fillna("Unknown")

    counts = df.groupby(["Treatment", "Bacteriocin_Family"])["Count"].sum().reset_index()
    pivot = counts.pivot(index="Treatment", columns="Bacteriocin_Family",
                         values="Count").fillna(0)

    fig, ax = plt.subplots(figsize=(10, 5))
    pivot.plot.bar(stacked=True, ax=ax, color=PALETTE[:len(pivot.columns)],
                   edgecolor="white")
    ax.set_ylabel("Total Keyword Hits", fontsize=11)
    ax.set_title("Bacteriocin Families: CON vs SCFP", fontsize=13, fontweight="bold")
    ax.legend(title="Family", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    plt.xticks(rotation=0)
    plt.tight_layout()
    path = os.path.join(fig_dir, "bacteriocin_by_treatment.png")
    plt.savefig(path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  Saved {path}")


def plot_abricate_db_comparison(abricate_df, out_dir):
    """Compare hits across ABRicate databases."""
    fig_dir = os.path.join(out_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    if abricate_df.empty:
        return

    if "Database" not in abricate_df.columns:
        return

    counts = abricate_df.groupby(["Sample", "Database"]).size().reset_index(name="Hits")
    pivot = counts.pivot(index="Sample", columns="Database", values="Hits").fillna(0)

    fig, ax = plt.subplots(figsize=(10, max(5, len(pivot) * 0.4)))
    pivot.plot.barh(ax=ax, color=PALETTE[:len(pivot.columns)], edgecolor="white")
    ax.set_xlabel("AMR Gene Hits", fontsize=11)
    ax.set_title("ABRicate Hits by Database", fontsize=13, fontweight="bold")
    ax.legend(title="Database", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    plt.tight_layout()
    path = os.path.join(fig_dir, "abricate_db_comparison.png")
    plt.savefig(path, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"  Saved {path}")


# ──────────────────────────────────────────────
# STEP 6 — SUMMARY REPORT
# ──────────────────────────────────────────────

def write_summary_report(amrfinder_df, abricate_df, bact_df, metadata, out_dir):
    """Write a plain-text summary report."""
    path = os.path.join(out_dir, "summary_report.txt")
    with open(path, "w") as f:
        f.write("=" * 65 + "\n")
        f.write("  AMR-BAGEL Pipeline — Summary Report (Rumen Metagenomics)\n")
        f.write("=" * 65 + "\n\n")

        n_con  = sum(1 for v in metadata.values() if v == "CON")
        n_scfp = sum(1 for v in metadata.values() if v == "SCFP")
        f.write(f"  Samples: {len(metadata)} ({n_con} CON, {n_scfp} SCFP)\n\n")

        f.write("-- AMRFinderPlus Results " + "-" * 40 + "\n")
        if amrfinder_df.empty:
            f.write("  No AMRFinderPlus results.\n\n")
        else:
            f.write(f"  Total hits: {len(amrfinder_df)}\n")
            gene_col = "Gene symbol" if "Gene symbol" in amrfinder_df.columns else "gene_symbol"
            if gene_col in amrfinder_df.columns:
                f.write(f"  Unique genes: {amrfinder_df[gene_col].nunique()}\n")
            class_col = "Subclass" if "Subclass" in amrfinder_df.columns else "subclass"
            if class_col in amrfinder_df.columns:
                f.write(f"  Drug classes: {amrfinder_df[class_col].nunique()}\n")
                f.write("\n  Hits by drug class:\n")
                for cls, cnt in amrfinder_df[class_col].value_counts().items():
                    f.write(f"    {cls:<35} {cnt:>4}\n")
            # Per treatment
            df_t = amrfinder_df.copy()
            df_t["Treatment"] = df_t["Sample"].map(metadata)
            for trt in ["CON", "SCFP"]:
                sub = df_t[df_t["Treatment"] == trt]
                f.write(f"\n  {trt}: {len(sub)} hits across "
                        f"{sub['Sample'].nunique()} samples\n")
            f.write("\n")

        f.write("-- ABRicate Results " + "-" * 44 + "\n")
        if abricate_df.empty:
            f.write("  No ABRicate results.\n\n")
        else:
            for db in ABRICATE_DBS:
                sub = abricate_df[abricate_df["Database"] == db] if "Database" in abricate_df.columns else pd.DataFrame()
                f.write(f"  {db.upper():<15} {len(sub):>4} hits\n")
            f.write("\n")

        f.write("-- Bacteriocin Screen " + "-" * 42 + "\n")
        if bact_df.empty:
            f.write("  No bacteriocin hits detected.\n\n")
        else:
            counts = bact_df.groupby("Bacteriocin_Family")["Count"].sum()
            for fam, cnt in counts.items():
                f.write(f"  {fam:<35} {cnt:>4} hit(s)\n")
            f.write("\n")

        f.write("=" * 65 + "\n")
        f.write(f"  Output directory: {out_dir}\n")
        f.write("=" * 65 + "\n")

    print(f"  Report saved: {path}")


# ──────────────────────────────────────────────
# MAIN PIPELINE
# ──────────────────────────────────────────────

def run_pipeline(args):
    out_dir = args.output
    os.makedirs(out_dir, exist_ok=True)

    print("\n" + "=" * 65)
    print("  AMR-BAGEL Pipeline (Rumen Metagenomics)")
    print("=" * 65)

    # Load metadata
    print(f"\n[Metadata] Loading {args.metadata}")
    metadata = load_metadata(args.metadata)

    # Determine which samples to process
    if args.sample:
        samples = [args.sample]
    else:
        samples = list(metadata.keys())
    print(f"  Processing {len(samples)} sample(s): {', '.join(samples)}")

    # Check tool availability
    has_abricate  = tool_available("abricate")
    has_amrfinder = tool_available("amrfinder")
    print(f"\n[Tools] ABRicate: {'YES' if has_abricate else 'NO (skip)'} | "
          f"AMRFinderPlus: {'YES' if has_amrfinder else 'NO (skip)'}")

    if not has_abricate and not has_amrfinder:
        print("  WARNING: No AMR detection tools found on PATH.")
        print("  Install with: conda install -c bioconda abricate ncbi-amrfinderplus")
        print("  Proceeding with bacteriocin screen only.\n")

    all_bact_rows = []

    # ── Per-sample processing ──
    if not args.merge_only:
        for i, sample in enumerate(samples, 1):
            print(f"\n{'─' * 50}")
            print(f"  [{i}/{len(samples)}] {sample}  "
                  f"({metadata.get(sample, '?')})")
            print(f"{'─' * 50}")

            assembly = find_assembly(args.assembly_dir, sample)
            proteins = find_proteins(args.protein_dir, sample)

            if not assembly:
                print(f"  [WARN] No assembly found for {sample} — skipping AMR tools")
            else:
                print(f"  Assembly: {assembly}")
            if proteins:
                print(f"  Proteins: {proteins}")

            # ABRicate
            if has_abricate and assembly:
                print(f"\n  [ABRicate]")
                run_abricate(assembly, sample, out_dir, threads=args.threads)

            # AMRFinderPlus
            if has_amrfinder and assembly:
                print(f"\n  [AMRFinderPlus]")
                run_amrfinder(assembly, proteins, sample, out_dir,
                              threads=args.threads)

            # BAGEL4 web
            if not args.offline and assembly:
                print(f"\n  [BAGEL4 Web]")
                run_bagel4_web(assembly, sample, out_dir, email=args.email)

            # Local bacteriocin screen on proteins
            if proteins:
                print(f"\n  [Bacteriocin Local Screen]")
                rows = local_bacteriocin_screen(proteins, sample)
                all_bact_rows.extend(rows)
                print(f"    {len(rows)} hit(s)")

    # ── Merge ──
    print(f"\n{'=' * 50}")
    print(f"  Merging results across {len(samples)} samples")
    print(f"{'=' * 50}\n")

    abricate_df  = merge_abricate(out_dir, samples)
    amrfinder_df = merge_amrfinder(out_dir, samples)
    bact_df      = merge_bacteriocin(all_bact_rows, out_dir)

    # ── Visualize ──
    print(f"\n[Figures]")
    plot_amr_by_treatment(amrfinder_df, metadata, out_dir)
    plot_amr_heatmap(amrfinder_df, metadata, out_dir)
    plot_amr_richness(amrfinder_df, metadata, out_dir)
    plot_amr_total_load(amrfinder_df, metadata, out_dir)
    plot_bacteriocin_summary(bact_df, metadata, out_dir)
    plot_abricate_db_comparison(abricate_df, out_dir)

    # ── Report ──
    print(f"\n[Report]")
    write_summary_report(amrfinder_df, abricate_df, bact_df, metadata, out_dir)

    print(f"\n{'=' * 65}")
    print(f"  Pipeline complete!  Results: {out_dir}/")
    print(f"{'=' * 65}\n")


# ──────────────────────────────────────────────
# CLI
# ──────────────────────────────────────────────

def build_parser():
    p = argparse.ArgumentParser(
        description="AMR-BAGEL: AMR + Bacteriocin Detection for Rumen Metagenomics",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # All 13 samples on HPC
  python amr_bagel_pipeline.py \\
      --assembly-dir functional_results/assemblies \\
      --protein-dir  functional_results/predicted_genes \\
      --metadata     metadata_13.csv \\
      --output       amr_bagel_results --offline

  # Single sample
  python amr_bagel_pipeline.py \\
      --assembly-dir functional_results/assemblies \\
      --protein-dir  functional_results/predicted_genes \\
      --metadata     metadata_13.csv \\
      --sample       RUM_KSU_17

  # Merge-only mode (re-run visualization after all samples processed)
  python amr_bagel_pipeline.py \\
      --assembly-dir functional_results/assemblies \\
      --protein-dir  functional_results/predicted_genes \\
      --metadata     metadata_13.csv \\
      --merge-only --output amr_bagel_results
        """)

    p.add_argument("--assembly-dir", required=True,
                   help="Directory with Flye assemblies (sample_name/assembly.fasta)")
    p.add_argument("--protein-dir", required=True,
                   help="Directory with Prodigal proteins (sample_name_proteins.faa)")
    p.add_argument("--metadata", required=True,
                   help="CSV file with columns: sample_name,treatment (e.g. metadata_13.csv)")
    p.add_argument("--output", default="amr_bagel_results",
                   help="Output directory (default: amr_bagel_results/)")
    p.add_argument("--sample", default=None,
                   help="Process a single sample ID (default: all samples in metadata)")
    p.add_argument("--email", default="godstimetaiwo@gmail.com",
                   help="Email for BAGEL4 web submission")
    p.add_argument("--threads", type=int, default=8,
                   help="Threads for ABRicate/AMRFinderPlus (default: 8)")
    p.add_argument("--offline", action="store_true",
                   help="Skip BAGEL4 web submission (local protein screen only)")
    p.add_argument("--merge-only", action="store_true",
                   help="Skip per-sample analysis, just merge existing results + plot")
    return p


if __name__ == "__main__":
    parser = build_parser()
    args   = parser.parse_args()
    run_pipeline(args)
