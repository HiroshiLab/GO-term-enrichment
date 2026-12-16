#!/usr/bin/env python
"""
Assess how co-expression modules containing genes of interest overlap across
ClusterONE runs with different decay factors, for one species at a time.

Input files: ClusterONE CSV output (<dir>/*<species>*.modules.csv) with columns
    Cluster,Size,Density,Internal weight,External weight,Quality,P-value,Members
where Members is a space-separated list of gene IDs.

Note: ClusterONE modules OVERLAP -- one gene can sit in several modules within
the same run (up to ~30 in some of these files). So "the module containing
gene X" is often a set of modules. This script reports overlap two ways:

  1. module-level   : every module containing X in run A is matched to its
                      best-overlapping module (max Jaccard) among the modules
                      containing X in run B.
  2. neighborhood   : the union of all modules containing X in each run
                      (X's co-expression "neighborhood") is compared across runs.

Outputs (written to --outdir, prefixed with the species name):
  <sp>_allmodule_percentiles.tsv  background per run / decay factor: overlap between EVERY pair
                                of modules in that ClusterONE file (as in
                                GO-term-enrichment/calc_percent_cluster_overlap.py); mean and
                                --quantiles (default 0.95, 0.99, 0.995) of jaccard,
                                frac_of_module (|A&B|/|A|, both orders) and overlap_coef
  <sp>_interest_module_overlap.tsv  per run / decay factor: every pair of modules containing a
                                query gene, their overlap, and the highest background quantile
                                each metric exceeds (exceeds_* columns); enzyme names (2nd column
                                of --genes / --targets) for the query genes and the genes in the
                                intersection; and that run's background quantiles (bg_* columns).
                                Cytoscape neighbourhood clusters (--node-pattern, e.g.
                                cluster_one_maize__045.C5H_defaultnode.csv, genes in column
                                'name') are added to the modules of interest of the decay run
                                they belong to, named e.g. C5H_defaultnode (source = cytoscape)
  <sp>_hub_pairwise.tsv         the same Cytoscape hub (matched by name, e.g. C5H) compared across
                                every pair of decay runs: overlap stats, hypergeometric p (hub gene
                                excluded) + BH, and the genes kept / lost (A only) / gained (B only)
  <sp>_hub_gene_tiers.tsv       every gene in any decay's cluster of a hub: name, query/target/hub
                                flags, tier code and 1/0 per decay run (NA = hub absent in that run)
  <sp>_hub_decay_tier_matrix.tsv / _heatmap.pdf/.png  rows = hubs, columns = target genes (query
                                genes without --targets); cell = tier code of the decay runs whose
                                hub cluster contains the gene; NA = in none; self = the hub gene (diagonal line)
  <sp>_membership.tsv           one row per (run, query gene, module containing it)
  <sp>_gene_module_counts.tsv   query genes x runs: number of modules containing each gene
  <sp>_module_pairwise.tsv      module-level best-match overlap (Jaccard, overlap coef,
                                Rand index, adjusted Rand index, one-sided hypergeometric /
                                Fisher p-value + BH-adjusted p within each run comparison)
                                for each gene and run pair
  <sp>_comparison_summary.tsv   per run comparison: means over unique best-matched module pairs
                                (use --reference to restrict to reference vs each other run)
  <sp>_neighborhood_pairwise.tsv  neighborhood overlap for each gene and run pair
  <sp>_query_comodule.tsv       per run: pairs of query genes that share >=1 module
  <sp>_target_overlap.tsv       (with --targets/--target) for each module containing a query
                                gene (A) and its best-matched module in another run (B):
                                number of target genes in each, as a fraction of the target
                                list, of the targets present in that run and of the module,
                                a hypergeometric enrichment p-value, and the targets in both;
                                plus target-set Jaccard / overlap coef / retention computed
                                only on the targets present in A and B (query gene excluded)
  <sp>_target_comparison_summary.tsv  (with --targets) per run comparison: mean target-set
                                Jaccard, overlap coef and retention over best-matched pairs
  <sp>_target_decay_tier_matrix.tsv  (with --targets) rows = each (query gene, module containing
                                it in the original '*orig*' run, or --reference); columns = target
                                genes. Decay runs ranked by decay value (lowest = 1); cell = which
                                runs' best match for that module contains the target: 1/2/3 = only
                                that run, 4 = 1&2, 5 = 2&3, 6 = 1&2&3, 7 = 1&3;
                                0 = in the original module but in no match; NA = not in
                                the original module; self = the target is the module's own
                                query gene (white cell with a diagonal line in the heatmap); in the
                                collapsed matrix 'self:<code>' = own query gene, scored
                                through the group's other query genes (diagonal line over that colour). Also lists the
                                best-matched cluster per decay. Columns named by the target
                                list's 2nd column; all-NA target columns are dropped (all-NA rows are
                                kept here but left out of the heatmap); rows follow the --genes
                                order and columns the --targets order (--sort-columns: order
                                columns by row 1's codes, highest leftmost, ties by row 2, ...)
  <sp>_target_decay_tier_heatmap.pdf/.png  heatmap of that matrix, one colour per code, drawn
                                with R/ggplot2 by plot_tier_heatmap.R (editable text in the PDF);
                                its input is written as _heatmap_data.tsv (long format) and
                                _heatmap_legend.tsv. --plot-engine python uses matplotlib instead
  <sp>_collapsed_target_decay_tier_matrix.tsv / _heatmap.pdf/.png  same, but rows are groups
                                of original modules merged through shared best matches in ANY
                                decay run; each decay's set = union of the matched modules
  <sp>_collapsed_*.tsv          same statistics after merging modules linked by best matches:
                                within a comparison, A and B modules connected through
                                best-match links (e.g. A55,A2869 -> B87,B27) are merged into
                                one A and one B module (gene union) and compared as a group.
                                Files: _collapsed_module_pairwise, _collapsed_comparison_summary,
                                _collapsed_target_overlap, _collapsed_target_comparison_summary

Usage:
  conda activate coexpr
  python module_overlap.py --species brachy --genes my_genes.txt
  python module_overlap.py --species maize --gene GRMZM2G139374,GRMZM2G162749
  python module_overlap.py --species brachy --genes my_genes.txt --targets other_genes.txt
"""

import argparse
import csv
import glob
import itertools
import os
import re
import sys
from collections import defaultdict

try:
    from scipy.stats import hypergeom
except ImportError:
    sys.exit("scipy is required: conda install -n coexpr scipy")

csv.field_size_limit(sys.maxsize)  # Members fields can be very long


# --------------------------------------------------------------------------- #
# Loading
# --------------------------------------------------------------------------- #
def find_module_files(directory, species, pattern):
    """Return module files whose name contains `species` (case-insensitive)."""
    files = sorted(glob.glob(os.path.join(directory, pattern)))
    hits = [f for f in files if species.lower() in os.path.basename(f).lower()]
    keep = []
    for f in hits:
        if os.path.getsize(f) == 0:
            print(f"  [skip] empty file: {os.path.basename(f)}", file=sys.stderr)
            continue
        keep.append(f)
    return keep


def run_label(path):
    """Short label for a run, e.g. cluster_one_brachy_decay25_025.modules.csv -> brachy_decay25_025."""
    name = os.path.basename(path)
    name = re.sub(r"\.modules.*\.csv$", "", name)
    name = re.sub(r"^cluster_one_", "", name)
    return name.replace("__", "_")


# decay-tier matrix cell codes: set of decay ranks (1 = lowest decay) whose best-matched
# module contains the target -> code written in the cell
TIER_CODES = {
    frozenset(): 0,
    frozenset({1}): 1, frozenset({2}): 2, frozenset({3}): 3,
    frozenset({1, 2}): 4, frozenset({2, 3}): 5, frozenset({1, 2, 3}): 6,
    frozenset({1, 3}): 7,
}


def tier_code(ranks):
    """Cell code for a set of decay ranks; combinations outside TIER_CODES (only possible
    with more than 3 decay runs) are written as e.g. '1+4'."""
    return TIER_CODES.get(frozenset(ranks), "+".join(map(str, sorted(ranks))))


# heatmap colours per cell code (6/5/4/2 as requested; the rest chosen to stay distinct)
TIER_COLORS = {
    6: "#8B0000",   # dark red        decays 1&2&3
    5: "#FF8C00",   # dark orange     decays 2&3
    4: "#F08080",   # light red       decays 1&2
    3: "#9ACD32",   # yellow-green    decay 3 only
    2: "#FFE600",   # yellow          decay 2 only
    1: "#4F8FD6",   # blue            decay 1 only
    7: "#7B3294",   # purple          decays 1&3
    0: "#9E9E9E",   # grey            in original module, in no match
    "NA": "#FFFFFF",  # white         not in original module
}


def tier_code_label(code, decays, na_label="NA: not in original module"):
    """Legend text for a cell code, e.g. 4 -> '4: decay 15 & 25'."""
    if code == "NA":
        return na_label
    if code == 0:
        return "0: in original module, no match"
    ranks = next((sorted(k) for k, v in TIER_CODES.items() if v == code), None)
    if not ranks or max(ranks) > len(decays):
        return str(code)
    return f"{code}: decay " + " & ".join(str(decays[i - 1]) for i in ranks)


# heatmap engine, set from the command line in main(): "r" (ggplot2) or "python"
PLOT = {"engine": "r", "rscript": None}
R_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "plot_tier_heatmap.R")


def find_rscript(given=None):
    """Rscript to use: --rscript, else Rscript on PATH, else the base miniconda R."""
    import shutil
    for c in (given, shutil.which("Rscript"), os.path.expanduser("~/miniconda3/bin/Rscript")):
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    return None


SELF_LABEL = "module's own gene"


def split_cell(v):
    """Tier-matrix cell -> (fill code, is the module's own gene).
    'self'   = target is the module's own query / hub gene, no score  -> ("NA", True)
    'self:6' = own gene, scored through the group's other query genes -> (6, True)
    The heatmap draws own-gene cells with the fill code and a diagonal line across the cell."""
    if v == "self":
        return "NA", True
    if isinstance(v, str) and v.startswith("self:"):
        c = v[5:]
        return (int(c) if c.isdigit() else c), True
    return v, False


def tier_legend_codes(cells, hide_codes=()):
    """Codes in legend order: 6..0 and NA always (7 only when it occurs), then any
    combinations beyond 3 decays ('1+4' etc., drawn in dark grey)."""
    present = {split_cell(v)[0] for row in cells for v in row}
    codes = [c for c in TIER_COLORS
             if (c != 7 or c in present) and c not in hide_codes]
    codes += sorted({v for v in present if v not in TIER_COLORS}, key=str)
    return codes


def plot_tier_heatmap(path, row_labels, col_labels, cells, decays, title="",
                      ylabel="query gene (original-run cluster)", xlabel="target genes",
                      legend_title="target in matched module of",
                      na_label="NA: not in original module", hide_codes=()):
    """Categorical heatmap of the decay-tier matrix (one colour per cell code).
    Rows and columns are drawn in the order given (first row at the top). With the R
    engine the long-format data (<stem>_data.tsv) and legend (<stem>_legend.tsv) are
    written next to the PDF and plotted by plot_tier_heatmap.R with ggplot2; if R is
    unavailable or fails, falls back to matplotlib."""
    if not cells or not col_labels:
        print("  [skip] heatmap: matrix is empty")
        return
    if PLOT["engine"] == "r":
        if plot_tier_heatmap_r(path, row_labels, col_labels, cells, decays, title, ylabel,
                               xlabel, legend_title, na_label, hide_codes):
            return
        print("  [warn] ggplot2 heatmap failed; falling back to matplotlib", file=sys.stderr)
    plot_tier_heatmap_py(path, row_labels, col_labels, cells, decays, title, ylabel, xlabel,
                         legend_title, na_label, hide_codes)


def plot_tier_heatmap_r(path, row_labels, col_labels, cells, decays, title, ylabel, xlabel,
                        legend_title, na_label, hide_codes):
    """Write long-format data + legend TSVs and run plot_tier_heatmap.R. True on success."""
    import subprocess
    rscript = PLOT["rscript"]
    if not rscript or not os.path.isfile(R_SCRIPT):
        print(f"  [warn] Rscript or {R_SCRIPT} not found", file=sys.stderr)
        return False
    clean = lambda x: re.sub(r"[\t\r\n]", " ", str(x))
    stem = re.sub(r"\.pdf$", "", path)
    data_f, legend_f = f"{stem}_data.tsv", f"{stem}_legend.tsv"
    with open(data_f, "w") as fh:
        fh.write("row\tcol\tcode\tself\trow_order\tcol_order\n")
        for i, (rl, row) in enumerate(zip(row_labels, cells), 1):
            for j, (cl, v) in enumerate(zip(col_labels, row), 1):
                code, own = split_cell(v)
                fh.write(f"{clean(rl)}\t{clean(cl)}\t{clean(code)}\t{int(own)}\t{i}\t{j}\n")
    with open(legend_f, "w") as fh:
        fh.write("code\tlabel\tcolor\n")
        for c in tier_legend_codes(cells, hide_codes):
            fh.write(f"{clean(c)}\t{clean(tier_code_label(c, decays, na_label))}\t"
                     f"{TIER_COLORS.get(c, '#5A5A5A')}\n")
    res = subprocess.run([rscript, R_SCRIPT, data_f, legend_f, path, title, xlabel, ylabel,
                          legend_title, SELF_LABEL], capture_output=True, text=True)
    if res.returncode != 0:
        print(res.stderr.strip()[-2000:], file=sys.stderr)
        return False
    print(res.stdout.rstrip())
    print(f"  wrote {data_f}, {legend_f} (heatmap input)")
    return True


def plot_tier_heatmap_py(path, row_labels, col_labels, cells, decays, title, ylabel, xlabel,
                         legend_title, na_label, hide_codes):
    """matplotlib version of the heatmap (--plot-engine python, or fallback)."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap
        from matplotlib.patches import Patch
    except ImportError:
        print("  [skip] heatmap: matplotlib not installed (conda install -n coexpr matplotlib-base)")
        return
    codes = tier_legend_codes(cells, hide_codes)
    idx = {c: i for i, c in enumerate(codes)}
    cmap = ListedColormap([TIER_COLORS.get(c, "#5A5A5A") for c in codes])
    data = [[idx[split_cell(v)[0]] for v in row] for row in cells]

    n_r, n_c = len(row_labels), len(col_labels)
    fig, ax = plt.subplots(figsize=(max(6, 0.32 * n_c + 4), max(3, 0.3 * n_r + 2.5)))
    ax.pcolormesh(data, cmap=cmap, vmin=-0.5, vmax=len(codes) - 0.5,
                  edgecolors="#D0D0D0", linewidth=0.5)
    for i, row in enumerate(cells):          # diagonal line across the module's own gene
        for j, v in enumerate(row):
            if split_cell(v)[1]:
                # y axis is inverted: bottom-left to top-right on screen
                ax.plot([j + 0.12, j + 0.88], [i + 0.88, i + 0.12], color="black", lw=0.9)
    ax.set_xticks([i + 0.5 for i in range(n_c)])
    ax.set_xticklabels(col_labels, rotation=90, fontsize=8)
    ax.set_yticks([i + 0.5 for i in range(n_r)])
    ax.set_yticklabels(row_labels, fontsize=8)
    ax.invert_yaxis()                      # first row at the top, as in the table
    ax.xaxis.tick_top()
    ax.xaxis.set_label_position("top")
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    handles = [Patch(facecolor=TIER_COLORS.get(c, "#5A5A5A"), edgecolor="#808080",
                     label=tier_code_label(c, decays, na_label)) for c in codes]
    if any(split_cell(v)[1] for row in cells for v in row):
        from matplotlib.lines import Line2D
        handles.append(Line2D([], [], color="black", linestyle="-", lw=0.9,
                              label=f"/: {SELF_LABEL}"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False,
              fontsize=8, title=legend_title, title_fontsize=8)
    if title:
        fig.suptitle(title, fontsize=10, y=0.995)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    fig.savefig(re.sub(r"\.pdf$", ".png", path), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {path} (+ .png)")


def find_orig_label(labels):
    """The single run label containing 'orig' (the original run), or None."""
    hits = [l for l in labels if "orig" in l.lower()]
    return hits[0] if len(hits) == 1 else None


def decay_value(label):
    """Decay factor of a run = last number in its label (brachy_decay15_015 -> 15, Ja_035 -> 35)."""
    nums = re.findall(r"\d+", label)
    return int(nums[-1]) if nums else float("inf")


def load_modules(path, case_insensitive=True):
    """
    Parse a ClusterONE CSV.
    Returns dict: cluster_id -> {"genes": set, "size", "density", "quality", "pvalue"}
    Gene IDs are lower-cased when case_insensitive=True.
    """
    modules = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            genes = row["Members"].split()
            if case_insensitive:
                genes = [g.lower() for g in genes]
            modules[row["Cluster"]] = {
                "genes": set(genes),
                "size": int(row["Size"]),
                "density": row["Density"],
                "quality": row["Quality"],
                "pvalue": row["P-value"],
            }
    return modules


def load_node_clusters(directory, species, pattern, labels, case_insensitive=True):
    """
    Clusters exported from Cytoscape (a gene and all of its direct network neighbours),
    e.g. cluster_one_maize__045.C5H_defaultnode.csv with the genes in column "name".

    Each file is assigned to the ClusterONE decay run with the same species and decay
    number (the first number after the species in the file name; '*orig*' runs are
    skipped), and named '<tag>_defaultnode', where tag is the rest of the file name with
    the 'defaultnode' / 'default node' words removed (C5H, PTAL1a, TyrA1-2, ...).

    Returns ({run label: {cluster name: set of genes}}, {gene: enzyme name}) -- the
    second from the optional "enzyme" column.
    """
    out, enzymes = defaultdict(dict), {}
    if not pattern:
        return out, enzymes
    decay_runs = defaultdict(list)
    for lab in labels:
        if "orig" not in lab.lower():
            decay_runs[decay_value(lab)].append(lab)
    sp = re.escape(species)
    for path in sorted(glob.glob(os.path.join(directory, pattern))):
        base = os.path.basename(path)
        stem = re.sub(r"\.csv$", "", base, flags=re.I)
        m = re.match(rf"^(?:cluster_one_)?{sp}[_.\s]*(?:decay)?(\d+)(?:[_.]\d+(?=[_.\s]|$))?[_.\s]*(.*)$",
                     stem, flags=re.I)
        if not m:
            continue
        decay, rest = int(m.group(1)), m.group(2)
        tag = re.sub(r"default\s*node", " ", rest, flags=re.I)
        tag = re.sub(r"[_.\s]+", "_", tag).strip("_") or "cluster"
        hits = decay_runs.get(decay, [])
        if len(hits) != 1:
            print(f"  [skip] node cluster {base}: no unique run with decay {decay} ({hits or 'none'})",
                  file=sys.stderr)
            continue
        genes = set()
        with open(path, newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                g = (row.get("name") or "").strip()
                if not g:
                    continue
                if case_insensitive:
                    g = g.lower()
                genes.add(g)
                enz = (row.get("enzyme") or "").strip()
                if enz:
                    enzymes.setdefault(g, enz)
        if not genes:
            print(f"  [skip] node cluster {base}: no genes in column 'name'", file=sys.stderr)
            continue
        name = f"{tag}_defaultnode"
        if name in out[hits[0]]:
            print(f"  [warn] duplicate node cluster {name} in {hits[0]}; merging genes", file=sys.stderr)
            genes |= out[hits[0]][name]
        out[hits[0]][name] = genes
    return out, enzymes


def build_gene_index(modules):
    """gene -> list of cluster ids containing it."""
    idx = defaultdict(list)
    for cid, m in modules.items():
        for g in m["genes"]:
            idx[g].append(cid)
    return idx


def read_gene_names(path, header=False):
    """
    gene ID (as written) -> name from the second column of a gene list file
    (tab- or space-delimited; e.g. an enzyme name). Genes without a name are omitted.
    """
    names = {}
    if not path:
        return names
    with open(path, encoding="utf-8-sig") as fh:
        header_pending = header
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if line and header_pending:
                header_pending = False
                continue
            parts = line.split(None, 1)
            if len(parts) == 2 and "," not in parts[0]:
                names[parts[0]] = parts[1].strip()
    return names


def read_gene_list(args, file_attr="genes", list_attr="gene", header=False):
    """
    Gene IDs from a file (--genes / --targets) and/or a comma list (--gene / --target).
    Only the first column of the file is used (tab- or space-delimited); other columns
    are notes. With header=True the first non-empty line is a column header and is skipped.
    """
    path, inline = getattr(args, file_attr), getattr(args, list_attr)
    genes = []
    if path:
        # utf-8-sig drops a BOM; strip() below also removes Windows \r line endings
        with open(path, encoding="utf-8-sig") as fh:
            header_pending = header
            for line in fh:
                line = line.split("#", 1)[0].strip()
                if line and header_pending:
                    header_pending = False
                    continue
                if line:
                    # gene ID = first column (tab- or space-delimited); later columns
                    # (e.g. gene names) are ignored. A comma list in column 1 is also ok.
                    first = line.split()[0]
                    genes.extend(t for t in first.split(",") if t)
    if inline:
        genes.extend(t for t in inline.split(",") if t.strip())
    # de-duplicate, preserve order
    seen, out = set(), []
    for g in genes:
        g = g.strip()
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out


# --------------------------------------------------------------------------- #
# Overlap metrics
# --------------------------------------------------------------------------- #
def overlap_stats(a, b):
    inter = len(a & b)
    union = len(a | b)
    return {
        "intersection": inter,
        "jaccard": inter / union if union else 0.0,
        # overlap coefficient: 1.0 if the smaller set is fully contained in the larger
        "overlap_coef": inter / min(len(a), len(b)) if a and b else 0.0,
    }


def _c2(n):
    return n * (n - 1) / 2


def rand_indices(a, b, n_universe):
    """
    Rand index (RI) and adjusted Rand index (ARI) between two modules.

    Each module is treated as a 2-way partition of the gene universe
    (in-module vs. not-in-module), and the two partitions are compared with the
    standard pair-counting Rand index. The universe is all genes assigned to any
    module in either of the two runs being compared.

    Caveat: because modules are small relative to the universe, most gene pairs
    are "both outside" in both runs, so RI is always close to 1 and differences
    are compressed. ARI corrects for chance agreement (1 = identical,
    ~0 = no more overlap than random) and is usually the more informative of the two.
    """
    n11 = len(a & b)
    n10 = len(a) - n11
    n01 = len(b) - n11
    n00 = n_universe - n11 - n10 - n01
    total = _c2(n_universe)
    if total == 0:
        return float("nan"), float("nan")
    sum_ij = _c2(n11) + _c2(n10) + _c2(n01) + _c2(n00)
    rows = _c2(n11 + n10) + _c2(n01 + n00)   # partition by module A
    cols = _c2(n11 + n01) + _c2(n10 + n00)   # partition by module B
    ri = (total + 2 * sum_ij - rows - cols) / total
    expected = rows * cols / total
    max_index = 0.5 * (rows + cols)
    ari = (sum_ij - expected) / (max_index - expected) if max_index != expected else float("nan")
    return ri, ari


def overlap_pvalue(a, b, n_universe, exclude=None):
    """
    One-sided hypergeometric p-value for the overlap of modules a and b
    (identical to a one-sided 'greater' Fisher's exact test on the 2x2 table):
    P(X >= |a & b|) when drawing |b| genes at random from a universe of
    n_universe genes, of which |a| are in module a.

    `exclude` (the query gene) is removed from both modules and the universe,
    because both modules were chosen for containing it, so it is shared by
    construction and would otherwise inflate significance.
    """
    if exclude is not None:
        ex = {exclude} if isinstance(exclude, str) else set(exclude)
        ex &= a | b
        a, b = a - ex, b - ex
        n_universe -= len(ex)
    k = len(a & b)
    return float(hypergeom.sf(k - 1, n_universe, len(a), len(b)))


def target_enrichment(module, targets, universe, exclude=None):
    """
    One-sided hypergeometric p-value that `module` holds more target genes than
    expected: P(X >= k) drawing |module| genes from `universe` (all genes in any
    module of that run), of which the targets in the universe are 'successes'.
    The query gene is removed from module, targets and universe, since the module
    was chosen for containing it.
    """
    if not module:
        return float("nan")
    if exclude is not None:
        ex = {exclude} if isinstance(exclude, str) else set(exclude)
        module, targets, universe = module - ex, targets - ex, universe - ex
    t_in = targets & universe
    k = len(module & t_in)
    return float(hypergeom.sf(k - 1, len(universe), len(t_in), len(module)))


def bh_adjust(pvals):
    """Benjamini-Hochberg adjusted p-values (same order as input)."""
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i], reverse=True)
    adj = [0.0] * n
    running_min = 1.0
    for rank_from_top, i in enumerate(order):
        rank = n - rank_from_top  # 1-based rank in ascending order
        running_min = min(running_min, pvals[i] * n / rank)
        adj[i] = running_min
    return adj


def collapse_best_matches(pair_rows, la, lb):
    """
    Group the best-match links between run A and run B into connected components.

    Each matched row of pair_rows is an edge (A module -> B module). Modules linked
    directly or through a chain of shared best matches end up in one group, e.g.
    A55->B87, A2869->B87, A55->B27  =>  group {A55, A2869} <-> {B27, B87}.

    Returns (groups, unmatched_A) where groups is a list of
    (sorted A cluster ids, sorted B cluster ids, sorted query genes as given)
    and unmatched_A is the set of A modules whose query gene is in no module of B.
    """
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    edges, matched_a, all_a = [], set(), set()
    for r in pair_rows:
        if r[1] != la or r[4] != lb:
            continue
        all_a.add(r[2])
        if r[5] == "NA":
            continue
        a, b = ("A", r[2]), ("B", r[5])
        parent[find(a)] = find(b)
        edges.append((a, r[0]))
        matched_a.add(r[2])

    comps = defaultdict(lambda: (set(), set(), set()))
    for node in list(parent):
        side, cid = node
        comps[find(node)][0 if side == "A" else 1].add(cid)
    for a, qg in edges:
        comps[find(a)][2].add(qg)

    key = lambda c: int(c) if c.isdigit() else c
    groups = [(sorted(A, key=key), sorted(B, key=key), sorted(Q)) for A, B, Q in comps.values()]
    groups.sort(key=lambda g: key(g[0][0]))
    return groups, all_a - matched_a


def allpairs_overlap(modules):
    """
    Overlap between EVERY pair of modules within one run (background distribution,
    as in GO-term-enrichment/calc_percent_cluster_overlap.py).

    Returns a dict of numpy arrays:
      intersection, jaccard, overlap_coef  -- one value per unordered pair (i < j)
      frac_of_module                       -- |A & B| / |A| for both orders of each pair
                                              (the reference script's result1/result2)
    Intersections come from a sparse module x gene incidence matrix (M M^T), so all
    pairs are computed at once.
    """
    import numpy as np
    from scipy import sparse
    cids = list(modules)
    gene_id = {}
    rows, cols = [], []
    for i, c in enumerate(cids):
        for g in modules[c]["genes"]:
            rows.append(i)
            cols.append(gene_id.setdefault(g, len(gene_id)))
    n = len(cids)
    if n < 2:
        return None
    M = sparse.csr_matrix((np.ones(len(rows), dtype=np.int32), (rows, cols)), shape=(n, len(gene_id)))
    sizes = np.asarray(M.sum(axis=1)).ravel().astype(float)
    inter = (M @ M.T).toarray().astype(float)
    iu, ju = np.triu_indices(n, k=1)
    k = inter[iu, ju]
    sa, sb = sizes[iu], sizes[ju]
    return {
        "intersection": k,
        "jaccard": k / (sa + sb - k),
        "overlap_coef": k / np.minimum(sa, sb),
        "frac_of_module": np.concatenate([k / sa, k / sb]),
    }


def mean(v):
    return sum(v) / len(v) if v else float("nan")


def fmt(x):
    if isinstance(x, float):
        # p-values can be tiny; keep them readable in scientific notation
        return f"{x:.4f}" if x == 0 or abs(x) >= 1e-3 else f"{x:.3e}"
    return str(x)


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        for r in rows:
            w.writerow([fmt(v) for v in r])
    print(f"  wrote {path} ({len(rows)} rows)")


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=".", help="directory with module files (default: current directory)")
    ap.add_argument("--species", required=True, help="substring identifying the species in filenames (brachy, maize, Ja)")
    ap.add_argument("--pattern", default="*.modules.csv", help="glob for module files (default: *.modules.csv)")
    ap.add_argument("--genes", help="file of query gene IDs (one per line; '#' comments ok)")
    ap.add_argument("--gene", help="comma-separated query gene IDs")
    ap.add_argument("--targets",
                    help="tab-delimited file of TARGET genes: gene IDs in the first column, first line is "
                         "a header (skipped), other columns are ignored. For each module containing a "
                         "query gene, and its best-matched module in every other run, report how many "
                         "target genes it contains (-> <sp>_target_overlap.tsv)")
    ap.add_argument("--target", help="comma-separated target gene IDs")
    ap.add_argument("--targets-no-header", action="store_true",
                    help="the --targets file has no header line")
    ap.add_argument("--outdir", default="module_overlap_out", help="output directory")
    ap.add_argument("--case-sensitive", action="store_true", help="match gene IDs case-sensitively")
    ap.add_argument("--node-pattern", default="*node*.csv",
                    help="glob for Cytoscape neighbourhood clusters (genes in column 'name'), added to "
                         "the modules of interest in <sp>_interest_module_overlap.tsv; '' to disable "
                         "(default: *node*.csv)")
    ap.add_argument("--plot-engine", choices=("r", "python"), default="r",
                    help="heatmaps with R/ggplot2 (default; editable PDF text) or python/matplotlib")
    ap.add_argument("--rscript", help="path to Rscript (default: Rscript on PATH, else ~/miniconda3/bin/Rscript)")
    ap.add_argument("--sort-columns", action="store_true",
                    help="order tier-matrix columns by their cell codes (highest in row 1 leftmost) "
                         "instead of the --targets order (default: input order)")
    ap.add_argument("--quantiles", default="0.95,0.99,0.995",
                    help="comma-separated quantiles of the all-module-pairs overlap distribution "
                         "computed per run / decay factor (-> <sp>_allmodule_percentiles.tsv; "
                         "default 0.95,0.99,0.995)")
    ap.add_argument("--reference",
                    help="substring of the reference run label (e.g. 'orig'); the comparison summary then "
                         "reports only reference vs each other run. Default: all run pairs.")
    args = ap.parse_args()
    PLOT["engine"] = args.plot_engine
    if args.plot_engine == "r":
        PLOT["rscript"] = find_rscript(args.rscript)
        if not PLOT["rscript"]:
            print("  [warn] Rscript not found; heatmaps will use matplotlib", file=sys.stderr)

    query = read_gene_list(args)
    if not query:
        ap.error("provide query genes with --genes and/or --gene")
    ci = not args.case_sensitive
    norm = (lambda g: g.lower()) if ci else (lambda g: g)
    qnorm = {norm(g): g for g in query}  # normalized -> as given by user

    # optional target genes (counted inside the modules of interest)
    targets = read_gene_list(args, "targets", "target", header=not args.targets_no_header)
    tnorm = {norm(g): g for g in targets}  # normalized -> as given by user
    r_norm = norm  # for excluding the query gene from target enrichment
    if targets:
        print(f"Target genes: {len(targets)} (first: {', '.join(targets[:3])})")

    files = find_module_files(args.dir, args.species, args.pattern)
    if len(files) < 1:
        sys.exit(f"No non-empty files matching '{args.pattern}' containing '{args.species}' in {args.dir}")
    print(f"Species '{args.species}': {len(files)} runs")
    for f in files:
        print(f"  {run_label(f):30s} <- {os.path.basename(f)}")
    print(f"Query genes: {len(query)}")

    # load every run
    runs = {}  # label -> (modules, gene_index)
    for f in files:
        mods = load_modules(f, case_insensitive=ci)
        runs[run_label(f)] = (mods, build_gene_index(mods))
    labels = list(runs)

    # Cytoscape neighbourhood clusters (gene + direct neighbours), per decay run
    node_clusters, node_enzymes = load_node_clusters(args.dir, args.species, args.node_pattern,
                                                     labels, case_insensitive=ci)
    if node_clusters:
        print("Cytoscape node clusters:")
        for lab in labels:
            for name, genes in node_clusters.get(lab, {}).items():
                print(f"  {lab:30s} {name} ({len(genes)} genes)")

    ref_label = None
    if args.reference:
        hits = [l for l in labels if args.reference.lower() in l.lower()]
        if len(hits) != 1:
            sys.exit(f"--reference '{args.reference}' must match exactly one run label; matched: {hits or 'none'}")
        ref_label = hits[0]
        print(f"Reference run: {ref_label}")

    # all genes assigned to any module in each run (universe for the Rand index)
    run_genes = {lab: set(idx) for lab, (_, idx) in runs.items()}

    os.makedirs(args.outdir, exist_ok=True)
    pre = os.path.join(args.outdir, args.species)

    # ---- 0a. background: overlap percentiles over ALL module pairs, per run / decay ----
    # Every pair of modules within one ClusterONE file is compared (as in
    # calc_percent_cluster_overlap.py), including the pairs that share no genes.
    # Metrics are fractions (0-1), not percents:
    #   jaccard        |A&B| / |A|B|
    #   frac_of_module |A&B| / |A| for both orders of each pair (the reference script's
    #                  result1/result2 pooled into one distribution)
    #   overlap_coef   |A&B| / min(|A|, |B|)
    import numpy as np
    quantiles = [float(q) for q in args.quantiles.split(",") if q.strip()]
    qcols = [f"q{q:g}" for q in quantiles]
    bg_metrics = ("jaccard", "frac_of_module", "overlap_coef")
    background = {}  # (run, metric) -> list of quantile values
    pct_rows = []
    for lab in labels:
        ov = allpairs_overlap(runs[lab][0])
        if ov is None:
            print(f"  [skip] background for {lab}: fewer than 2 modules")
            continue
        n_mod = len(runs[lab][0])
        for metric in bg_metrics:
            v = ov[metric]
            qs = [float(x) for x in np.quantile(v, quantiles)]
            background[(lab, metric)] = qs
            pct_rows.append([lab, decay_value(lab), n_mod, metric, int(v.size), float(v.mean())] + qs)
    write_tsv(f"{pre}_allmodule_percentiles.tsv",
              ["run", "decay", "n_modules", "metric", "n_values", "mean"] + qcols, pct_rows)

    # ---- 0b. modules of interest vs background, per run / decay ----
    # Within each run, every pair of modules that contain a query gene is compared, and
    # each overlap metric is checked against that run's background quantiles from 0a.
    # exceeds_<metric> = highest quantile the observed value is strictly greater than
    # (e.g. 'q0.99'); empty if it exceeds none. frac_of_module is checked for A and B.
    # Cytoscape node clusters of that run (--node-pattern) are added to the modules of
    # interest (source = cytoscape); they are NOT part of the background in 0a.
    # Note: two modules that contain the same query gene share it by construction
    # (see shared_query_genes).
    def exceeded(lab, metric, val):
        qs = background.get((lab, metric))
        if qs is None:
            return "NA"
        hits = [c for c, t in zip(qcols, qs) if val > t]
        return hits[-1] if hits else ""

    # gene names (enzyme names) from the 2nd column of --genes / --targets, keyed by the
    # normalized ID; genes in the intersection are reported with their names where known
    name_of = {norm(g): n for g, n in read_gene_names(args.targets,
                                                      header=not args.targets_no_header).items()}
    name_of.update({norm(g): n for g, n in read_gene_names(args.genes).items()})
    for g, n in node_enzymes.items():  # enzyme column of the Cytoscape files, as fallback
        name_of.setdefault(g, n)
    as_given = {**tnorm, **qnorm}  # normalized -> ID as written in the gene lists
    qname = lambda q: name_of.get(norm(q), "")
    names_list = lambda qs: ",".join(qname(q) or "NA" for q in qs)

    key_c = lambda c: (0, int(c), "") if c.isdigit() else (1, 0, c)
    int_rows = []
    for lab in labels:
        mods, idx = runs[lab]
        # this run's background quantiles, written on every row of the run
        bg = [v for m in bg_metrics for v in background.get((lab, m), [float("nan")] * len(qcols))]
        # modules of interest: ClusterONE modules containing a query gene + node clusters
        genes_of, source = {}, {}
        mq = defaultdict(list)  # module -> query genes (as given) it contains
        for qn, qg in qnorm.items():
            for cid in idx.get(qn, []):
                mq[cid].append(qg)
                genes_of[cid], source[cid] = mods[cid]["genes"], "clusterone"
        for name, genes in node_clusters.get(lab, {}).items():
            genes_of[name], source[name] = genes, "cytoscape"
            mq[name] = [qg for qn, qg in qnorm.items() if qn in genes]
        for ca, cb in itertools.combinations(sorted(genes_of, key=key_c), 2):
            ga, gb = genes_of[ca], genes_of[cb]
            shared = ga & gb
            k = len(shared)
            j = k / len(ga | gb)
            fa, fb = k / len(ga), k / len(gb)
            oc = k / min(len(ga), len(gb))
            shared_q = sorted(set(mq[ca]) & set(mq[cb]))
            shared_ids = sorted(as_given.get(g, g) for g in shared)
            shared_named = sorted(f"{name_of[g]} ({as_given.get(g, g)})" for g in shared if g in name_of)
            int_rows.append([lab, decay_value(lab),
                             ca, source[ca], len(ga), ",".join(mq[ca]), names_list(mq[ca]),
                             cb, source[cb], len(gb), ",".join(mq[cb]), names_list(mq[cb]),
                             k, j, fa, fb, oc,
                             exceeded(lab, "jaccard", j),
                             exceeded(lab, "frac_of_module", fa),
                             exceeded(lab, "frac_of_module", fb),
                             exceeded(lab, "overlap_coef", oc),
                             len(shared_q), ",".join(shared_q), names_list(shared_q),
                             len(shared_named), "; ".join(shared_named), " ".join(shared_ids)]
                            + bg)
    write_tsv(f"{pre}_interest_module_overlap.tsv",
              ["run", "decay", "cluster_A", "source_A", "size_A", "query_genes_A", "query_names_A",
               "cluster_B", "source_B", "size_B", "query_genes_B", "query_names_B", "intersection",
               "jaccard", "frac_of_A", "frac_of_B", "overlap_coef",
               "exceeds_jaccard", "exceeds_frac_of_A", "exceeds_frac_of_B", "exceeds_overlap_coef",
               "n_shared_query_genes", "shared_query_genes", "shared_query_names",
               "n_named_intersection_genes", "named_intersection_genes", "intersection_genes"]
              + [f"bg_{m}_{c}" for m in bg_metrics for c in qcols],
              int_rows)

    print("\nBackground quantiles of all-module-pair overlap, per run / decay:")
    w = max([len(r[0]) for r in pct_rows] + [3])
    print(f"  {'run':{w}s} {'decay':>5s}  {'metric':15s}" + "".join(f"{c:>10s}" for c in qcols))
    for r in pct_rows:
        print(f"  {r[0]:{w}s} {r[1]!s:>5s}  {r[3]:15s}" + "".join(f"{v:10.4f}" for v in r[6:]))

    # ---- 1. membership: which modules contain each query gene, per run ----
    membership_rows, count_rows = [], []
    for qn, qg in qnorm.items():
        counts = []
        for lab in labels:
            mods, idx = runs[lab]
            cids = idx.get(qn, [])
            counts.append(len(cids))
            for cid in cids:
                m = mods[cid]
                other_q = sorted(qnorm[g] for g in m["genes"] & qnorm.keys() if g != qn)
                membership_rows.append([
                    lab, qg, cid, m["size"], m["density"], m["quality"], m["pvalue"],
                    len(other_q), ",".join(other_q),
                ])
        count_rows.append([qg] + counts)
    write_tsv(f"{pre}_membership.tsv",
              ["run", "query_gene", "cluster", "size", "density", "quality", "pvalue",
               "n_other_query_genes_in_module", "other_query_genes_in_module"],
              membership_rows)
    write_tsv(f"{pre}_gene_module_counts.tsv", ["query_gene"] + labels, count_rows)

    missing = [qnorm[q] for q, row in zip(qnorm, count_rows) if sum(row[1:]) == 0]
    if missing:
        print(f"  NOTE: {len(missing)} query gene(s) not in any module in any run: {', '.join(missing[:20])}"
              + (" ..." if len(missing) > 20 else ""))

    # ---- 2. module-level best-match overlap between runs, per gene ----
    # For every module containing gene X in run A, find the module containing X in
    # run B with the highest Jaccard. Done in both directions (A->B and B->A),
    # because the best match is not symmetric when modules overlap.
    pair_rows = []
    # (run_A, run_B) -> {(cluster_A, best_cluster_B): index into pair_rows}; unmatched -> None
    best_pairs = defaultdict(dict)
    universe = {(la, lb): len(run_genes[la] | run_genes[lb]) for la, lb in itertools.permutations(labels, 2)}
    for qn, qg in qnorm.items():
        for la, lb in itertools.permutations(labels, 2):
            mods_a, idx_a = runs[la]
            mods_b, idx_b = runs[lb]
            cids_a, cids_b = idx_a.get(qn, []), idx_b.get(qn, [])
            for ca in cids_a:
                ga = mods_a[ca]["genes"]
                if not cids_b:
                    pair_rows.append([qg, la, ca, len(ga), lb, "NA", 0, 0, 0.0, 0.0,
                                      "NA", "NA", "NA", "NA", 0, ""])
                    best_pairs[(la, lb)].setdefault((ca, None), None)
                    continue
                best = max(cids_b, key=lambda cb: overlap_stats(ga, mods_b[cb]["genes"])["jaccard"])
                gb = mods_b[best]["genes"]
                s = overlap_stats(ga, gb)
                ri, ari = rand_indices(ga, gb, universe[(la, lb)])
                pval = overlap_pvalue(ga, gb, universe[(la, lb)], exclude=qn)
                shared_q = sorted(qnorm[g] for g in ga & gb & qnorm.keys())
                pair_rows.append([qg, la, ca, len(ga), lb, best, len(gb),
                                  s["intersection"], s["jaccard"], s["overlap_coef"], ri, ari,
                                  pval, None,  # padj filled in below
                                  len(shared_q), ",".join(shared_q)])
                best_pairs[(la, lb)][(ca, best)] = len(pair_rows) - 1

    # BH correction within each run comparison (run_A -> run_B)
    P, PADJ = 12, 13  # column indices of pval / padj in pair_rows
    by_comp = defaultdict(list)
    for i, r in enumerate(pair_rows):
        if r[P] != "NA":
            by_comp[(r[1], r[4])].append(i)
    for idxs in by_comp.values():
        for i, q in zip(idxs, bh_adjust([pair_rows[i][P] for i in idxs])):
            pair_rows[i][PADJ] = q

    write_tsv(f"{pre}_module_pairwise.tsv",
              ["query_gene", "run_A", "cluster_A", "size_A", "run_B", "best_cluster_B", "size_B",
               "intersection", "jaccard", "overlap_coef", "rand_index", "adj_rand_index",
               "hypergeom_pval", "hypergeom_padj_BH",
               "n_query_genes_shared", "query_genes_shared"],
              pair_rows)

    # ---- 2c. target genes in the modules of interest and their best matches ----
    # Target-set overlap between module A and its best match B is computed ONLY on the
    # targets found in those two modules (TA = targets in A, TB = targets in B), not on
    # the whole target list, so targets absent from both modules don't affect it:
    #   target_jaccard     = |TA & TB| / |TA | TB|          (NA if neither has targets)
    #   target_overlap_coef = |TA & TB| / min(|TA|, |TB|)   (NA if either has none)
    #   target_retention_A = |TA & TB| / |TA|  fraction of A's targets also in B (NA if TA empty)
    # The query gene is removed from TA and TB first: both modules contain it by
    # construction, so counting it would inflate the overlap.
    target_stats = [None] * len(pair_rows)  # aligned with pair_rows; None = unmatched
    if targets:
        target_rows = []
        for i, r in enumerate(pair_rows):
            qg, la, ca, lb, cb = r[0], r[1], r[2], r[4], r[5]
            ga = runs[la][0][ca]["genes"]
            gb = runs[lb][0][cb]["genes"] if cb != "NA" else set()
            ta, tb = ga & tnorm.keys(), gb & tnorm.keys()
            qx = r_norm(qg)
            ta_x, tb_x = ta - {qx}, tb - {qx}
            shared_x, union_x = len(ta_x & tb_x), len(ta_x | tb_x)
            tj = shared_x / union_x if union_x else "NA"
            toc = shared_x / min(len(ta_x), len(tb_x)) if ta_x and tb_x else "NA"
            tret = shared_x / len(ta_x) if ta_x else "NA"
            if cb != "NA":
                target_stats[i] = (len(ta_x), len(tb_x), shared_x, tj, toc, tret)
            row = [qg, la, ca, len(ga), lb, cb, len(gb) if cb != "NA" else 0]
            for mod_genes, hits, lab in ((ga, ta, la), (gb, tb, lb)):
                in_run = len(tnorm.keys() & run_genes[lab])  # targets in any module of that run
                row += [len(hits),
                        len(hits) / len(tnorm),                            # % of the target list
                        len(hits) / in_run if in_run else float("nan"),    # % of targets present in run
                        len(hits) / len(mod_genes) if mod_genes else float("nan"),  # % of the module
                        target_enrichment(mod_genes, tnorm.keys(), run_genes[lab], exclude=r_norm(qg)),
                        ",".join(sorted(tnorm[g] for g in hits))]
            both = ta & tb
            row += [len(both), ",".join(sorted(tnorm[g] for g in both))]
            row += [len(ta_x), len(tb_x), shared_x, tj, toc, tret]
            target_rows.append(row)
        side = lambda s: [f"n_targets_{s}", f"frac_of_target_list_{s}", f"frac_of_targets_in_run_{s}",
                          f"frac_of_module_{s}", f"target_enrich_pval_{s}", f"targets_{s}"]
        write_tsv(f"{pre}_target_overlap.tsv",
                  ["query_gene", "run_A", "cluster_A", "size_A", "run_B", "best_cluster_B", "size_B"]
                  + side("A") + side("B") + ["n_targets_in_both", "targets_in_both"]
                  + ["n_targets_A_excl_query", "n_targets_B_excl_query", "n_targets_shared_excl_query",
                     "target_jaccard", "target_overlap_coef", "target_retention_A"],
                  target_rows)

    # ---- 2f. decay-tier matrix: (query gene, original cluster) x target genes ----
    # Rows: every module containing a query gene in the ORIGINAL run. Columns: target
    # genes. The other runs are the decay runs, ranked by decay value (lowest = 1).
    # Cell = code for which decay runs' best match (for that original module) contain
    # the target -- see TIER_CODES: 1/2/3 = only that decay, 4 = 1&2, 5 = 2&3,
    # 6 = 1&2&3, 7 = 1&3. 0 = target is in the original module but in none of its
    # matches. NA = target not in the original module; self = the target is the query gene.
    if targets:
        orig_label = ref_label or find_orig_label(labels)
        if orig_label is None:
            print("  [skip] decay-tier matrix: no unique '*orig*' run found; set --reference")
        else:
            decay_labels = sorted((l for l in labels if l != orig_label), key=decay_value)
            print(f"  decay-tier matrix: original = {orig_label}; tiers = "
                  + ", ".join(f"{i}:{l} (decay {decay_value(l)})" for i, l in enumerate(decay_labels, 1)))
            # (query gene, orig cluster, decay run) -> best-matched cluster in that run
            best_cb = {(r[0], r[2], r[4]): r[5] for r in pair_rows if r[1] == orig_label}
            target_cols = list(tnorm)  # normalized ids, in input order
            q_names = read_gene_names(args.genes)
            t_names = read_gene_names(args.targets, header=not args.targets_no_header)
            tier_rows = []
            for qn, qg in qnorm.items():
                for ca in runs[orig_label][1].get(qn, []):
                    matches, members = [], []
                    for lb in decay_labels:
                        cb = best_cb.get((qg, ca, lb), "NA")
                        matches.append(cb)
                        members.append(runs[lb][0][cb]["genes"] if cb != "NA" else set())
                    orig_genes = runs[orig_label][0][ca]["genes"]
                    cells = ["self" if t == qn else "NA" if t not in orig_genes
                             else tier_code({i for i, m in enumerate(members, 1) if t in m})
                             for t in target_cols]
                    tier_rows.append([qg, q_names.get(qg, ""), ca, runs[orig_label][0][ca]["size"]]
                                     + matches + cells)
            # column headers: target name (2nd column of --targets), or gene ID if unnamed;
            # a name shared by several targets becomes "name (geneID)" to keep columns distinct
            t_label = [t_names.get(tnorm[t], tnorm[t]) for t in target_cols]
            dup = {n for n in t_label if t_label.count(n) > 1}
            t_label = [f"{n} ({tnorm[t]})" if n in dup else n for n, t in zip(t_label, target_cols)]
            decays = [decay_value(l) for l in decay_labels]

            def write_tier_outputs(stem, lead_header, rows, row_label, title):
                """Drop all-NA target columns, write the TSV (all rows) and the heatmap
                (rows that are not all NA). rows = lead columns + one cell per target in
                target_cols (= --targets) order. Rows are kept in the order given (--genes
                order); columns stay in --targets order unless --sort-columns."""
                n_lead = len(lead_header)
                keep = [j for j in range(len(target_cols))
                        if any(r[n_lead + j] != "NA" for r in rows)]
                if args.sort_columns:
                    # highest code in row 1 leftmost; ties ordered by row 2, row 3, ...
                    rank = lambda v: v if isinstance(v, int) else (-1 if v == "NA" else -0.5)
                    keep.sort(key=lambda j: tuple(rank(r[n_lead + j]) for r in rows), reverse=True)
                rows = [r[:n_lead] + [r[n_lead + j] for j in keep] for r in rows]
                print(f"  {stem}: kept {len(keep)}/{len(target_cols)} target columns "
                      "(dropped targets that are NA in every row)")
                write_tsv(f"{pre}_{stem}_matrix.tsv", lead_header + [t_label[j] for j in keep], rows)
                hm_rows = [r for r in rows if any(v != "NA" for v in r[n_lead:])]
                print(f"  {stem} heatmap: {len(hm_rows)}/{len(rows)} rows "
                      "(left out rows that are NA for every target)")
                plot_tier_heatmap(f"{pre}_{stem}_heatmap.pdf", [row_label(r) for r in hm_rows],
                                  [t_label[j] for j in keep], [r[n_lead:] for r in hm_rows],
                                  decays, title=title)

            write_tier_outputs(
                "target_decay_tier",
                ["query_gene", "query_name", "orig_cluster", "orig_size"]
                + [f"best_match_decay{d}" for d in decays],
                tier_rows,
                lambda r: f"{r[1]}  ({r[0]}, cl {r[2]})" if r[1] else f"{r[0]}  (cl {r[2]})",
                f"{args.species}: target genes in best-matched modules across decay factors")

            # ---- 2g. COLLAPSED decay-tier matrix ----
            # Original modules linked through shared best matches are merged, as in the
            # collapsed analysis (2e), but across ALL decay runs at once so every row is one
            # fixed group of original modules: two original modules end up in one row if,
            # in any decay run, they (directly or through a chain) share a best match.
            # Per row: original set = union of its original modules; decay-k set = union of
            # the decay-k modules they were best-matched to. Cells use the same codes; NA =
            # target not in the original set. A target that is one of the row's query genes
            # is scored only on the modules linked through the row's other query genes (NA
            # if there are none) and written 'self:<code>' (diagonal line over that colour in the heatmap).
            parent = {}

            def find(x):
                parent.setdefault(x, x)
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            row_q = defaultdict(set)  # ("O", orig cluster) -> query genes (as given) linking it
            for r in pair_rows:
                if r[1] != orig_label or r[4] not in decay_labels:
                    continue
                o = ("O", r[2])
                find(o)
                row_q[o].add(r[0])
                if r[5] != "NA":
                    parent[find(o)] = find((r[4], r[5]))
            comps = defaultdict(lambda: {"O": set(), **{lb: set() for lb in decay_labels}, "q": set()})
            for node in list(parent):
                c = comps[find(node)]
                c[node[0]].add(node[1])
                c["q"] |= row_q.get(node, set())
            # every link (query gene, orig module, decay run, best match or "NA") per group
            for c in comps.values():
                c["links"] = []
            for r in pair_rows:
                if r[1] == orig_label and r[4] in decay_labels:
                    comps[find(("O", r[2]))]["links"].append((norm(r[0]), r[2], r[4], r[5]))
            key = lambda c: int(c) if c.isdigit() else c
            # rows in --genes order: by the earliest query gene of the group, then cluster id
            qpos = {qg: i for i, qg in enumerate(qnorm.values())}
            groups = sorted((c for c in comps.values() if c["O"]),
                            key=lambda c: (min((qpos.get(q, len(qpos)) for q in c["q"]),
                                               default=len(qpos)),
                                           min(key(x) for x in c["O"])))

            def group_sets(links):
                """(original set, [decay-1 set, decay-2 set, ...]) built from these links."""
                orig = set().union(*(runs[orig_label][0][ca]["genes"] for _, ca, _, _ in links))
                dec = [set().union(*(runs[lb][0][cb]["genes"] for _, _, l, cb in links
                                     if l == lb and cb != "NA")) for lb in decay_labels]
                return orig, dec

            c_rows = []
            for gi, c in enumerate(groups, 1):
                orig_ids = sorted(c["O"], key=key)
                orig_genes, members = group_sets(c["links"])
                # query genes in input order
                qs = [qg for qg in qnorm.values() if qg in c["q"]]
                qx = {norm(q) for q in qs}
                cells = []
                for t in target_cols:
                    if t in qx:
                        # a target that is one of the row's query genes is in its own best
                        # matches by construction, so score it only against the modules
                        # reached through the OTHER query genes of the group (as the
                        # non-collapsed table does); NA if it is the group's only query gene.
                        # Written as 'self:<code>' -> drawn with a diagonal line over that colour.
                        other = [lk for lk in c["links"] if lk[0] != t]
                        if not other:
                            cells.append("self:NA")
                            continue
                        o_genes, o_members = group_sets(other)
                        code = ("NA" if t not in o_genes
                                else tier_code({i for i, m in enumerate(o_members, 1) if t in m}))
                        cells.append(f"self:{code}")
                        continue
                    cells.append("NA" if t not in orig_genes
                                 else tier_code({i for i, m in enumerate(members, 1) if t in m}))
                c_rows.append(
                    [f"G{gi}", ",".join(qs), ",".join(q_names.get(q, "") or q for q in qs),
                     ";".join(orig_ids), len(orig_genes)]
                    + [";".join(sorted(c[lb], key=key)) or "NA" for lb in decay_labels]
                    + cells)
            write_tier_outputs(
                "collapsed_target_decay_tier",
                ["group", "query_genes", "query_names", "orig_clusters", "orig_size"]
                + [f"matched_clusters_decay{d}" for d in decays],
                c_rows,
                lambda r: f"{r[0]}: {r[2].replace(',', ', ')}  (cl {r[3].replace(';', ', ')})",
                f"{args.species} (collapsed best matches): target genes across decay factors")

    # ---- 2h. Cytoscape hub clusters across decay factors ----
    # A hub cluster (a gene + all its direct neighbours, e.g. C5H_defaultnode) is matched
    # across decay runs by its NAME only -- no best-match search. For each pair of decay
    # runs (A = lower decay) the genes are split into kept (in both), lost (in A only)
    # and gained (in B only). The hub gene itself (the gene whose name in --genes /
    # --targets / the Cytoscape 'enzyme' column matches the hub tag, ignoring case and
    # punctuation) is in every cluster by construction, so it is left out of the
    # hypergeometric p-value.
    hub_orig = ref_label or find_orig_label(labels)
    hub_decays = sorted((l for l in labels if l != hub_orig), key=decay_value)
    hubs = sorted({h for lab in hub_decays for h in node_clusters.get(lab, {})})
    if hubs:
        simple = lambda x: re.sub(r"[^0-9a-z]", "", x.lower())
        nm = lambda g: name_of.get(g, "")
        gid = lambda g: as_given.get(g, g)
        named_list = lambda gs: "; ".join(sorted(f"{nm(g)} ({gid(g)})" for g in gs if nm(g)))
        id_list = lambda gs: " ".join(sorted(gid(g) for g in gs))
        hub_decay_vals = [decay_value(l) for l in hub_decays]

        def hub_gene(hub, clusters):
            """Gene ID(s) of the hub: named like the hub tag and present in all its clusters."""
            tag = simple(re.sub(r"_defaultnode$", "", hub))
            common = set.intersection(*clusters) if clusters else set()
            hits = sorted(g for g in common if nm(g) and simple(nm(g)) == tag)
            if not hits:  # e.g. hub C5H, gene named "A3'H-C5'H": match one part of the name
                hits = sorted(g for g in common if nm(g)
                              and tag in {simple(x) for x in re.split(r"[-/,;|]", nm(g))})
            return hits

        # hub rows in --genes order (position of the hub gene), then --targets order,
        # then hubs whose gene was not identified, alphabetically
        hub_sets = {h: {l: node_clusters[l][h] for l in hub_decays if h in node_clusters.get(l, {})}
                    for h in hubs}
        hub_hg = {h: hub_gene(h, list(hub_sets[h].values())) for h in hubs}
        qpos = {g: i for i, g in enumerate(qnorm)}
        tpos = {g: i for i, g in enumerate(tnorm)}

        def hub_order(h):
            hg = hub_hg[h]
            if any(g in qpos for g in hg):
                return (0, min(qpos[g] for g in hg if g in qpos), h)
            if any(g in tpos for g in hg):
                return (1, min(tpos[g] for g in hg if g in tpos), h)
            return (2, 0, h)
        hubs.sort(key=hub_order)

        hub_rows, hub_gene_rows, hub_tier_rows = [], [], []
        for hub in hubs:
            sets = hub_sets[hub]
            present = list(sets)
            hg = hub_hg[hub]
            hgx = set(hg)
            # pairwise across decay runs
            for la, lb in itertools.combinations(present, 2):
                ga, gb = sets[la], sets[lb]
                st = overlap_stats(ga, gb)
                ri, ari = rand_indices(ga, gb, universe[(la, lb)])
                pval = overlap_pvalue(ga, gb, universe[(la, lb)], exclude=hgx or None)
                kept, lost, gained = ga & gb, ga - gb, gb - ga
                hub_rows.append([hub, ",".join(gid(g) for g in hg), la, decay_value(la), lb, decay_value(lb),
                                 len(ga), len(gb), st["intersection"], st["jaccard"], st["overlap_coef"],
                                 len(kept) / len(ga), len(kept) / len(gb), ri, ari, pval, None,
                                 len(kept), len(lost), len(gained),
                                 named_list(kept), named_list(lost), named_list(gained),
                                 id_list(kept), id_list(lost), id_list(gained)])
            # every gene in the hub's union: which decay runs contain it
            for g in sorted(set().union(*sets.values()), key=lambda g: (not nm(g), gid(g))):
                ranks = {i for i, l in enumerate(hub_decays, 1) if l in sets and g in sets[l]}
                hub_gene_rows.append([hub, gid(g), nm(g), int(g in qnorm), int(g in tnorm),
                                      int(g in hgx), tier_code(ranks)]
                                     + [(int(g in sets[l]) if l in sets else "NA") for l in hub_decays])
            # tier-matrix row (columns = targets, or query genes without --targets)
            hub_tier_rows.append([hub, ",".join(gid(g) for g in hg)]
                                 + [len(sets[l]) if l in sets else "NA" for l in hub_decays]
                                 + [hgx, sets])
        # BH over all hub comparisons
        for r, q in zip(hub_rows, bh_adjust([r[15] for r in hub_rows])):
            r[16] = q
        write_tsv(f"{pre}_hub_pairwise.tsv",
                  ["hub", "hub_gene", "run_A", "decay_A", "run_B", "decay_B", "size_A", "size_B",
                   "intersection", "jaccard", "overlap_coef", "frac_A_kept_in_B", "frac_B_in_A",
                   "rand_index", "adj_rand_index", "hypergeom_pval", "hypergeom_padj_BH",
                   "n_kept", "n_lost", "n_gained",
                   "kept_named", "lost_named", "gained_named",
                   "kept_genes", "lost_genes", "gained_genes"],
                  hub_rows)
        write_tsv(f"{pre}_hub_gene_tiers.tsv",
                  ["hub", "gene", "name", "is_query", "is_target", "is_hub_gene", "tier_code"]
                  + [f"in_decay{d}" for d in hub_decay_vals],
                  hub_gene_rows)

        # hub decay-tier matrix: rows = hubs, columns = target genes (or query genes);
        # cell = which decay runs' hub cluster contain the gene (TIER_CODES, ranks by
        # decay as in the other tier matrices); NA = in none of them; self = the hub gene.
        col_norm = list(tnorm) if targets else list(qnorm)
        col_given = tnorm if targets else qnorm
        what = "target" if targets else "query"
        col_lab = [name_of.get(g) or col_given[g] for g in col_norm]
        dup = {n for n in col_lab if col_lab.count(n) > 1}
        col_lab = [f"{n} ({col_given[g]})" if n in dup else n for n, g in zip(col_lab, col_norm)]
        n_lead = 2 + len(hub_decays)
        rows = []
        for r in hub_tier_rows:
            hgx, sets = r[-2], r[-1]
            cells = []
            for g in col_norm:
                ranks = {i for i, l in enumerate(hub_decays, 1) if l in sets and g in sets[l]}
                cells.append("self" if g in hgx else "NA" if not ranks else tier_code(ranks))
            rows.append(r[:n_lead] + cells)
        keep = [j for j in range(len(col_norm)) if any(r[n_lead + j] != "NA" for r in rows)]
        if args.sort_columns:
            rank = lambda v: v if isinstance(v, int) else (-1 if v == "NA" else -0.5)
            keep.sort(key=lambda j: tuple(rank(r[n_lead + j]) for r in rows), reverse=True)
        rows = [r[:n_lead] + [r[n_lead + j] for j in keep] for r in rows]
        print(f"  hub_decay_tier: kept {len(keep)}/{len(col_norm)} {what} columns "
              f"(dropped {what} genes in no hub cluster)")
        write_tsv(f"{pre}_hub_decay_tier_matrix.tsv",
                  ["hub", "hub_gene"] + [f"size_decay{d}" for d in hub_decay_vals]
                  + [col_lab[j] for j in keep], rows)
        plot_tier_heatmap(f"{pre}_hub_decay_tier_heatmap.pdf",
                          [r[0].replace("_defaultnode", "") for r in rows],
                          [col_lab[j] for j in keep], [r[n_lead:] for r in rows],
                          hub_decay_vals,
                          title=f"{args.species}: {what} genes in Cytoscape hub clusters across decay factors",
                          ylabel="Cytoscape hub", xlabel=f"{what} genes",
                          legend_title="gene in hub cluster of",
                          na_label="NA: in no hub cluster", hide_codes=(0,))

    # ---- 2b. per-comparison summary of the best-matched modules ----
    # Each unique (cluster_A -> best_cluster_B) pair counts once, even if several
    # query genes share that module. Modules with no counterpart in run B (the query
    # gene is in no module there) are excluded from the means and counted separately.
    if ref_label:
        comparisons = [(ref_label, lb) for lb in labels if lb != ref_label]
    else:
        comparisons = list(itertools.permutations(labels, 2))
    summary_rows = []
    for la, lb in comparisons:
        pairs = best_pairs.get((la, lb), {})
        vals = [pair_rows[i] for i in pairs.values() if i is not None]
        n_unmatched = sum(i is None for i in pairs.values())
        n_sig = sum(r[PADJ] < 0.05 for r in vals)
        summary_rows.append([
            la, lb, len({ca for ca, _ in pairs}), len({cb for _, cb in pairs if cb is not None}),
            len(vals), n_unmatched, universe[(la, lb)],
            mean([r[8] for r in vals]), mean([r[9] for r in vals]),
            mean([r[10] for r in vals]), mean([r[11] for r in vals]),
            n_sig, n_sig / len(vals) if vals else float("nan"),
        ])
    write_tsv(f"{pre}_comparison_summary.tsv",
              ["run_A", "run_B", "n_modules_A", "n_modules_B", "total_pairs", "n_unmatched", "gene_universe",
               "mean_jaccard", "mean_overlap_coef", "mean_rand_index", "mean_adj_rand_index",
               "n_sig_padj05", "frac_sig_padj05"],
              summary_rows)

    # ---- 2d. per-comparison summary of target-gene overlap ----
    # Same unique (cluster_A -> best_cluster_B) pairs as the comparison summary.
    # Means are over the pairs where each metric is defined (see 2c); the n_ columns
    # say how many pairs went into each mean.
    if targets:
        tsum_rows = []
        for la, lb in comparisons:
            pairs = best_pairs.get((la, lb), {})
            st = [target_stats[i] for i in pairs.values() if i is not None]
            tj = [s[3] for s in st if s[3] != "NA"]
            toc = [s[4] for s in st if s[4] != "NA"]
            tret = [s[5] for s in st if s[5] != "NA"]
            tsum_rows.append([
                la, lb, len(st),
                len(tj), mean(tj),
                len(toc), mean(toc),
                len(tret), mean(tret),
                mean([s[0] for s in st]), mean([s[1] for s in st]), mean([s[2] for s in st]),
            ])
        write_tsv(f"{pre}_target_comparison_summary.tsv",
                  ["run_A", "run_B", "total_pairs",
                   "n_pairs_any_targets", "mean_target_jaccard",
                   "n_pairs_both_have_targets", "mean_target_overlap_coef",
                   "n_pairs_A_has_targets", "mean_target_retention_A",
                   "mean_targets_A", "mean_targets_B", "mean_shared_targets"],
                  tsum_rows)

    # ---- 2e. COLLAPSED analysis: merge modules linked by best matches ----
    # Within each comparison, A and B modules connected through best-match links are
    # merged (see collapse_best_matches) into one A "super-module" (union of its A
    # modules) and one B super-module, and all statistics are recomputed on these.
    # The query genes that produced a group's links are in both sides by construction,
    # so they are excluded from the p-values and target-set statistics.
    c_pair_rows, c_target_rows, c_sum_rows, c_tsum_rows = [], [], [], []
    for la, lb in comparisons:
        groups, unmatched_a = collapse_best_matches(pair_rows, la, lb)
        mods_a, mods_b = runs[la][0], runs[lb][0]
        n_univ = universe[(la, lb)]
        comp_rows, comp_tstats = [], []
        for gi, (ca_list, cb_list, qgs) in enumerate(groups, 1):
            ga = set().union(*(mods_a[c]["genes"] for c in ca_list))
            gb = set().union(*(mods_b[c]["genes"] for c in cb_list))
            qx = {norm(q) for q in qgs}
            s = overlap_stats(ga, gb)
            ri, ari = rand_indices(ga, gb, n_univ)
            pval = overlap_pvalue(ga, gb, n_univ, exclude=qx)
            gid = f"G{gi}"
            comp_rows.append([la, lb, gid, ";".join(ca_list), ";".join(cb_list),
                              len(ca_list), len(cb_list), len(ga), len(gb),
                              s["intersection"], s["jaccard"], s["overlap_coef"], ri, ari,
                              pval, None, ",".join(qgs)])
            if targets:
                ta = (ga & tnorm.keys()) - qx
                tb = (gb & tnorm.keys()) - qx
                sh, un = ta & tb, ta | tb
                tj = len(sh) / len(un) if un else "NA"
                toc = len(sh) / min(len(ta), len(tb)) if ta and tb else "NA"
                tret = len(sh) / len(ta) if ta else "NA"
                comp_tstats.append((len(ta), len(tb), len(sh), tj, toc, tret))
                lst = lambda x: ",".join(sorted(tnorm[g] for g in x))
                c_target_rows.append([
                    la, lb, gid, ";".join(ca_list), ";".join(cb_list), len(ga), len(gb), ",".join(qgs),
                    len(ta), len(tb), len(sh), tj, toc, tret,
                    target_enrichment(ga, tnorm.keys(), run_genes[la], exclude=qx),
                    target_enrichment(gb, tnorm.keys(), run_genes[lb], exclude=qx),
                    lst(ta), lst(tb), lst(sh),
                ])
        # BH within this comparison
        for r, q in zip(comp_rows, bh_adjust([r[14] for r in comp_rows])):
            r[15] = q
        c_pair_rows.extend(comp_rows)

        n_sig = sum(r[15] < 0.05 for r in comp_rows)
        c_sum_rows.append([
            la, lb, len(comp_rows),
            sum(r[5] for r in comp_rows), sum(r[6] for r in comp_rows), len(unmatched_a), n_univ,
            mean([r[10] for r in comp_rows]), mean([r[11] for r in comp_rows]),
            mean([r[12] for r in comp_rows]), mean([r[13] for r in comp_rows]),
            n_sig, n_sig / len(comp_rows) if comp_rows else float("nan"),
        ])
        if targets:
            tj = [t[3] for t in comp_tstats if t[3] != "NA"]
            toc = [t[4] for t in comp_tstats if t[4] != "NA"]
            tret = [t[5] for t in comp_tstats if t[5] != "NA"]
            c_tsum_rows.append([
                la, lb, len(comp_tstats),
                len(tj), mean(tj), len(toc), mean(toc), len(tret), mean(tret),
                mean([t[0] for t in comp_tstats]), mean([t[1] for t in comp_tstats]),
                mean([t[2] for t in comp_tstats]),
            ])

    write_tsv(f"{pre}_collapsed_module_pairwise.tsv",
              ["run_A", "run_B", "group", "modules_A", "modules_B", "n_modules_A", "n_modules_B",
               "size_A", "size_B", "intersection", "jaccard", "overlap_coef",
               "rand_index", "adj_rand_index", "hypergeom_pval", "hypergeom_padj_BH", "query_genes"],
              c_pair_rows)
    write_tsv(f"{pre}_collapsed_comparison_summary.tsv",
              ["run_A", "run_B", "total_groups", "n_modules_A", "n_modules_B", "n_unmatched_A",
               "gene_universe", "mean_jaccard", "mean_overlap_coef", "mean_rand_index",
               "mean_adj_rand_index", "n_sig_padj05", "frac_sig_padj05"],
              c_sum_rows)
    if targets:
        write_tsv(f"{pre}_collapsed_target_overlap.tsv",
                  ["run_A", "run_B", "group", "modules_A", "modules_B", "size_A", "size_B", "query_genes",
                   "n_targets_A", "n_targets_B", "n_shared_targets",
                   "target_jaccard", "target_overlap_coef", "target_retention_A",
                   "target_enrich_pval_A", "target_enrich_pval_B",
                   "targets_A", "targets_B", "shared_targets"],
                  c_target_rows)
        write_tsv(f"{pre}_collapsed_target_comparison_summary.tsv",
                  ["run_A", "run_B", "total_groups",
                   "n_groups_any_targets", "mean_target_jaccard",
                   "n_groups_both_have_targets", "mean_target_overlap_coef",
                   "n_groups_A_has_targets", "mean_target_retention_A",
                   "mean_targets_A", "mean_targets_B", "mean_shared_targets"],
                  c_tsum_rows)

    # ---- 3. neighborhood overlap: union of all modules containing gene X ----
    neigh_rows = []
    for qn, qg in qnorm.items():
        hoods = {}
        for lab in labels:
            mods, idx = runs[lab]
            hoods[lab] = set().union(*(mods[c]["genes"] for c in idx.get(qn, []))) if idx.get(qn) else set()
        for la, lb in itertools.combinations(labels, 2):
            a, b = hoods[la], hoods[lb]
            s = overlap_stats(a, b)
            neigh_rows.append([qg, la, len(a), lb, len(b), s["intersection"], s["jaccard"], s["overlap_coef"]])
    write_tsv(f"{pre}_neighborhood_pairwise.tsv",
              ["query_gene", "run_A", "neighborhood_size_A", "run_B", "neighborhood_size_B",
               "intersection", "jaccard", "overlap_coef"],
              neigh_rows)

    # ---- 4. do query genes stay together? pairs sharing a module, per run ----
    co_rows = []
    qlist = list(qnorm)
    for g1, g2 in itertools.combinations(qlist, 2):
        row = [qnorm[g1], qnorm[g2]]
        for lab in labels:
            _, idx = runs[lab]
            shared = set(idx.get(g1, [])) & set(idx.get(g2, []))
            row.append(len(shared))
        co_rows.append(row)
    write_tsv(f"{pre}_query_comodule.tsv",
              ["gene_1", "gene_2"] + [f"n_shared_modules:{l}" for l in labels], co_rows)

    # ---- brief console summary ----
    print("\nBest-matched module summary (run_A -> run_B):")
    for r in summary_rows:
        print(f"  {r[0]:28s} -> {r[1]:28s}  J = {r[7]:.3f}  OC = {r[8]:.3f}  RI = {r[9]:.4f}  "
              f"ARI = {r[10]:.3f}  sig(BH<0.05) = {r[11]}/{r[4]}  (unmatched = {r[5]})")

    print("\nMean neighborhood Jaccard per run pair (over query genes present in both):")
    by_pair = defaultdict(list)
    for r in neigh_rows:
        if r[2] and r[4]:
            by_pair[(r[1], r[3])].append(r[6])
    for (la, lb), v in by_pair.items():
        print(f"  {la:28s} vs {lb:28s}  mean J = {sum(v)/len(v):.3f}  (n genes = {len(v)})")


if __name__ == "__main__":
    main()
