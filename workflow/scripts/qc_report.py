#!/usr/bin/env python3
"""Compile one sample's read and assembly QC results into a self-contained,
interactive HTML report (plotly.js is embedded, so the file works offline).

Inputs are the outputs of the pipeline's read_qc, quast, busco (compleasm),
merqury, contig_lengths and tool_version rules; the page layout lives in the Jinja2 template passed with
--template. Plot colors are not set here: each trace names a CSS color role in
its `meta`, and the page resolves those roles for light or dark mode.
"""
import argparse
import csv
import datetime
import html
import json
import math
import os
import re
import sys

import jinja2
import plotly
from markupsafe import Markup
import plotly.graph_objects as go
from plotly.offline import get_plotlyjs

FONT = "system-ui, -apple-system, 'Segoe UI', sans-serif"
SERIES = ["--series-1", "--series-2", "--series-3", "--series-4", "--series-5"]

# compleasm summary categories, in display order
BUSCO_CATEGORIES = [
    ("S", "Single-copy"),
    ("D", "Duplicated"),
    ("F", "Fragmented"),
    ("I", "Incomplete"),
    ("M", "Missing"),
]

ASSEMBLIES = [("pri", "Primary"), ("hap1", "Hap 1"), ("hap2", "Hap 2")]

# tools listed in the report, keyed by version file name: (name, used for, DOI)
TOOLS = {
    "seqkit": ("SeqKit", "Read QC, contig lengths", "10.1002/imt2.191"),
    "samtools": ("SAMtools", "BAM to FASTQ conversion", "10.1093/gigascience/giab008"),
    "hifiasm": ("hifiasm", "Genome assembly", "10.1038/s41592-020-01056-5"),
    "quast": ("QUAST", "Contiguity statistics", "10.1093/bioinformatics/btt086"),
    "compleasm": ("compleasm", "BUSCO gene completeness", "10.1093/bioinformatics/btad595"),
    "merqury": ("Merqury", "k-mer QV, completeness and spectra", "10.1186/s13059-020-02134-9"),
}

# merqury spectra-cn categories, in stacking order (read-only at the bottom)
COPY_LABELS = {"read-only": "Read-only", "1": "1 copy", "2": "2 copies",
               "3": "3 copies", "4": "4 copies", ">4": ">4 copies"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--platform", choices=["hifi", "ont"], required=True)
    p.add_argument("--read-format", choices=["bam", "fastq"], required=True)
    p.add_argument("--read-files", nargs="+", required=True, help="Input read files, as given in the config")
    p.add_argument("--hic-reads", nargs=2, metavar=("R1", "R2"), help="Hi-C read files, if used")
    p.add_argument("--ultralong-reads", help="Ultra-long ONT read file, if used")
    p.add_argument("--kmer-size", type=int, required=True, help="k used for the meryl read database")
    p.add_argument("--read-stats", required=True)
    p.add_argument("--read-length-hist", required=True)
    p.add_argument("--read-quality-hist", required=True)
    p.add_argument("--quast-primary", required=True, help="QUAST report.tsv")
    p.add_argument("--quast-hap1", required=True, help="QUAST report.tsv")
    p.add_argument("--quast-hap2", required=True, help="QUAST report.tsv")
    p.add_argument("--compleasm", required=True, help="compleasm summary.txt")
    p.add_argument("--merqury-qv", required=True)
    p.add_argument("--merqury-completeness", required=True)
    p.add_argument("--merqury-spectra-cn", required=True)
    p.add_argument("--merqury-asm-only", required=True)
    p.add_argument("--contig-lengths-primary", required=True, help="seqkit fx2tab -n -i -l output")
    p.add_argument("--contig-lengths-hap1", required=True)
    p.add_argument("--contig-lengths-hap2", required=True)
    p.add_argument("--versions", nargs="+", required=True, help="Tool version files (<tool>.txt)")
    p.add_argument("--template", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()
    args.num_read_files = len(args.read_files)
    args.hic = args.hic_reads is not None
    args.ultralong = args.ultralong_reads is not None
    return args


# ---------------------------------------------------------------- formatting

def fmt_int(n):
    return f"{int(n):,}"


def fmt_bp(n):
    """Base pairs with an SI unit, e.g. 92223151 -> '92.2 Mb'."""
    n = float(n)
    for div, unit in ((1e9, "Gb"), (1e6, "Mb"), (1e3, "kb")):
        if abs(n) >= div:
            return f"{n / div:,.{2 if div == 1e9 else 1}f} {unit}"
    return f"{n:,.0f} bp"


def fmt_number_str(value):
    """Add thousands separators to a numeric string, keeping its decimals."""
    try:
        float(value)
    except ValueError:
        return value
    if re.fullmatch(r"-?\d+", value):
        return fmt_int(value)
    whole, _, frac = value.partition(".")
    if re.fullmatch(r"-?\d+", whole) and frac.isdigit():
        return f"{fmt_int(whole)}.{frac}"
    return value


def fmt_sci_html(x):
    """4.34741e-07 -> '4.35 × 10<sup>−7</sup>' (as markup)."""
    if x == 0:
        return "0"
    exp = math.floor(math.log10(abs(x)))
    mant = x / 10 ** exp
    return f"{mant:.2f} × 10<sup>{'−' if exp < 0 else ''}{abs(exp)}</sup>"


def safe_json(obj):
    """JSON for embedding in a <script> tag (cannot close the tag early)."""
    return json.dumps(obj, cls=plotly.utils.PlotlyJSONEncoder, separators=(",", ":")).replace("</", "<\\/")


# ---------------------------------------------------------------- parsers

def read_two_col_tsv(path, header=True):
    with open(path) as f:
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    return rows[1:] if header else rows


def load_read_stats(path):
    return {metric: value for metric, value in read_two_col_tsv(path)}


def load_hist(path):
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        start_col, end_col = reader.fieldnames[0], reader.fieldnames[1]
        return [{"start": float(r[start_col]), "end": float(r[end_col]),
                 "reads": int(r["num_reads"]), "bases": int(r["num_bases"])} for r in reader]


def load_quast(path):
    rows = read_two_col_tsv(path, header=False)
    return [(metric, value) for metric, value in rows if metric != "Assembly"]


def load_compleasm(path):
    lineage, total, cats = None, None, {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("## lineage:"):
                lineage = line.split(":", 1)[1].strip()
                continue
            m = re.fullmatch(r"([SDFIM]):([\d.]+)%,\s*(\d+)", line)
            if m:
                cats[m.group(1)] = (float(m.group(2)), int(m.group(3)))
            elif line.startswith("N:"):
                total = int(line[2:])
    if lineage is None or total is None or set(cats) != {c for c, _ in BUSCO_CATEGORIES}:
        sys.exit(f"ERROR: could not parse compleasm summary {path}")
    return lineage, total, cats


def load_merqury_qv(path):
    # columns: assembly, assembly-only k-mers, total assembly k-mers, QV, error rate
    asm, asm_only, total, qv, err = read_two_col_tsv(path, header=False)[0]
    return {"assembly": asm, "asm_only": int(asm_only), "total": int(total),
            "qv": float(qv), "error_rate": float(err)}


def load_merqury_completeness(path):
    # columns: assembly, k-mer set, solid k-mers found in assembly, total solid read k-mers, completeness %
    asm, kset, found, total, pct = read_two_col_tsv(path, header=False)[0]
    return {"found": int(found), "total": int(total), "pct": float(pct)}


def load_spectra(path):
    counts = {}
    for cat, mult, count in read_two_col_tsv(path):
        counts.setdefault(cat, {})[int(mult)] = int(count)
    return counts


def load_asm_only(path):
    # copy number (1, 2, ...) -> number of assembly-only k-mers (multiplicity 0)
    return {cat: int(count) for cat, _, count in read_two_col_tsv(path, header=False)}


def load_contig_lengths(path):
    with open(path) as f:
        return [int(line.rstrip("\n\t").split("\t")[-1]) for line in f if line.strip()]


def load_versions(paths):
    """Tool version files (<tool>.txt) -> rows for the tools table."""
    rows = []
    for path in paths:
        tool = os.path.basename(path).rsplit(".", 1)[0]
        with open(path) as f:
            text = f.read().strip()
        if tool == "merqury":
            # lines of "<package> <version>" for merqury and the meryl it runs
            pkgs = dict(line.split(None, 1) for line in text.splitlines() if len(line.split()) == 2)
            version = pkgs.get("merqury", "unknown") + (f" (meryl {pkgs['meryl']})" if "meryl" in pkgs else "")
        else:
            m = re.search(r"v?(\d+(?:\.\d+)+\S*)", text)
            version = m.group(1) if m else (text or "unknown")
        name, used_for, doi = TOOLS.get(tool, (tool, "", None))
        rows.append(dict(name=name, version=version, used_for=used_for, doi=doi))
    return rows


# ---------------------------------------------------------------- plots

def base_layout(xtitle, ytitle, height=320, hovermode="x"):
    axis = dict(showline=True, linewidth=1, ticks="outside", ticklen=4, zeroline=False,
                showspikes=True, spikemode="across", spikethickness=1, spikedash="solid",
                spikesnap="data")
    return dict(
        template="none", height=height, autosize=True, hovermode=hovermode,
        margin=dict(l=60, r=16, t=48, b=48), font=dict(family=FONT, size=12),
        showlegend=False, uirevision="keep",
        xaxis=dict(axis, title=dict(text=xtitle), showgrid=False),
        yaxis=dict(axis, title=dict(text=ytitle), showgrid=True, gridwidth=1,
                   rangemode="tozero", tickformat="~s", showspikes=False),
    )


def marker_line(x, label, inside=False):
    """A hairline reference marker at x, labelled at the top of the plot (above it, or just inside)."""
    shape = dict(type="line", xref="x", yref="paper", x0=x, x1=x, y0=0, y1=1, line=dict(width=1))
    note = dict(xref="x", yref="paper", x=x, y=1, text=label, showarrow=False,
                xanchor="left", yanchor="top" if inside else "bottom", xshift=4, font=dict(size=11))
    return shape, note


def histogram_figure(bins, width, scale, unit_label, xtitle, marker, x_range):
    """Read-count / base-count step histogram (two traces; the page toggles between them)."""
    # points at bin centers + 'hvh' steps put the step edges on the bin edges, and hover
    # snaps to the bin under the pointer; a trailing empty bin brings the line back to 0
    bins = bins + [{"start": bins[-1]["end"], "end": bins[-1]["end"] + width, "reads": 0, "bases": 0}]
    x = [(b["start"] + b["end"]) / 2 / scale for b in bins]
    custom = [[f"{b['start'] / scale:g}–{b['end'] / scale:g} {unit_label}", fmt_int(b["reads"]), fmt_bp(b["bases"])]
              for b in bins]
    common = dict(type="scatter", x=x, mode="lines", line=dict(width=2, shape="hvh"),
                  fill="tozeroy", customdata=custom, meta=dict(color="--series-1", fillAlpha=0.1))
    traces = [
        dict(common, name="Reads", y=[b["reads"] for b in bins],
             hovertemplate="<b>%{customdata[1]} reads</b><br>%{customdata[0]} · %{customdata[2]}<extra></extra>"),
        dict(common, name="Bases", y=[b["bases"] for b in bins], visible=False,
             hovertemplate="<b>%{customdata[2]}</b><br>%{customdata[0]} · %{customdata[1]} reads<extra></extra>"),
    ]
    layout = base_layout(xtitle, "Reads")
    layout["xaxis"]["range"] = x_range
    shape, note = marker
    layout["shapes"], layout["annotations"] = [shape], [note]
    return go.Figure(data=traces, layout=layout)


NICE_LENGTH_BINS = [100, 200, 250, 500, 1000, 2000, 2500, 5000, 10000, 20000, 25000, 50000, 100000]


def length_view(bins, max_bins=150):
    """Coarsen the read length histogram for display.

    Returns (bins, x_max): bins merged to the smallest 'nice' width giving at most
    max_bins bins up to x_max, the length covering 99.9% of reads (the initial view,
    so a few very long reads don't squash the plot).
    """
    total, cum, x_max = sum(b["reads"] for b in bins), 0, bins[-1]["end"]
    for b in bins:
        cum += b["reads"]
        if cum >= 0.999 * total:
            x_max = b["end"]
            break
    w0 = int(bins[0]["end"] - bins[0]["start"])
    widths = [w for w in NICE_LENGTH_BINS if w >= w0 and w % w0 == 0] or [w0]
    width = next((w for w in widths if x_max / w <= max_bins), widths[-1])
    factor = width // w0
    merged = []
    for i in range(0, len(bins), factor):
        group = bins[i:i + factor]
        merged.append({"start": float(i * w0), "end": float(i * w0 + width),
                       "reads": sum(b["reads"] for b in group), "bases": sum(b["bases"] for b in group)})
    return merged, x_max


def length_figure(bins, x_max, stats):
    width = bins[0]["end"] - bins[0]["start"]
    n50 = float(stats["read_N50"])
    return histogram_figure(bins, width, 1000, "kb", "Read length (kb)",
                            marker_line(n50 / 1000, f"N50 {fmt_bp(n50)}"),
                            [0, x_max * 1.05 / 1000])


def quality_figure(bins, stats):
    width = bins[0]["end"] - bins[0]["start"]
    nonzero = [b for b in bins if b["reads"]]
    med = float(stats["median_read_quality"])
    return histogram_figure(bins, width, 1, "Q", "Mean read quality (Phred)",
                            marker_line(med, f"median Q{med:.1f}"),
                            [max(0, nonzero[0]["start"] - 2), nonzero[-1]["end"] + 2])


def spectra_axis_limits(spectra, asm_only):
    """Initial view, following merqury's plot_spectra_cn.R defaults."""
    peak = (0, None)
    for cat, counts in spectra.items():
        if cat in ("read-only", "read-total"):
            continue
        for mult, count in counts.items():
            if mult > 3 and count > peak[0]:
                peak = (count, mult)
    if peak[1] is None:
        return None, None
    y_max = max(peak[0] * 1.1, sum(asm_only.values()) * 1.1)
    return peak[1] * 2.5, y_max


def spectra_figures(spectra, asm_only, x_max, y_max, data_limit):
    cats = list(spectra)
    colors, slot = {}, 0
    for cat in cats:
        if cat == "read-only":
            colors[cat] = "--deemph"
        else:
            colors[cat] = SERIES[slot] if slot < len(SERIES) else "--deemph"
            slot += 1
    mults = list(range(1, data_limit + 1))
    figs = {}
    for mode in ("stacked", "filled", "line"):
        traces = []
        for cat in cats:
            label = COPY_LABELS.get(cat, cat)
            trace = dict(type="scatter", name=label, legendgroup=cat, x=mults,
                         y=[spectra[cat].get(m, 0) for m in mults], mode="lines",
                         line=dict(width=2 if mode != "stacked" else 1),
                         hovertemplate=f"<b>%{{y:,}}</b> {html.escape(label)}<extra></extra>",
                         meta=dict(color=colors[cat]))
            if mode == "stacked":
                trace["stackgroup"] = "spectra"
                trace["meta"]["fillAlpha"] = 0.75
            elif mode == "filled":
                trace["fill"] = "tozeroy"
                trace["meta"]["fillAlpha"] = 0.2
            traces.append(trace)
        # k-mers found only in the assembly (not in the reads), drawn at multiplicity 0
        for cat, count in asm_only.items():
            if count and cat in colors:
                label = COPY_LABELS.get(cat, cat)
                traces.append(dict(type="bar", x=[0], y=[count], width=1.6, legendgroup=cat,
                                   name=label, showlegend=False, meta=dict(color=colors[cat]),
                                   hovertemplate=f"<b>%{{y:,}}</b> assembly-only k-mers ({html.escape(label)})<extra></extra>"))
        layout = base_layout("k-mer multiplicity", "Count", height=380, hovermode="x unified")
        layout.update(showlegend=True, barmode="stack",
                      legend=dict(orientation="h", x=0, y=1.02, xanchor="left", yanchor="bottom"))
        layout["margin"]["t"] = 64
        layout["yaxis"]["rangemode"] = "normal"
        if x_max:
            layout["xaxis"]["range"] = [-1, x_max]
            layout["yaxis"]["range"] = [0, y_max]
        figs[mode] = go.Figure(data=traces, layout=layout)
    return figs


def nx_values(lengths, grid):
    """Nx (contig length at which contigs this long or longer cover x% of the assembly) at each x in grid."""
    lengths = sorted(lengths, reverse=True)
    total = sum(lengths)
    ys, idx, cum = [], 0, 0
    for x in grid:
        target = x / 100 * total
        while idx < len(lengths) - 1 and cum + lengths[idx] < target:
            cum += lengths[idx]
            idx += 1
        ys.append(lengths[idx])
    return ys


def nx_figure(contig_lengths):
    """Nx curves of the three assemblies on a shared 0.1% grid (so the hover lines up across them)."""
    grid = [i / 10 for i in range(1001)]
    longest = max(max(lengths) for lengths in contig_lengths.values() if lengths)
    scale, unit = (1e6, "Mb") if longest >= 1e6 else (1e3, "kb")
    traces = []
    for (key, label), color in zip(ASSEMBLIES, SERIES):
        if not contig_lengths[key]:
            continue
        ys = nx_values(contig_lengths[key], grid)
        traces.append(dict(type="scatter", name=label, x=grid, y=[y / scale for y in ys], mode="lines",
                           line=dict(width=2, shape="hv"), customdata=[fmt_bp(y) for y in ys],
                           hovertemplate=f"<b>%{{customdata}}</b> {html.escape(label)}<extra></extra>",
                           meta=dict(color=color)))
    layout = base_layout("Nx (% of assembly size)", f"Contig length ({unit})", hovermode="x unified")
    layout.update(showlegend=True, legend=dict(orientation="h", x=0, y=1.02, xanchor="left", yanchor="bottom"))
    layout["margin"]["t"] = 64
    layout["xaxis"].update(range=[0, 100], dtick=10)
    layout["yaxis"]["tickformat"] = "~g"
    shape, note = marker_line(50, "N50", inside=True)
    layout["shapes"], layout["annotations"] = [shape], [note]
    return go.Figure(data=traces, layout=layout)


def to_spec(fig):
    return safe_json(fig.to_plotly_json())


# ---------------------------------------------------------------- workflow diagram

def workflow_svg(args, lineage):
    """Left-to-right diagram of the steps run for this sample."""
    cols = {1: (0, 130), 2: (168, 132), 3: (338, 126), 4: (502, 100), 5: (640, 140)}
    top, node_h = 30, 44
    headers = {1: "Input", 2: "Preprocessing", 3: "Assembly & read QC", 4: "Assemblies", 5: "Assembly QC"}
    platform = "HiFi" if args.platform == "hifi" else "ONT"
    nodes = {}

    def node(key, col, cy, title, sub="", href=None):
        nodes[key] = dict(col=col, cy=cy + top, title=title, sub=sub, href=href)

    plural = "s" if args.num_read_files != 1 else ""
    node("reads", 1, 150, f"{platform} reads", f"{args.num_read_files} {args.read_format.upper()} file{plural}")
    extra_inputs = []
    if args.hic:
        extra_inputs.append(("hic", "Hi-C reads", "R1 + R2"))
    if args.ultralong:
        extra_inputs.append(("ul", "Ultra-long ONT", "--ul"))
    for (key, title, sub), cy in zip(extra_inputs, (20, 70)):
        node(key, 1, cy, title, sub)
    if args.read_format == "bam":
        node("prep", 2, 150, "samtools fastq", "BAM → FASTQ, merge")
    else:
        node("prep", 2, 150, "Merge FASTQ", "combine read files")
    mode = [platform] + (["Hi-C"] if args.hic else []) + (["UL"] if args.ultralong else [])
    node("hifiasm", 3, 70, "hifiasm", " + ".join(mode) + " mode")
    node("seqkit", 3, 150, "seqkit", "read QC", href="#reads")
    node("meryl", 3, 210, "meryl", f"read k-mers (k={args.kmer_size})")
    node("hap1", 4, 20, "Hap 1", "hap1.p_ctg", href="#quast")
    node("hap2", 4, 70, "Hap 2", "hap2.p_ctg", href="#quast")
    node("pri", 4, 120, "Primary", "p_ctg", href="#quast")
    node("quast", 5, 45, "QUAST", "contiguity", href="#quast")
    node("compleasm", 5, 120, "compleasm", lineage, href="#busco")
    node("merqury", 5, 210, "Merqury", "QV, completeness", href="#merqury")

    edges = [("reads", "prep"), ("prep", "hifiasm"), ("prep", "seqkit"), ("prep", "meryl"),
             ("hifiasm", "hap1"), ("hifiasm", "hap2"), ("hifiasm", "pri"),
             ("hap1", "quast"), ("hap2", "quast"), ("pri", "quast"),
             ("pri", "compleasm"), ("pri", "merqury"), ("meryl", "merqury")]
    edges += [(key, "hifiasm") for key, _, _ in extra_inputs]

    width = cols[5][0] + cols[5][1]
    height = top + 210 + node_h // 2 + 6
    out = [f'<svg class="wf" viewBox="0 0 {width} {height}" role="img" '
           f'aria-label="Workflow diagram of the pipeline steps run for this sample">',
           '<defs><marker id="wf-arrow" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="7" '
           'markerHeight="7" orient="auto-start-reverse"><path class="wf-arrow" d="M0,0 L8,4 L0,8 z"/></marker></defs>']
    for col, text in headers.items():
        x, w = cols[col]
        out.append(f'<text class="wf-head" x="{x + w / 2}" y="12" text-anchor="middle">{html.escape(text)}</text>')
    for src, dst in edges:
        s, d = nodes[src], nodes[dst]
        x1 = cols[s["col"]][0] + cols[s["col"]][1]
        x2 = cols[d["col"]][0] - 2
        y1, y2 = s["cy"], d["cy"]
        dx = (x2 - x1) / 2
        out.append(f'<path class="wf-edge" d="M{x1},{y1} C{x1 + dx},{y1} {x2 - dx},{y2} {x2},{y2}" marker-end="url(#wf-arrow)"/>')
    for n in nodes.values():
        x, w = cols[n["col"]]
        y = n["cy"] - node_h / 2
        parts = [f'<rect x="{x}" y="{y}" width="{w}" height="{node_h}" rx="6"/>']
        if n["sub"]:
            parts.append(f'<text class="wf-title" x="{x + w / 2}" y="{n["cy"] - 4}" text-anchor="middle">{html.escape(n["title"])}</text>')
            parts.append(f'<text class="wf-sub" x="{x + w / 2}" y="{n["cy"] + 13}" text-anchor="middle">{html.escape(n["sub"])}</text>')
        else:
            parts.append(f'<text class="wf-title" x="{x + w / 2}" y="{n["cy"] + 4}" text-anchor="middle">{html.escape(n["title"])}</text>')
        group = f'<g class="wf-node{" wf-link" if n["href"] else ""}">{"".join(parts)}</g>'
        if n["href"]:
            group = f'<a href="{n["href"]}">{group}</a>'
        out.append(group)
    out.append("</svg>")
    return "\n".join(out)


# ---------------------------------------------------------------- main

def main():
    args = parse_args()

    stats = load_read_stats(args.read_stats)
    len_bins, len_xmax = length_view(load_hist(args.read_length_hist))
    qual_bins = load_hist(args.read_quality_hist)
    quast = {"pri": load_quast(args.quast_primary),
             "hap1": load_quast(args.quast_hap1),
             "hap2": load_quast(args.quast_hap2)}
    lineage, busco_total, busco = load_compleasm(args.compleasm)
    qv = load_merqury_qv(args.merqury_qv)
    completeness = load_merqury_completeness(args.merqury_completeness)
    spectra = load_spectra(args.merqury_spectra_cn)
    asm_only = load_asm_only(args.merqury_asm_only)
    contig_lengths = {"pri": load_contig_lengths(args.contig_lengths_primary),
                      "hap1": load_contig_lengths(args.contig_lengths_hap1),
                      "hap2": load_contig_lengths(args.contig_lengths_hap2)}
    tools = load_versions(args.versions)

    # Per-assembly headline numbers from QUAST (size and contig count over all contigs)
    def quast_value(key, *metrics):
        rows = dict(quast[key])
        return next((rows[m] for m in metrics if m in rows), None)
    asm = {key: dict(size=int(quast_value(key, "Total length (>= 0 bp)", "Total length")),
                     contigs=int(quast_value(key, "# contigs (>= 0 bp)", "# contigs")),
                     n50=int(quast_value(key, "N50"))) for key, _ in ASSEMBLIES}

    # Estimated coverage: total read bases / primary assembly size
    asm_size = asm["pri"]["size"]
    total_bases = int(stats["total_bases"])
    coverage = total_bases / asm_size if asm_size else float("nan")

    read_tiles = [
        ("Total bases", fmt_bp(total_bases)),
        ("Read N50", fmt_bp(stats["read_N50"])),
        ("Mean length", fmt_bp(float(stats["mean_read_length"]))),
        ("Median length", fmt_bp(float(stats["median_read_length"]))),
        ("Longest read", fmt_bp(stats["max_read_length"])),
        ("Median read Q", f"Q{float(stats['median_read_quality']):.1f}"),
        ("Reads ≥ Q20", f"{float(stats['pct_reads_Q20']):.1f}%"),
        ("GC content", f"{float(stats['gc_pct']):.1f}%"),
    ]

    def hist_table(bins, scale, unit):
        return [(f"{b['start'] / scale:g}–{b['end'] / scale:g} {unit}", fmt_int(b["reads"]), fmt_bp(b["bases"]))
                for b in bins if b["reads"]]

    busco_parts = [dict(code=code, name=name, pct=busco[code][0], count=busco[code][1],
                        color=SERIES[i], slot=i + 1) for i, (code, name) in enumerate(BUSCO_CATEGORIES)]
    complete_pct = busco["S"][0] + busco["D"][0]

    def haps(field, fmt):
        return f"Hap 1: {fmt(asm['hap1'][field])} · Hap 2: {fmt(asm['hap2'][field])}"
    highlights = [
        ("Assembly size", fmt_bp(asm["pri"]["size"]), haps("size", fmt_bp)),
        ("Contigs", fmt_int(asm["pri"]["contigs"]), haps("contigs", fmt_int)),
        ("Contig N50", fmt_bp(asm["pri"]["n50"]), haps("n50", fmt_bp)),
        ("BUSCO single-copy", f"{busco['S'][0]:.2f}%", f"Complete (S + D): {complete_pct:.2f}% · {lineage}"),
        ("Est. coverage", f"{coverage:.1f}×", f"{fmt_bp(total_bases)} of reads"),
    ]

    # Input read files as given in the config, plus the absolute path when that was relative
    def file_entry(path):
        return (path, None if os.path.isabs(path) else os.path.abspath(path))
    platform_name = "HiFi" if args.platform == "hifi" else "ONT"
    input_files = [(f"{platform_name} reads ({args.read_format.upper()})", [file_entry(f) for f in args.read_files])]
    if args.hic:
        input_files.append(("Hi-C reads (R1, R2)", [file_entry(f) for f in args.hic_reads]))
    if args.ultralong:
        input_files.append(("Ultra-long ONT reads", [file_entry(args.ultralong_reads)]))
    any_relative = any(abs_path for _, files in input_files for _, abs_path in files)

    # Nx table view: N10..N90 for each assembly
    nx_points = list(range(10, 100, 10))
    nx_cols = {key: nx_values(contig_lengths[key], nx_points) if contig_lengths[key] else ["–"] * len(nx_points)
               for key, _ in ASSEMBLIES}
    nx_table = [(f"N{x}", [fmt_bp(nx_cols[key][i]) if contig_lengths[key] else "–" for key, _ in ASSEMBLIES])
                for i, x in enumerate(nx_points)]

    x_max, y_max = spectra_axis_limits(spectra, asm_only)
    max_mult = max(max(c) for c in spectra.values())
    data_limit = min(max_mult, max(int(x_max * 5), 200)) if x_max else min(max_mult, 1000)
    spectra_figs = spectra_figures(spectra, asm_only, x_max, y_max, data_limit)
    omitted = sum(count for counts in spectra.values() for m, count in counts.items() if m > data_limit)
    table_limit = int(math.ceil(x_max)) if x_max else min(data_limit, 200)
    spectra_cols = [COPY_LABELS.get(c, c) for c in spectra]
    spectra_rows = [("0 (assembly-only)", ["–" if c == "read-only" else fmt_int(asm_only.get(c, 0)) for c in spectra])]
    spectra_rows += [(str(m), [fmt_int(spectra[c].get(m, 0)) for c in spectra]) for m in range(1, table_limit + 1)]

    specs = {
        "read_len": to_spec(length_figure(len_bins, len_xmax, stats)),
        "read_qual": to_spec(quality_figure(qual_bins, stats)),
        "nx": to_spec(nx_figure(contig_lengths)),
    }
    specs.update({f"spectra_{mode}": to_spec(fig) for mode, fig in spectra_figs.items()})

    env = jinja2.Environment(autoescape=True, undefined=jinja2.StrictUndefined,
                             loader=jinja2.FileSystemLoader(args.template.rsplit("/", 1)[0] or "."))
    template = env.get_template(args.template.rsplit("/", 1)[-1])
    page = template.render(
        sample=args.sample,
        generated=datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
        plotly_js=Markup(get_plotlyjs()),
        specs={k: Markup(v) for k, v in specs.items()},
        workflow_svg=Markup(workflow_svg(args, lineage)),
        sample_info=[
            ("Read type", "PacBio HiFi" if args.platform == "hifi" else "Oxford Nanopore"),
            ("Input format", f"{args.read_format.upper()} ({args.num_read_files} file{'s' if args.num_read_files != 1 else ''})"),
            ("Hi-C phasing", "yes" if args.hic else "no"),
            ("Ultra-long reads", "yes" if args.ultralong else "no"),
            ("BUSCO lineage", lineage),
        ],
        input_files=input_files,
        any_relative=any_relative,
        nx_table=nx_table,
        highlights=highlights,
        tools=tools,
        num_reads=fmt_int(stats["num_reads"]),
        coverage=f"{coverage:.1f}×",
        asm_size=fmt_bp(asm_size),
        read_tiles=read_tiles,
        len_table=hist_table(len_bins, 1000, "kb"),
        qual_table=hist_table(qual_bins, 1, "Q"),
        quast_tabs=[("pri", "Primary"), ("hap1", "Hap 1"), ("hap2", "Hap 2")],
        quast={k: [(m, fmt_number_str(v)) for m, v in rows] for k, rows in quast.items()},
        lineage=lineage,
        busco_total=fmt_int(busco_total),
        busco_parts=busco_parts,
        complete_pct=f"{complete_pct:.2f}%",
        qv=qv, qv_text="∞" if math.isinf(qv["qv"]) else f"{qv['qv']:.1f}",
        error_html=Markup(fmt_sci_html(qv["error_rate"])),
        error_per=fmt_bp(1 / qv["error_rate"]) if qv["error_rate"] > 0 else None,
        asm_only_kmers=fmt_int(qv["asm_only"]), asm_kmers=fmt_int(qv["total"]),
        completeness=completeness,
        completeness_found=fmt_int(completeness["found"]),
        completeness_total=fmt_int(completeness["total"]),
        kmer_size=args.kmer_size,
        spectra_cols=spectra_cols,
        spectra_rows=spectra_rows,
        spectra_data_limit=fmt_int(data_limit),
        spectra_omitted=fmt_int(omitted) if omitted else None,
    )
    with open(args.output, "w") as out:
        out.write(page)
    print(f"Wrote QC report for {args.sample} to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
