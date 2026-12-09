#!/usr/bin/env python3
"""Summarize input read QC from a per-read table on stdin.

Expects the output of `seqkit fx2tab -n -i -l -q -g -H` (columns are matched by
header name, so column order does not matter) and writes three TSVs used by the
QC report:

  --stats      two-column (metric, value) summary table
  --len-hist   read length histogram
  --qual-hist  per-read mean quality histogram

Histograms cover every bin from 0 up to the maximum observed value (empty bins
included) and report both the number of reads and the number of bases per bin,
so they can be plotted as read-count or yield-weighted histograms.

Per-read quality is seqkit's avg.qual: the Phred-scaled mean per-base error
probability, not the arithmetic mean of the Phred scores.
"""
import argparse
import sys
from collections import Counter

LEN_COL = "length"
QUAL_COL = "avg.qual"
GC_COL = "GC"


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sample", required=True, help="Sample name written to the stats table")
    parser.add_argument("--stats", required=True, help="Output summary stats TSV")
    parser.add_argument("--len-hist", required=True, help="Output read length histogram TSV")
    parser.add_argument("--qual-hist", required=True, help="Output read quality histogram TSV")
    parser.add_argument("--len-bin", type=int, default=100,
                        help="Read length histogram bin width in bp (default: 100)")
    parser.add_argument("--qual-bin", type=float, default=0.5,
                        help="Read quality histogram bin width in Phred units (default: 0.5)")
    args = parser.parse_args()
    if args.len_bin <= 0:
        parser.error("--len-bin must be a positive integer")
    # Quality is handled in hundredths of a Phred unit (seqkit reports 2 decimals)
    # so binning is exact integer arithmetic.
    args.qual_bin_x100 = round(args.qual_bin * 100)
    if args.qual_bin_x100 <= 0:
        parser.error("--qual-bin must be at least 0.01")
    return args


def column_indices(header_line):
    cols = header_line.lstrip("#").rstrip("\n").split("\t")
    try:
        return cols.index(LEN_COL), cols.index(QUAL_COL), cols.index(GC_COL)
    except ValueError:
        sys.exit(f"ERROR: expected columns {LEN_COL!r}, {QUAL_COL!r} and {GC_COL!r} "
                 f"in seqkit header, got: {cols}")


def median(counts, n):
    """Median of a {value: count} distribution containing n observations."""
    lo_pos, hi_pos = (n - 1) // 2, n // 2
    lo = hi = None
    seen = 0
    for value in sorted(counts):
        seen += counts[value]
        if lo is None and seen > lo_pos:
            lo = value
        if seen > hi_pos:
            hi = value
            break
    return (lo + hi) / 2


def n50(len_counts, total_bases):
    cumulative = 0
    for length in sorted(len_counts, reverse=True):
        cumulative += length * len_counts[length]
        if cumulative * 2 >= total_bases:
            return length


def write_hist(path, counts_reads, counts_bases, max_bin, bin_width, header, fmt):
    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")
        for b in range(max_bin + 1):
            out.write(f"{fmt(b * bin_width)}\t{fmt((b + 1) * bin_width)}\t"
                      f"{counts_reads.get(b, 0)}\t{counts_bases.get(b, 0)}\n")


def main():
    args = parse_args()

    header = sys.stdin.readline()
    if not header.startswith("#"):
        sys.exit("ERROR: input has no seqkit header line (run seqkit fx2tab with -H)")
    len_i, qual_i, gc_i = column_indices(header)

    len_counts = Counter()      # exact read length -> number of reads
    qual_counts = Counter()     # read quality (x100) -> number of reads
    len_bin_reads, len_bin_bases = Counter(), Counter()
    qual_bin_reads, qual_bin_bases = Counter(), Counter()
    n_reads = total_bases = 0
    qual_sum_x100 = 0
    gc_bases = 0.0
    reads_q20 = reads_q30 = 0

    for line in sys.stdin:
        fields = line.rstrip("\n").split("\t")
        length = int(fields[len_i])
        qual_x100 = round(float(fields[qual_i]) * 100)
        gc = float(fields[gc_i])

        n_reads += 1
        total_bases += length
        qual_sum_x100 += qual_x100
        gc_bases += gc / 100 * length
        if qual_x100 >= 2000:
            reads_q20 += 1
        if qual_x100 >= 3000:
            reads_q30 += 1

        len_counts[length] += 1
        qual_counts[qual_x100] += 1
        lb = length // args.len_bin
        len_bin_reads[lb] += 1
        len_bin_bases[lb] += length
        qb = qual_x100 // args.qual_bin_x100
        qual_bin_reads[qb] += 1
        qual_bin_bases[qb] += length

    if n_reads == 0:
        sys.exit("ERROR: no reads found in input")

    stats = [
        ("sample", args.sample),
        ("num_reads", n_reads),
        ("total_bases", total_bases),
        ("min_read_length", min(len_counts)),
        ("max_read_length", max(len_counts)),
        ("mean_read_length", f"{total_bases / n_reads:.2f}"),
        ("median_read_length", f"{median(len_counts, n_reads):g}"),
        ("read_N50", n50(len_counts, total_bases)),
        ("mean_read_quality", f"{qual_sum_x100 / n_reads / 100:.2f}"),
        ("median_read_quality", f"{median(qual_counts, n_reads) / 100:.2f}"),
        ("pct_reads_Q20", f"{100 * reads_q20 / n_reads:.2f}"),
        ("pct_reads_Q30", f"{100 * reads_q30 / n_reads:.2f}"),
        ("gc_pct", f"{100 * gc_bases / total_bases:.2f}" if total_bases else "NA"),
    ]
    with open(args.stats, "w") as out:
        out.write("metric\tvalue\n")
        for metric, value in stats:
            out.write(f"{metric}\t{value}\n")

    write_hist(args.len_hist, len_bin_reads, len_bin_bases,
               max(len_bin_reads), args.len_bin,
               ("length_bin_start", "length_bin_end", "num_reads", "num_bases"),
               lambda v: str(v))
    write_hist(args.qual_hist, qual_bin_reads, qual_bin_bases,
               max(qual_bin_reads), args.qual_bin_x100,
               ("quality_bin_start", "quality_bin_end", "num_reads", "num_bases"),
               lambda v: f"{v / 100:g}")

    print(f"Summarized {n_reads} reads ({total_bases} bases) for sample {args.sample}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
