#!/usr/bin/env python3
"""
Map ORFsearch predictions to the genome and test, in two ways, whether each
transcript's readthrough extension adds sequence beyond its gene's original ORFs.

The original ORFs (og_score_start..og_score_end) and recoded ORFs (re_score_*)
of every ORFsearch transcript, and its TGA, are mapped to the genome.

Test 1, extension_pass (coordinates, gene-wide CDS span).
The reference span of a gene runs from the 5'-most og start to the 3'-most og end over
the og ORFs of all its ORFsearch transcripts (ref_og_start_genomic..ref_og_end_genomic).

Test 2, exon_overlap_pass (spliced bases, in frame).
The extension is the recoded-ORF bases outside the transcript's own og (5' and/or 3').
It is split over its exons and compared, base by base, with the exons of every og ORF
of the gene (all isoforms, including those spanning the TGA). A base is covered when
an og ORF holds it in the same reading frame. PASS if at least one extension base is
not covered (extension_novel_bp > 0). Isoforms that splice out the UGA exon (GPX1,
DIO1) cover only what their exons contain. This test applies to within_og transcripts too.

Inputs
------
--genome-gtf       Genome annotation GTF (GENCODE/Ensembl, may be .gz). Needs
                   transcript and exon features with gene_id and transcript_id.
--orfsearch        ORFsearch .result CSV (1-based transcript coordinates; ORF ends
                   exclude the stop codon).
--sec-transcripts  Optional: known selenoprotein transcript IDs, one per line, used
                   only for the summary (positive controls).

Output (<outdir>/<prefix>_annotated.tsv)
------
The ORFsearch columns, unchanged (one row per input row), plus:
  gene_id, gene_name, chrom, strand
  extension_side         downstream / upstream / within_og / no_og (blank: not analysed or no re ORF)
  tga_genomic            genomic position of the T of the TGA
  og_start_genomic       genomic position of this transcript's og_score_start
  og_end_genomic         genomic position of this transcript's og_score_end
  ref_og_start_genomic   5'-most og start over all og ORFs of the gene (decides upstream)
  ref_og_end_genomic     3'-most og end over all og ORFs of the gene (decides downstream)
  re_start_genomic       genomic position of this transcript's re_score_start
  re_end_genomic         genomic position of this transcript's re_score_end
  extension_bp           extension length (re bases outside the transcript's own og, exonic)
  extension_novel_bp     extension bases not covered in frame by any og ORF of the gene
  extension_pass         test 1: re reaches past the gene's og span on its side
  exon_overlap_pass      test 2: extension_novel_bp > 0

Genomic positions are 1-based and follow the transcript's orientation, so on the
- strand a start is larger than its end. A blank position means the transcript is
not analysed (absent from the GTF) or has no recoded ORF; extension_pass is then False.

Example
-------
python orfsearch_filtering.py \\
    --genome-gtf gencode.v47.annotation.gtf --orfsearch ORFsearch_SECIS.result \\
    --sec-transcripts sel_transcripts.txt \\
    --outdir results_human --prefix human
"""

import argparse
import gzip
import os
import sys

import numpy as np
import pandas as pd

GTF_COLS = ["chrom", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]


# --------------------------------------------------------------------- reading
def read_gtf(path, features):
    """Rows of the requested feature types, read in chunks (genome GTFs are large)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:  # skip the '#' header explicitly: comment='#' would cut attributes
        n_header = next(i for i, line in enumerate(fh) if not line.startswith("#"))
    reader = pd.read_csv(path, sep="\t", header=None, names=GTF_COLS,
                         usecols=["chrom", "feature", "start", "end", "strand", "attributes"],
                         skiprows=n_header, chunksize=1_000_000, dtype={"chrom": str})
    df = pd.concat(chunk[chunk["feature"].isin(features)] for chunk in reader)
    return df.reset_index(drop=True)


def attr(series, key):
    return series.str.extract(rf'{key} "([^"]+)"', expand=False)


def attr_with_fallback(series, keys):
    """Try extracting attribute with multiple possible key names; use first match per row."""
    result = pd.Series(index=series.index, dtype=object)
    for key in keys if isinstance(keys, list) else [keys]:
        mask = result.isna()
        if mask.any():
            result[mask] = attr(series[mask], key)
    return result


def load_genome(path):
    """Transcript info and exons (numbered 5'->3' with 0-based transcript spans)."""
    df = read_gtf(path, ["transcript", "exon"])
    # Try multiple possible transcript identifier names (transcript_id, transcript_name, ID)
    df["transcript_id"] = attr_with_fallback(df["attributes"], ["transcript_id", "transcript_name", "ID"])
    tx = df[df["feature"] == "transcript"].copy()
    # Try multiple possible gene identifier names
    tx["gene_id"] = attr_with_fallback(tx["attributes"], ["gene_id", "gene_name", "ID"])
    tx["gene_name"] = attr_with_fallback(tx["attributes"], ["gene_name", "gene_id"]).fillna(tx["gene_id"])
    tx = tx[["transcript_id", "gene_id", "gene_name", "chrom", "strand"]]
    if tx["transcript_id"].duplicated().any():
        raise SystemExit("Genome GTF has duplicated transcript_ids (e.g. chrX/chrY PAR without "
                         "_PAR_Y suffixes); cannot map them unambiguously.")

    ex = df.loc[df["feature"] == "exon", ["transcript_id", "start", "end", "strand"]]
    ex = ex.assign(_k=np.where(ex["strand"] == "+", ex["start"], -ex["start"]))
    ex = ex.sort_values(["transcript_id", "_k"], kind="mergesort").drop(columns="_k")
    ex["length"] = ex["end"] - ex["start"] + 1
    ex["tx_start"] = ex.groupby("transcript_id")["length"].cumsum() - ex["length"]
    ex["tx_end"] = ex["tx_start"] + ex["length"] - 1
    return tx, ex.reset_index(drop=True)


def confirmed_by_relocated(path, exons):
    """Transcript IDs whose relocated exons (shifted to start at 0, because the file
    mixes 0- and 1-based starts) match the genome exon model exactly."""
    rel = read_gtf(path, ["exon"])
    # column 9 is '<gene_id>_<transcript_id>' or '<gene_id> ; <transcript_id>'
    rel["transcript_id"] = rel["attributes"].str.strip().str.extract(
        r"(?:_|\s*;\s*)([A-Za-z]+T\d\S*?)\s*;?$", expand=False)
    rel = rel.sort_values(["transcript_id", "start"], kind="mergesort")
    rel["s"] = rel["start"] - rel.groupby("transcript_id")["start"].transform("min")
    rel["e"] = rel["end"] - rel["start"] + rel["s"]
    rel["rank"] = rel.groupby("transcript_id").cumcount()
    g = exons.assign(rank=exons.groupby("transcript_id").cumcount())
    m = rel.merge(g, on=["transcript_id", "rank"], how="left")
    ok = (m["s"] == m["tx_start"]) & (m["e"] == m["tx_end"])
    n_rel = rel.groupby("transcript_id").size()
    n_gen = g.groupby("transcript_id").size().reindex(n_rel.index)
    good = ok.groupby(m["transcript_id"]).all() & (n_rel == n_gen)
    return set(good.index[good])


# ------------------------------------------------------------------- mapping
def to_genome(tx_ids, pos0, exons):
    """0-based transcript offsets -> 1-based genomic positions (NaN if not in an exon)."""
    q = pd.DataFrame({"transcript_id": tx_ids, "pos": pos0, "i": np.arange(len(pos0))})
    q = q.dropna(subset=["pos"]).astype({"pos": np.int64}).sort_values("pos")
    m = pd.merge_asof(q, exons.sort_values("tx_start"), left_on="pos", right_on="tx_start",
                      by="transcript_id", direction="backward")
    m = m[m["pos"] <= m["tx_end"]]
    off = m["pos"] - m["tx_start"]
    g = np.where(m["strand"] == "+", m["start"] + off, m["end"] - off)
    out = np.full(len(pos0), np.nan)
    out[m["i"].to_numpy()] = g
    return out


def to_blocks(iv, exons):
    """iv: [i, gene_id, transcript_id, a, b, orf0] with a..b a 0-based inclusive transcript
    span and orf0 the 0-based start of the ORF whose frame it is read in. Splits each span
    over its exons. Returns genomic blocks (1-based g_start <= g_end) with a frame residue
    r: two blocks of the same gene read a shared base in the same frame iff r matches."""
    m = iv.merge(exons, on="transcript_id")
    s = np.maximum(m["a"], m["tx_start"])
    e = np.minimum(m["b"], m["tx_end"])
    keep = (s <= e).to_numpy()
    m, s, e = m[keep], s[keep], e[keep]
    plus = (m["strand"] == "+").to_numpy()
    g_start = np.where(plus, m["start"] + (s - m["tx_start"]), m["end"] - (e - m["tx_start"]))
    g_end = np.where(plus, m["start"] + (e - m["tx_start"]), m["end"] - (s - m["tx_start"]))
    # codon position of genomic base x = (x - A) % 3 on +, (B - x) % 3 on -
    r = np.where(plus, g_start - s + m["orf0"], g_end + s - m["orf0"]) % 3
    return pd.DataFrame({"i": m["i"].values, "gene_id": m["gene_id"].values,
                         "g_start": g_start, "g_end": g_end, "r": r})


def union_bp(df, key):
    """Bases covered by the union of [s, e] intervals, per key."""
    if df.empty:
        return pd.Series(dtype=np.int64)
    p = df.sort_values([key, "s"], kind="mergesort")
    prev_end = p.groupby(key)["e"].cummax().groupby(p[key]).shift()
    run = (prev_end.isna() | (p["s"] > prev_end)).cumsum()
    u = p.groupby(run).agg(k=(key, "first"), s=("s", "min"), e=("e", "max"))
    return (u["e"] - u["s"] + 1).groupby(u["k"]).sum()


def novel_extension_bp(orf, has_re, exons):
    """Per row: (extension length, bases of it NOT covered in frame by the exons of any
    og ORF of the same gene). Extension = recoded-ORF bases outside the transcript's own og."""
    i = np.arange(len(orf))
    base = pd.DataFrame({"i": i, "gene_id": orf["gene_id"], "transcript_id": orf["transcript_name"]})
    rs, re_ = orf["re_score_start"] - 1, orf["re_score_end"] - 1
    os_, oe = orf["og_score_start"] - 1, orf["og_score_end"] - 1
    # no own og -> the whole recoded ORF is extension (3' piece = all of re, 5' piece empty)
    oe_f, os_f = oe.fillna(-1), os_.fillna(-1)
    ext = pd.concat([base.assign(a=np.maximum(rs, oe_f + 1), b=re_, orf0=rs),    # 3' of own og
                     base.assign(a=rs, b=np.minimum(re_, os_f - 1), orf0=rs)])   # 5' of own og
    ext = ext[has_re.to_numpy()[ext["i"]]].dropna()
    ext = ext[ext["a"] <= ext["b"]]
    og = base.assign(a=os_, b=oe, orf0=os_).dropna()
    og = og[~og["transcript_id"].duplicated()]

    eb = to_blocks(ext, exons)
    ob = to_blocks(og, exons).drop(columns="i").drop_duplicates()
    p = eb.merge(ob, on=["gene_id", "r"], suffixes=("", "_og"))
    p = p.assign(s=np.maximum(p["g_start"], p["g_start_og"]), e=np.minimum(p["g_end"], p["g_end_og"]))
    covered = union_bp(p[p["s"] <= p["e"]], "i")
    ext_bp = (eb["g_end"] - eb["g_start"] + 1).groupby(eb["i"]).sum()
    ext_bp = ext_bp.reindex(i, fill_value=0).to_numpy()
    return ext_bp, ext_bp - covered.reindex(i, fill_value=0).to_numpy()


# ---------------------------------------------------------------------- main
def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome-gtf", required=True)
    ap.add_argument("--orfsearch", required=True)
    ap.add_argument("--sec-transcripts")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--prefix", default="orfsearch")
    return ap.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    orf = pd.read_csv(args.orfsearch)
    orig_cols = list(orf.columns)
    print(f"Reading {args.genome_gtf} ...", file=sys.stderr)
    tx, exons = load_genome(args.genome_gtf)

    analysed = set(tx["transcript_id"])
    tid = orf["transcript_name"]
    use = tid.isin(analysed)

    info = tx.set_index("transcript_id").reindex(tid.where(use))
    for c in ["gene_id", "gene_name", "chrom", "strand"]:
        orf[c] = info[c].to_numpy()

    # Check for only transcripts which have been recoded
    has_re = use & orf["re_score_start"].notna() & (orf["TGA_site_score"] > 0)
    g = {c: to_genome(tid.where(use), orf[c].where(use) - 1, exons)
         for c in ["og_score_start", "og_score_end", "re_score_start", "re_score_end"]}
    g["tga"] = to_genome(tid.where(has_re), orf["TGA_site_score"].where(has_re), exons)

    # side of the extension, from the transcript's own og (transcript coordinates)
    t = orf["TGA_site_score"]
    orf["extension_side"] = np.select(
        [~has_re, orf["og_score_start"].isna(), orf["og_score_end"] <= t, orf["og_score_start"] - 1 > t],
        [None, "no_og", "downstream", "upstream"], "within_og")

    # Oriented coordinates (x on +, -x on -): smaller = more 5' on either strand.
    sign = np.where(orf["strand"] == "-", -1, 1)
    o = {k: v * sign for k, v in g.items()}
    ogs = pd.DataFrame({"gene_id": orf["gene_id"], "OS": o["og_score_start"],
                        "OE": o["og_score_end"]}).dropna().drop_duplicates()
    span = ogs.groupby("gene_id").agg(OS=("OS", "min"), OE=("OE", "max")).reindex(orf["gene_id"])
    o_ref_start = span["OS"].to_numpy()   # gene's 5'-most og start (oriented)
    o_ref_end = span["OE"].to_numpy()     # gene's 3'-most og end (oriented)

    side = orf["extension_side"]
    with np.errstate(invalid="ignore"):   # NaN compares False -> fail
        orf["extension_pass"] = np.where(side == "downstream", o["re_score_end"] > o_ref_end,
                                np.where(side == "upstream", o["re_score_start"] < o_ref_start, False))
    orf["extension_bp"], orf["extension_novel_bp"] = novel_extension_bp(orf, has_re, exons)
    orf["exon_overlap_pass"] = orf["extension_novel_bp"] > 0
    orf["tga_genomic"] = g["tga"]
    orf["og_start_genomic"] = g["og_score_start"]
    orf["og_end_genomic"] = g["og_score_end"]
    orf["ref_og_start_genomic"] = o_ref_start * sign
    orf["ref_og_end_genomic"] = o_ref_end * sign
    orf["re_start_genomic"] = g["re_score_start"]
    orf["re_end_genomic"] = g["re_score_end"]

    pos_cols = ["tga_genomic", "og_start_genomic", "og_end_genomic", "ref_og_start_genomic", "ref_og_end_genomic",
                "re_start_genomic", "re_end_genomic"]
    orf[pos_cols] = orf[pos_cols].round().astype("Int64")
    os.makedirs(args.outdir, exist_ok=True)
    path = os.path.join(args.outdir, f"{args.prefix}_annotated.tsv")
    tests = ["extension_pass", "exon_overlap_pass"]
    orf[orig_cols + ["gene_id", "gene_name", "chrom", "strand", "extension_side"] + pos_cols
        + ["extension_bp", "extension_novel_bp"] + tests].to_csv(path, sep="\t", index=False)

    # ---------------------------------------------------------------- summary
    u = orf.drop_duplicates("transcript_name")
    lines = [f"ORFsearch transcripts: {len(u)}",
             f"  analysed (in genome GTF): "
             f"{u['gene_id'].notna().sum()}",
             f"  with a mapped recoded ORF: {u['re_start_genomic'].notna().sum()}",
             "  extension side: " + ", ".join(f"{k} {v}" for k, v in
                                               u["extension_side"].value_counts().items())]
    lines += [f"  {c}: {u[c].sum()} transcripts in {u.loc[u[c], 'gene_id'].nunique()} genes" for c in tests]
    lines.append("  both: " + str((u[tests[0]] & u[tests[1]]).sum())
                 + "; either: " + str((u[tests[0]] | u[tests[1]]).sum()))
    if args.sec_transcripts:
        sec = {ln.strip() for ln in open(args.sec_transcripts) if ln.strip()}
        u = u.assign(is_sec=u["transcript_name"].isin(sec))
        s = u[u["is_sec"]]
        genes = u[u["gene_id"].isin(s["gene_id"].dropna())]
        per_gene = genes.groupby("gene_name").agg(sec_tx=("is_sec", "sum"), all_tx=("is_sec", "size"))
        lines += ["", f"Known Sec transcripts: {len(sec)} listed, {len(s)} in ORFsearch, "
                      f"{s['gene_id'].notna().sum()} analysed"]
        for c, short in zip(tests, ["ext", "exon"]):
            per_gene[f"{short}_sec"] = genes[genes["is_sec"]].groupby("gene_name")[c].sum()
            per_gene[f"{short}_all"] = genes.groupby("gene_name")[c].sum()
            lines.append(f"  {c}: {s[c].sum()} Sec transcripts pass; genes recalled "
                         f"{(per_gene[f'{short}_sec'] > 0).sum()}/{len(per_gene)} by a listed Sec "
                         f"transcript, {(per_gene[f'{short}_all'] > 0).sum()}/{len(per_gene)} by any transcript")
        lines.append(f"  either test: {(s[tests[0]] | s[tests[1]]).sum()} Sec transcripts pass")
        lines.append(per_gene.fillna(0).astype(int).to_string())
    text = "\n".join(lines) + "\n"
    print(text)
    with open(os.path.join(args.outdir, f"{args.prefix}_summary.txt"), "w") as fh:
        fh.write(text)


if __name__ == "__main__":
    main()
