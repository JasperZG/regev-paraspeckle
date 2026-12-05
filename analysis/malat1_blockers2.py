"""Which NGS3 MALAT1 BAM is which, and do the blockers work? Second attempt.

The first attempt failed on two counts and both failures are informative.

1. The 40 blockers are clustered into about nine patches with 2-60 nt internal
   spacing, so a window taken "above" one block usually contains another block.
   Here only ISOLATED blocks are used: no other oligo of either kind within 120 nt
   on either side.
2. The 40 probes have median spacing about 175 nt, so "distance below probe X"
   lands on probe Y almost everywhere. Only 4 of 40 probes have 1 kb of clear
   space below them. The RT-reach measurement is therefore not available from this
   design at all, and I am dropping it rather than quoting four probes.
"""
import glob, os
import numpy as np, pandas as pd, pysam
from scipy import stats
from openpyxl import load_workbook

DRIVE = "data/rtRT/rtRT-seq"
CHROM, GSTART, GEND = "chr11", 65497688, 65506516
SEQ = open(f"{DRIVE}/Feature count/MALAT1_coverage_NGS2/malat1_hg38_gene_seq.txt").read().strip().upper()
L = GEND - GSTART + 1
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def place(path, label):
    wb = load_workbook(path, read_only=True, data_only=True)
    rows = []
    for row in wb[wb.sheetnames[0]].iter_rows(values_only=True):
        cells = [str(c).strip() for c in row if c is not None]
        name = next((c for c in cells if c.upper().startswith("JXJ")), None)
        arm = next((c for c in cells if set(c.upper()) <= set("ACGTN") and len(c) >= 20), None)
        if not (name and arm):
            continue
        i = SEQ.find(rc(arm.upper()[:20]))
        if i >= 0:
            rows.append(dict(name=name, kind=label, pos=i + 1))
    return pd.DataFrame(rows)


P = place(f"{DRIVE}/MALAT1_probes.xlsx", "probe")
B = place(f"{DRIVE}/MALAT1_block.xlsx", "block")
ALL = np.sort(np.concatenate([P.pos.values, B.pos.values]))


def isolated(sites, pad=120):
    out = []
    for p0 in sites:
        near = ALL[(ALL > p0 - pad) & (ALL < p0 + pad + 20)]
        if len(near) == 1:
            out.append(p0)
    return np.array(out)


IB, IP = isolated(B.pos.values), isolated(P.pos.values)
print(f"isolated blocks {len(IB)} of {len(B)};  isolated probes {len(IP)} of {len(P)}")

BAMS = sorted(glob.glob("data/rtRT_bam/ngs3/*.bam"))
res = {}
for bam in BAMS:
    tag = os.path.basename(bam).split("cut.")[1].split(".sort")[0]
    cov = np.zeros(L + 2, float); stops = np.zeros(L + 2, float)
    n = 0
    with pysam.AlignmentFile(bam, "rb") as f:
        tot = sum(s.mapped for s in f.get_index_statistics() if s.contig != "chrM")
        for r in f.fetch(CHROM, GSTART - 1, GEND):
            if r.is_unmapped or r.is_duplicate or r.mapping_quality < 10 or r.is_reverse:
                continue
            a, b = r.reference_start + 1, r.reference_end
            if a < GSTART or b > GEND:
                continue
            lo, hi = a - GSTART + 1, b - GSTART + 1
            cov[lo:hi + 1] += 1; stops[lo] += 1; n += 1
    res[tag] = dict(cov=cov, stops=stops, reads=n, total=tot)
    print(f"  {tag:24s} MALAT1 sense reads {n:8d}  = {100*n/tot:5.2f}% of nuclear")

tags = list(res)
# ------------------------------------------------ 1. pairing by coverage shape
body = slice(1358, 8308)
Cm = pd.DataFrame({t: res[t]["cov"][body] / res[t]["reads"] for t in tags})
R = np.log1p(Cm * 1e4).corr(method="pearson")
print("\n== pairing by coverage shape over the transcript body ==")
print(R.round(3).to_string())
print("\n  best partner for each library:")
for t in tags:
    o = R[t].drop(t).sort_values(ascending=False)
    print(f"   {t:24s} -> {o.index[0]:24s} r={o.iloc[0]:.3f}   (next {o.iloc[1]:.3f})")

# ------------------------- 2. the block signature, isolated sites, within library
print("\n== RT stops at the block's high edge, isolated sites only ==")
print("   offset 0 is block_pos+19, the edge an incoming RT meets first")
off = np.arange(-60, 61)


def metaz(v, sites):
    M = np.zeros(len(off))
    for s in sites:
        i = s + off
        ok = (i >= 1) & (i <= L)
        M[ok] += v[i[ok]]
    return M / len(sites)


print(f"   {'library':24s} {'block peak':>11s} {'block pk/flank':>15s} {'probe pk/flank':>15s} {'ratio':>8s}")
ident = []
for t in tags:
    s = res[t]["stops"] / res[t]["reads"]
    mb, mp = metaz(s, IB + 19), metaz(s, IP)
    w = np.abs(off) <= 8
    fl = np.abs(off) > 30
    rb = mb[w].max() / mb[fl].mean()
    rp = mp[w].max() / mp[fl].mean()
    ident.append(dict(lib=t, peak=off[w][np.argmax(mb[w])], block=rb, probe=rp, ratio=rb / rp))
    print(f"   {t:24s} {off[w][np.argmax(mb[w])]:+11d} {rb:15.2f} {rp:15.2f} {rb/rp:8.2f}")
I = pd.DataFrame(ident)

# ------------------------- 3. the step across isolated blocks, within library
print("\n== coverage step across isolated sites, within library (below 25 nt / above 25 nt) ==")
print(f"   {'library':24s} {'blocks':>9s} {'probes':>9s} {'block/probe':>12s} {'MWU p':>10s}")
for t in tags:
    c = res[t]["cov"]

    def steps(sites):
        out = []
        for p0 in sites:
            lo, hi = c[max(p0 - 25, 1):p0], c[p0 + 20:p0 + 45]
            if lo.size and hi.size and lo.mean() > 0 and hi.mean() > 0:
                out.append(np.log2(lo.mean() / hi.mean()))
        return np.array(out)

    sb, sp = steps(IB), steps(IP)
    p = stats.mannwhitneyu(sb, sp).pvalue if len(sb) > 2 and len(sp) > 2 else np.nan
    print(f"   {t:24s} {2**np.median(sb):9.3f} {2**np.median(sp):9.3f} "
          f"{2**(np.median(sb)-np.median(sp)):12.3f} {p:10.3f}")
I.to_csv("work/malat1_block_identity2.csv", index=False)
print("\nwrote work/malat1_block_identity2.csv")
