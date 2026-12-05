"""Which NGS3 MALAT1 pair carries the blockers? Third and final design.

Pairing is settled (coverage-shape r = 0.981-0.995 within pairs, next best 0.54-0.74)
and so is which pair is the negatives (MALAT1 at 4.8/5.9% of nuclear reads against
36.6-42.5%). What is left is which of the two positive pairs has the blocking oligos.

Site-level tests fail here: no blocker is isolated, they sit in nine tight patches.
So the unit is the patch, and each positive library's profile is first divided by the
negatives' profile, which removes MALAT1's intrinsic coverage shape. A blocked
library should then lose coverage below a blocker patch relative to above it, and
show nothing at the probe patches, which are the same kind of 20-nt duplex with no
blocker on them.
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


def place(path, label):
    wb = load_workbook(path, read_only=True, data_only=True)
    rows = []
    for row in wb[wb.sheetnames[0]].iter_rows(values_only=True):
        cells = [str(c).strip() for c in row if c is not None]
        nm = next((c for c in cells if c.upper().startswith("JXJ")), None)
        arm = next((c for c in cells if set(c.upper()) <= set("ACGTN") and len(c) >= 20), None)
        if nm and arm:
            i = SEQ.find(arm.upper()[:20].translate(COMP)[::-1])
            if i >= 0:
                rows.append(dict(name=nm, kind=label, pos=i + 1, end=i + 20))
    return pd.DataFrame(rows)


P, B = place(f"{DRIVE}/MALAT1_probes.xlsx", "probe"), place(f"{DRIVE}/MALAT1_block.xlsx", "block")


def patches(df, gap=80):
    d = df.sort_values("pos")
    out, cur = [], [d.iloc[0].pos, d.iloc[0].end, 1]
    for _, r in d.iloc[1:].iterrows():
        if r.pos - cur[1] <= gap:
            cur[1] = max(cur[1], r.end); cur[2] += 1
        else:
            out.append(tuple(cur)); cur = [r.pos, r.end, 1]
    out.append(tuple(cur))
    return pd.DataFrame(out, columns=["start", "end", "n"])


BP, PP = patches(B), patches(P)
print(f"blocker patches: {len(BP)}  (sizes {BP.n.tolist()})")
print(f"probe patches:   {len(PP)}  (sizes {PP.n.tolist()})")
OTHER = np.sort(np.concatenate([P.pos.values, B.pos.values]))


def clean(pat, pad=200):
    """keep patches with pad nt of space on both sides free of the OTHER oligo class"""
    keep = []
    for _, r in pat.iterrows():
        near = OTHER[(OTHER > r.start - pad) & (OTHER < r.end + pad)]
        inside = (near >= r.start - 1) & (near <= r.end)
        if (~inside).sum() == 0:
            keep.append(r)
    return pd.DataFrame(keep)


BPc, PPc = clean(BP), clean(PP)
print(f"usable blocker patches {len(BPc)} of {len(BP)};  usable probe patches {len(PPc)} of {len(PP)}")

BAMS = sorted(glob.glob("data/rtRT_bam/ngs3/*.bam"))
cov = {}
for bam in BAMS:
    tag = os.path.basename(bam).split("cut.")[1].split(".sort")[0]
    c = np.zeros(L + 2, float); n = 0
    with pysam.AlignmentFile(bam, "rb") as f:
        for r in f.fetch(CHROM, GSTART - 1, GEND):
            if r.is_unmapped or r.is_duplicate or r.mapping_quality < 10 or r.is_reverse:
                continue
            a, b = r.reference_start + 1, r.reference_end
            if a < GSTART or b > GEND:
                continue
            c[a - GSTART + 1:b - GSTART + 2] += 1; n += 1
    cov[tag] = c / n
    print(f"  {tag:24s} {n:8d} sense reads")

NEG = ["MALAT1_40probes_Rep1", "MALAT1_neg_Rep1"]
PAIR_B = ["MALAT1_40block_Rep1", "MALAT1_neg_Rep2"]      # r = 0.995 pair, 42.5 / 39.1 %
PAIR_C = ["MALAT1_40block_Rep2", "MALAT1_40probes_Rep2"]  # r = 0.991 pair, 36.6 / 37.8 %
negp = np.mean([cov[t] for t in NEG], axis=0)
EPS = negp[negp > 0].min()


def step(tag, pat):
    lr = np.log2((cov[tag] + EPS) / (negp + EPS))
    out = []
    for _, r in pat.iterrows():
        below = lr[max(int(r.start) - 200, 1):int(r.start) - 20]
        above = lr[int(r.end) + 20:int(r.end) + 200]
        if below.size > 50 and above.size > 50:
            out.append(below.mean() - above.mean())
    return np.array(out)


print("\n== coverage step across a patch, each positive divided by the negatives ==")
print("   negative values mean coverage is lost on the side the RT travels toward")
print(f"   {'library':24s} {'blocker patches':>17s} {'probe patches':>15s} {'difference':>12s}")
rows = []
for tag in PAIR_B + PAIR_C:
    sb, sp = step(tag, BPc), step(tag, PPc)
    rows.append(dict(lib=tag, block=np.mean(sb), probe=np.mean(sp), diff=np.mean(sb) - np.mean(sp)))
    print(f"   {tag:24s} {np.mean(sb):+17.3f} {np.mean(sp):+15.3f} {np.mean(sb)-np.mean(sp):+12.3f}")
D = pd.DataFrame(rows)
b = D[D.lib.isin(PAIR_B)]["diff"].values
c = D[D.lib.isin(PAIR_C)]["diff"].values
print(f"\n   pair B (40block_Rep1 + neg_Rep2)      mean difference {b.mean():+.3f}")
print(f"   pair C (40block_Rep2 + 40probes_Rep2) mean difference {c.mean():+.3f}")

# paired across patches, pooling replicates within each pair
sbB = np.mean([step(t, BPc) for t in PAIR_B], axis=0)
sbC = np.mean([step(t, BPc) for t in PAIR_C], axis=0)
spB = np.mean([step(t, PPc) for t in PAIR_B], axis=0)
spC = np.mean([step(t, PPc) for t in PAIR_C], axis=0)
print(f"\n   per blocker patch, pair C minus pair B: {np.round(sbC - sbB, 3).tolist()}")
print(f"   median {np.median(sbC-sbB):+.3f}, negative in {int((sbC-sbB < 0).sum())}/{len(sbB)} patches, "
      f"signed-rank p = {stats.wilcoxon(sbC, sbB).pvalue:.3f}")
print(f"   per probe patch,   pair C minus pair B: {np.round(spC - spB, 3).tolist()}")
print(f"   median {np.median(spC-spB):+.3f}, signed-rank p = {stats.wilcoxon(spC, spB).pvalue:.3f}")
D.to_csv("work/malat1_block_patch.csv", index=False)
print("\nwrote work/malat1_block_patch.csv")
