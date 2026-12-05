"""Do the MALAT1 blocking oligos actually stop the reverse transcriptase?

Oded pointed at NGS3: MALAT1 plus a set of "blockers" meant to keep the tethered RT
from running too far along the anchor. Two reasons to do this properly.

1. It is the only place in the whole folder where the RT's reach is manipulated
   rather than inferred, so it measures the parameter that sets how far probe
   cross-hybridisation and the locus halo can travel.
2. The folder's own NGS3 coverage README says the BAM filenames for these six
   libraries are scrambled, and scrambled DIFFERENTLY from the documented count-sheet
   swap. My earlier analysis used the count-sheet swap on BAM-derived counts. That has
   to be checked from the data, not taken on trust.

Geometry, from the folder's README and verified below. MALAT1 is on the + strand.
The RT reads its template 3'->5', so it travels toward DECREASING coordinate. The
MCP tail sits on the probe's 3' end, which pairs with the low-coordinate edge of the
site, so the RT starts at the probe position and runs down. An incoming RT therefore
meets a block at the block's HIGH edge, block_pos + 19. RT stop = read start (low
coordinate); RT start = read end (high coordinate).
"""
import glob, os, sys
import numpy as np, pandas as pd, pysam
from openpyxl import load_workbook

DRIVE = "data/rtRT/rtRT-seq"
SEQF = f"{DRIVE}/Feature count/MALAT1_coverage_NGS2/malat1_hg38_gene_seq.txt"
CHROM, GSTART, GEND = "chr11", 65497688, 65506516          # GENCODE v39 MALAT1 span, + strand
SEQ = open(SEQF).read().strip().upper()
assert len(SEQ) == GEND - GSTART + 1, (len(SEQ), GEND - GSTART + 1)

COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s):
    return s.translate(COMP)[::-1]

def oligos(path):
    wb = load_workbook(path, read_only=True, data_only=True)
    out = []
    for row in wb[wb.sheetnames[0]].iter_rows(values_only=True):
        cells = [str(c).strip() for c in row if c is not None]
        name = next((c for c in cells if c.upper().startswith("JXJ")), None)
        arm = next((c for c in cells if set(c.upper()) <= set("ACGTN") and len(c) >= 20), None)
        if name and arm:
            out.append((name, arm.upper()[:20]))
    return out

def place(ol, label):
    rows = []
    for name, arm in ol:
        t = rc(arm)                      # antisense oligo -> its target is the sense strand
        i = SEQ.find(t)
        if i < 0 or SEQ.find(t, i + 1) >= 0:
            print(f"  !! {name} {'not found' if i < 0 else 'multi-hit'}")
            continue
        rows.append(dict(name=name, kind=label, pos=i + 1, end=i + 20))   # 1-based gene-span
    return pd.DataFrame(rows)

P = place(oligos(f"{DRIVE}/MALAT1_probes.xlsx"), "probe")
B = place(oligos(f"{DRIVE}/MALAT1_block.xlsx"), "block")
print(f"probes placed {len(P)}  span {P.pos.min()}-{P.end.max()}")
print(f"blocks placed {len(B)}  span {B.pos.min()}-{B.end.max()}")
ov = sum(((B.pos.values[:, None] <= P.end.values) & (B.end.values[:, None] >= P.pos.values)).any(1))
print(f"blocks overlapping a probe site: {ov}")

BAMS = sorted(glob.glob("data/rtRT_bam/ngs3/*.bam"))
print(f"\nBAMs: {len(BAMS)}")
L = GEND - GSTART + 1

def profile(bam):
    """RT stops, RT starts and coverage along the gene span, sense strand only."""
    stops = np.zeros(L + 2, int); starts = np.zeros(L + 2, int); cov = np.zeros(L + 2, int)
    fwd = rev = 0; fraglen = []
    with pysam.AlignmentFile(bam, "rb") as f:
        total = sum(s.mapped for s in f.get_index_statistics() if s.contig != "chrM")
        for r in f.fetch(CHROM, GSTART - 1, GEND):
            if r.is_unmapped or r.is_duplicate or r.mapping_quality < 10:
                continue
            if r.is_reverse:
                rev += 1; continue
            fwd += 1
            a, b = r.reference_start + 1, r.reference_end        # 1-based inclusive
            if a < GSTART or b > GEND:
                continue
            lo, hi = a - GSTART + 1, b - GSTART + 1
            stops[lo] += 1            # RT stop = fragment 5' end = low coordinate
            starts[hi] += 1           # RT start = fragment 3' end = high coordinate
            cov[lo:hi + 1] += 1
            if "N" not in r.cigarstring:
                fraglen.append(hi - lo + 1)
    return stops, starts, cov, total, fwd, rev, np.array(fraglen)

def meta(v, sites, lo=-150, hi=150):
    off = np.arange(lo, hi + 1)
    M = np.zeros(len(off))
    for s in sites:
        i = s + off
        ok = (i >= 1) & (i <= L)
        M[ok] += v[i[ok]]
    return off, M / len(sites)

res = {}
for bam in BAMS:
    tag = os.path.basename(bam).split("cut.")[1].split(".sort")[0]
    st, sa, cv, tot, fwd, rev, fl = profile(bam)
    res[tag] = dict(stops=st, starts=sa, cov=cv, total=tot, reads=fwd, fraglen=fl)
    print(f"  {tag:24s} nuclear {tot:9d}  MALAT1 sense reads {fwd:8d}  antisense {rev:7d} "
          f"({100*rev/max(fwd+rev,1):.1f}%)")

print("\n== the block signature: RT stops piling up at the block's high edge (offset 0 = pos+19) ==")
print("   peak offset is where the RT-stop metaprofile is highest within +/-25 nt of that edge")
print(f"   {'library':24s} {'MALAT1 share':>12s} {'peak offset':>12s} {'peak/flank':>11s} "
      f"{'probe-site control':>19s}")
rows = []
bsites = (B.pos + 19).values
psites = P.pos.values
for tag, d in res.items():
    share = d["reads"] / d["total"]
    off, mb = meta(d["stops"], bsites)
    _, mp = meta(d["stops"], psites)
    win = np.abs(off) <= 25
    pk = off[win][np.argmax(mb[win])]
    flank = mb[(np.abs(off) > 60) & (np.abs(off) <= 150)].mean()
    ratio = mb[win].max() / flank if flank > 0 else np.nan
    pkp = off[win][np.argmax(mp[win])]
    flp = mp[(np.abs(off) > 60) & (np.abs(off) <= 150)].mean()
    ratp = mp[win].max() / flp if flp > 0 else np.nan
    rows.append(dict(lib=tag, share=share, peak=pk, ratio=ratio, probe_peak=pkp, probe_ratio=ratp))
    print(f"   {tag:24s} {100*share:11.2f}% {pk:12d} {ratio:11.2f} "
          f"{f'peak {pkp:+d}, {ratp:.2f}x':>19s}")
R = pd.DataFrame(rows)

print("\n== coverage below vs above each block site (RT travels toward lower coordinate) ==")
BINS = [("below 1-10", -10, -1), ("below 11-25", -25, -11), ("below 26-50", -50, -26),
        ("below 51-100", -100, -51), ("below 101-200", -200, -101),
        ("inside site", 0, 19), ("above 1-10", 20, 29), ("above 26-50", 45, 69),
        ("above 51-400", 70, 419)]
prof = {}
for tag, d in res.items():
    c = d["cov"] / d["total"] * 1e6
    vals = {}
    for lab, a, b in BINS:
        acc = []
        for p in B.pos.values:
            i = np.arange(p + a, p + b + 1)
            i = i[(i >= 1) & (i <= L)]
            if len(i):
                acc.append(c[i].mean())
        vals[lab] = np.mean(acc)
    prof[tag] = vals
PR = pd.DataFrame(prof).T
print(PR.round(2).to_string())
R.to_csv("work/malat1_block_identity.csv", index=False)
PR.to_csv("work/malat1_block_coverage.csv")
print("\nwrote work/malat1_block_identity.csv, work/malat1_block_coverage.csv")


# ---------------- within-library step across each block site (no cross-library scaling)
from scipy import stats as st_
print("\n== within-library step across each site: coverage below / coverage above ==")
print("   same library, same molecule, so no normalisation enters. Probe sites are the control:")
print("   the same kind of 20-nt duplex with no blocking oligo on it.")
print(f"   {'library':24s} {'blocks':>9s} {'probes':>9s} {'block/probe':>12s} {'signed-rank p':>14s}")
step_rows = []
for tag, d in res.items():
    c = d["cov"].astype(float)
    def steps(sites):
        out = []
        for p0 in sites:
            below = c[max(p0 - 25, 1):p0]
            above = c[p0 + 20:p0 + 45]
            if below.size and above.size and above.mean() > 0 and below.mean() > 0:
                out.append(np.log2(below.mean() / above.mean()))
        return np.array(out)
    sb, sp = steps(B.pos.values), steps(P.pos.values)
    p = st_.mannwhitneyu(sb, sp).pvalue
    step_rows.append(dict(lib=tag, block=np.median(sb), probe=np.median(sp),
                          diff=np.median(sb) - np.median(sp), p=p))
    print(f"   {tag:24s} {2**np.median(sb):9.3f} {2**np.median(sp):9.3f} "
          f"{2**(np.median(sb)-np.median(sp)):12.3f} {p:14.2e}")
pd.DataFrame(step_rows).to_csv("work/malat1_block_step.csv", index=False)

# ---------------------------------------------- how far does the RT actually travel?
print("\n== RT reach: coverage below a probe site, relative to the site itself ==")
print("   probes with any block within 1 kb below them are excluded, so this is unblocked reach")
blo = B.pos.values
clean = [p0 for p0 in P.pos.values if not ((blo < p0) & (blo > p0 - 1000)).any()]
print(f"   probes used: {len(clean)} of {len(P)}")
DIST = [(1, 50), (51, 100), (101, 200), (201, 400), (401, 700), (701, 1000)]
print(f"   {'library':24s} " + " ".join(f"{a}-{b}".rjust(9) for a, b in DIST) + "   median frag")
for tag, d in res.items():
    c = d["cov"].astype(float)
    vals = []
    for a, b in DIST:
        acc = []
        for p0 in clean:
            i = np.arange(p0 - b, p0 - a + 1)
            i = i[(i >= 1) & (i <= L)]
            ref = c[p0:p0 + 20].mean()
            if len(i) and ref > 0:
                acc.append(c[i].mean() / ref)
        vals.append(np.mean(acc))
    fl = d["fraglen"]
    cap = fl.max() - 5
    comp = fl[fl < cap]
    print(f"   {tag:24s} " + " ".join(f"{v:9.3f}" for v in vals)
          + f"   {np.median(comp):6.0f} nt ({len(comp)/len(fl)*100:.0f}% complete, cap {fl.max()})")
