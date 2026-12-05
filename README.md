# Paraspeckle transcriptome — what determines NEAT1 enrichment?

Analysis for the Regev lab (NYU) paraspeckle project. rtRT-seq against NEAT1
(probe-tethered MCP-reverse-transcriptase labelling), sequenced against no-probe
controls, asking what about a gene sets its `log2FoldChange`.

Data is from the Fei lab and is **not** in this repo — see [Data](#data).

## Result in one paragraph

**First pass** (DE tables only): GC content looks like the determinant
($\rho = -0.38$) but is not separable from library-level technical variation
(66-split label permutation, rank 16/66, $p = 0.106$); after CQN three effects
cleared the permutation (lncRNA class, antisense/divergent, within 2 Mb of NEAT1).

**Second pass** (the 12 BAMs and the probe table), which overturns most of the
first-pass interpretation:

- **The capture works on RNA fragments at the probe sites.** NEAT1_1 is not
  co-captured; `40odd`/`40even` enrichment alternates with probe-region parity along
  NEAT1 (2-3 fold); fragment length fits 200-400 nt. This is ChIRP/RAP-like
  hybridisation capture, not a proximity label, so a non-NEAT1 fragment comes down
  only by annealing to an oligo or by being crosslinked to a NEAT1 fragment.
- **The "batch" was never a batch: probe JXJ 572 sits in an AluSz6 inside NEAT1.**
  Its 20-nt target is 3 mismatches from the Alu consensus. The `{40old, 40even, 80}`
  vs `{20old, 40odd}` split is sets-with-572 vs sets-without. 78 of the 79 batch-2
  signature genes carry a sense exonic Alu (vs 43% background); reads pile up on the
  exact target sites (MAP3K13, SIRT7, DHRS4-AS1 on the 572 site, TUB on JXJ 806,
  PSRC1 on JXJ 818, MCU on JXJ 815); genome-wide, enrichment in the 572 sets is a
  dose curve in mismatches at the best exonic site (0 mm +0.77, 1 mm +0.22, 2 mm
  +0.03, none -0.04 log2). The batch structure disappears in Alu-free genes.
  TMEM9B-AS1 and EMSY-DT, two first-pass "top genes", are 572 captures.
- **No mature RNA other than NEAT1 is enriched 2-fold in all five probe sets.**
- **After region-level GC correction the genome-wide intron excess vanishes**
  (rank 56/66). What survives is **cis and intronic**: corrected intron response
  for genes within 2 Mb of NEAT1 is +0.27 log2 (rank 1/66; in Alu-free genes,
  in protein-coding genes, in every set and every library), decaying over
  ~1-2 Mb, with the mature mRNAs of the same genes barely moving (+0.08). The
  NEAT1 2 Mb window and its three chr11 neighbours are the top four windows in the
  genome. This is nascent transcripts of NEAT1's neighbours coming down with NEAT1,
  which matches Yap, Chung & Makeyev 2022 (HyPro-seq, same HeLa: chr11q clusters,
  intron retention) at the neighbourhood level though not gene by gene.
- The lncRNA exon effect shrinks to +0.07 ($p = 0.14$) once Alu genes are removed
  and GC is corrected; carried as a lead only.

**Revised hypothesis:** nothing in this dataset is enriched because it is in a
paraspeckle. The pulldown captures NEAT1_2 fragments at the 80 probe sites;
everything else is (i) mature RNA annealing directly to one oligo, dominated by
sense-Alu transcripts on JXJ 572, or (ii) a small, GC-robust intronic enrichment
of genes transcribed within ~1-2 Mb of the NEAT1 locus. No sequence-encoded
targeting of mature mRNAs; GC, length and abundance are technical.

Full write-up with figures: [`notes/`](notes/).

**Third pass** (19 Nov, the full rtRT-seq folder including NGS6, which has no
JXJ 572 and six negative samples) — a prospective test of the second pass:

- **The method is rtRT-seq, not bead capture.** An MCP-tethered RT at each probe
  labels RNA within a few hundred nt (~64x within 100 nt, 27x at 200-400 nt, 17x at
  400-800 nt, 6-10x floor; RT starts 7.6x higher just upstream of a bound probe at
  19/20 sites). The second-pass "200-400 nt fragment" fit was measuring that reach.
  The conclusion that labelling is local along the RNA is unchanged and stronger.
- **The lab identified JXJ 572 independently** (29 Oct, from the gene list to the
  probe; this repo went from probe-set membership to the probe) and excluded it from
  NGS6. Their `>=16 bp` continuous-pairing criterion understates the effect for an
  RT-tethering assay; the mismatch dose curve and their own pile-ups cover the rest.
- **Every second-pass prediction holds in NGS6.** The 86 signature genes go flat
  (median +0.08-0.26 by set); P3H4 -0.25 to -0.56; the sense-Alu dose curve is gone (rho +0.02);
  **TUB is up only in MED and TOTAL**, the two sets carrying its JXJ 806 Region 6
  probe (+2.78, +2.35 vs +0.21 to +0.42 in the three 3' sets).
- **GC is settled as technical.** With 12 negative libraries, the GC association of
  the corrected response is -0.004, null sd 0.007, $p = 0.73$ (2,000 splits).
- **The cis intronic halo does not replicate.** NGS6 near-NEAT1 is +0.053 but the
  shape inverts (-0.048 within 0.5 Mb, +0.07 at 10 Mb), the NEAT1 2 Mb window ranks
  44/240, and the 15 strongest NGS4 cis genes are at -0.087. Caveat: no NGS6 BAMs,
  so no intron/exon split, and the lab's QC calls NGS6 a failed co-capture batch.
  Moved to **unconfirmed**.
- **Across both batches, in all ten positive libraries: only NEAT1 clears 2-fold.**
  CMTM6 (1.7x), RUVBL1 and HIC2 (1.4x) are next, none with a probe site within 3
  mismatches. CMTM6 and RUVBL1 are the only FISH-worthy leads.
- **The lab's detection threshold explains the empty list**: reaching 2-fold needs
  ~30-45% of an RNA's molecules in paraspeckles, so a 3-4x concentrated RNA is
  invisible at this background. A design problem, not an analysis problem.

**Final pass** (21 Nov, all six batches and all three anchors):

- **Three anchors, not one.** NEAT1 (HeLa), MALAT1 (HFF, NGS2 + NGS3) and SON
  (antibody, HFF). The MALAT1/SON libraries are **HFF, not HeLa** (chrY 617-946
  CPM, COL1A2 1677-2801, vs 8 and 0 in the NEAT1 libraries), so they control the
  method, not the biology. `NEAT1_SA` is **sodium arsenite**, not a probe control,
  and **no scrambled/antisense probe exists anywhere in the project**.
- **The odd/even probe split is the decisive internal control** — same RNA, same
  cells, same run. ODD calls 4 genes, EVEN calls 495 (NGS2) and 243 (NGS4).
  JXJ 572 is in Region 8 (even) and carries 155/156 of the panel's ≤1-mismatch
  off-target sites. Only NEAT1 and CMTM6 are called by both halves.
- **The method *can* see co-residents.** Three MALAT1 pulldowns recover the
  spliceosomal snRNAs (median +1.34/+1.00/+0.96 log2, p ~1e-5; U1, U5 and 7SK,
  three unrelated families, no probe sharing even a 12-mer with them; survives
  length matching). The NEAT1 anchor: +0.06 and +0.04, p = 0.5 and 0.76.
- **The cis halo is a property of the assay.** Both MALAT1 anchors reproduce it
  (intron +0.27 to +0.64 within 0.5 Mb vs NEAT1's +0.50), in a different cell line,
  with the same decay and 3:1 intron bias. Neither anchor captures the other RNA
  (NEAT1 -0.11 to -0.39 in MALAT1 pulldowns; MALAT1 -0.18 in NEAT1's).
- **A-to-I editing does not survive the Alu confound** (editing rho 0.18 vs Alu
  density 0.275, mutually 0.41; 93% of sites are in Alus). Abundance predicts
  nothing (GRO-seq -0.05, nuclear 0.00, polyA -0.04).
- **Final model: four components** — the anchor; probe cross-hybridisation
  (one oligo); a locus-proximity halo on nascent RNA; and genuine co-residents
  where the body concentrates them (snRNAs for speckles, nothing for
  paraspeckles). Gene properties explain **1.5-2.0%** of the NGS6 column out of
  sample vs 10-24% in NGS4.
- **Unresolved and flagged**: ~half the EVEN calls survive 500-nt probe masking;
  CMTM6 and PSRC1 have no artefactual explanation. The Aug-2025 "paraspeckle
  gene" lists are from NGS1, the batch excluded elsewhere, and should be retired.

**Fourth pass** (read composition, Oded's MLP question): the "78% of genes have
higher intronic than exonic enrichment" number is a single global offset of
$+0.23$ log2 shared by every gene — subtract it and exactly 50.0% are above zero,
and three MALAT1 pulldowns of one RNA give offsets of $-0.11$, $+0.38$, $+0.46$.
The offset is real (unspliced-junction reads per exonic read, $+0.21$ log2) but
entirely global. An MLP given 18 features finds **no** interaction with read
composition: with architecture and penalty chosen inside the training folds it ties
the additive spline model ($6.02/10.06/7.62\%$ vs $5.54/10.39/7.74\%$) while electing
the smallest architecture on offer in 20+/23 folds; explicit interaction terms cost
1.3-3.0 points; the out-of-sample gain ranks 43 of 66 label relabellings; and the one
stratified gradient that appears is measurement attenuation (it vanishes in the
best-measured third of genes, $-0.022$). Nothing
learned on NGS4 transfers to NGS6 ($R^2 = -11\%$; $\rho = +0.021$ over 11,672 genes).
See `analysis/mlp_interactions*.py`, `analysis/attenuation.py`, `figures/fig9_readcomp.png`.

## Data

Not redistributed. The scripts expect, relative to the repo root:

```
data/NEAT1_input.xlsx        # gene counts, 67,928 x 12 (whole-gene-span, stranded)
data/ColData_NEAT1.xlsx      # sample sheet
data/DE_condition_{20old,40old,40odd,40even,80}.csv
data/ngs4/*.sort.rmDup.bam   # 12 deduplicated STAR BAMs (second pass)
data/ngs4/NEAT1 probe positions_2026_08_batch.xlsx   # the 80 probes
```

Six conditions × 2 replicates: `neg` (no-probe control), `20old`, `40old`,
`40odd`, `40even`, `80`. The 80 probes tile NEAT1_2 (3.8-21.6 kb) in 10 regions
of 8; `40odd`/`40even` are the odd/even-numbered regions, `20old` = JXJ 401-420,
`40old` = `20old` + JXJ 535-576, and JXJ 783-822 are the new design present only in
`40odd`/`40even`/`80`. Cells are HeLa (HPV18 E6/E7 reads).

Reference files are downloaded by the scripts: GENCODE **v39**
`chr_patch_hapl_scaff` and **GRCh38.p13**. That release is the only one whose
67,928 Geneids match the DE tables 1:1 and in order (v38 has 67,049, v40 has
67,939, v42+ reorders chr1).

## Run order

```bash
pip install -r requirements.txt
```

**Features and model**

| script | what it does |
|---|---|
| `analysis/gene_features.py` | parses the GENCODE GTF into per-region intervals |
| `analysis/gene_features_genome.py` | GC + length per gene from GRCh38.p13 (memmap pass) |
| `analysis/deseq_run.py` | pydeseq2, per-condition and pooled probe-vs-neg, apeglm shrinkage |
| `analysis/build_master.py` | joins features, LFCs and counts into `master.pkl` |

**First pass, and why it fails**

| script | what it does |
|---|---|
| `analysis/feature_vs_lfc.py` | feature scan on the raw LFC |
| `analysis/h_nascent.py` | intron content / nascent-RNA hypothesis |
| `analysis/h_gcbias.py` | per-library GC profiles, null contrasts |
| `analysis/h_gcbias2.py` | **the 66-split label permutation** |

**Correction**

| script | what it does |
|---|---|
| `analysis/cqn.py` | per-library GC/length spline removal; builds the response |
| `analysis/scan_cqn.py` | feature scan on the corrected response |
| `analysis/probe_sets.py` | structure across the five probe sets |
| `analysis/inspect_counts.py` | raw counts for set-specific vs consistent genes |
| `analysis/batch_structure.py` | library PCA — finds the processing batch |
| `analysis/offtarget.py` | probe-membership logic + NEAT1 16-mer test |

**Hypotheses tested**

| script | what it does |
|---|---|
| `analysis/repeats.py` | RepeatMasker Alu counts by orientation, IRAlu pairs |
| `analysis/neat1_kmers.py` | 25-mers shared with NEAT1, sense vs antisense |
| `analysis/motifs.py` | all 4,096 6-mers in 3′UTRs and transcripts |
| `analysis/eclip_fetch.py` / `eclip_test.py` | ENCODE eCLIP for paraspeckle proteins + controls |
| `analysis/spatial.py` | spatial autocorrelation along chromosomes |
| `analysis/cis.py` | distance to the NEAT1 locus |
| `analysis/cis_control.py` | genome-wide 2 Mb sliding-window null |
| `analysis/cis_gcmatch.py` | GC-matched control (chr11q13 is GC 0.557 vs 0.436) |
| `analysis/abund_perm.py` | permutation on abundance, lncRNA, cis |

**Second pass (BAMs and probes)**

| script | what it does |
|---|---|
| `analysis/probe_scan.py` | parses the probe sheet, maps the 80 target sites onto NEAT1 (`work/probes80.tsv`) |
| `analysis/probe_scan_genome.py` | genome-wide scan for all 80 target sites at ≤3 mismatches, per-gene best sense/antisense hit |
| `analysis/nascent_cqn.py` | exon vs intron counts with region-level GC/length correction, 66-split permutation, cis decay, window null, HyPro concordance |
| `analysis/fig7_nascent.py` | Fig 7 |
| `analysis/run_genome_chain.sh` | unzip genome → features → probe scan → master → CQN |

Exon/intron/junction counting (featureCounts `-s 1` on SAFs built from GENCODE v39),
NEAT1 coverage profiles, the membership-vector fits, the Alu counts and the Hi-C proxy
were run inline; their outputs live in `work/` (not committed, see the notes).

**Integration and output**

| script | what it does |
|---|---|
| `analysis/final_model.py` | decomposition + leave-one-chromosome-out CV |
| `analysis/whoare.py` | characterises the replicating gene set |
| `analysis/robustness.py` | re-derives the headline results under other normalisations |
| `figs.py` | the three figures |
| `style.py` | Oded's house plotting style (`hist2d_compare`) |
| `notes/notes.js` | builds the notes document |

## Figures

| | |
|---|---|
| ![fig1](figures/fig1_gc_is_technical.png) | **Fig 1.** GC looks like the answer and then does not survive label permutation. |
| ![fig2](figures/fig2_cis_decay.png) | **Fig 2.** The response decays with genomic distance from the NEAT1 locus. |
| ![fig3](figures/fig3_what_survives.png) | **Fig 3.** Only three effects clear the sample-label permutation. |
| ![fig4](figures/fig4_neat1_profile.png) | **Fig 4.** The pulldown captures NEAT1_2 fragments at the probe sites. |
| ![fig5](figures/fig5_probe_signatures.png) | **Fig 5.** 86 genes whose five-set profile matches one probe-membership vector. |
| ![fig6](figures/fig6_offtarget_sites.png) | **Fig 6.** The batch-2 signature is cross-hybridisation of sense Alus to probe JXJ 572. |
| ![fig7](figures/fig7_nascent_cqn.png) | **Fig 7.** After GC correction the only nascent signal is cis to the NEAT1 locus. |

## Open

1. Drop JXJ 572 (and JXJ 403/406) from the probe set; screen any future design
   against RepeatMasker. Analyse `20old`/`40odd` as the clean sets meanwhile.
2. Scrambled / non-targeting probe set with the same handle. Beads-only does not
   control for annealing, which is the largest term.
3. NEAT1 knockdown or NONO/SFPQ knockdown: the cis intronic signal should survive
   if it is nascent-transcript proximity to the NEAT1 gene, and vanish if it needs
   the paraspeckle body.
4. 4C or HeLa Hi-C from the NEAT1 promoter; the GM12878 proxy adds nothing beyond
   linear distance.
5. More `neg` replicates (4-6) and a nuclear-extract input lane.
