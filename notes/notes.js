const fs = require("fs");
const d = require("docx");
const { Document, Packer, Paragraph, TextRun, HeadingLevel, Table, TableRow, TableCell,
        WidthType, ShadingType, BorderStyle, ImageRun, AlignmentType, LevelFormat,
        ExternalHyperlink } = d;

const FONT = "Arial";
const SZ = 22; // 11pt

function run(t, o = {}) { return new TextRun({ text: t, font: FONT, size: SZ, ...o }); }

// bullet level helper: Google-Docs-like glyph progression
function b(level, children, opts = {}) {
  return new Paragraph({
    numbering: { reference: "gbul", level },
    children: Array.isArray(children) ? children : [run(children)],
    spacing: { after: 0, line: 276 },
    ...opts,
  });
}
function p(children, opts = {}) {
  return new Paragraph({
    children: Array.isArray(children) ? children : [run(children)],
    spacing: { after: 120, line: 276 },
    ...opts,
  });
}
function img(path, w, h) {
  return new Paragraph({
    children: [new ImageRun({ type: "png", data: fs.readFileSync(path), transformation: { width: w, height: h } })],
    spacing: { before: 160, after: 60 },
  });
}
function cap(parts) {
  return new Paragraph({ children: parts, spacing: { after: 220, line: 276 } });
}
const BRD = { style: BorderStyle.SINGLE, size: 4, color: "000000" };
function tbl(rows, widths) {
  return new Table({
    columnWidths: widths,
    width: { size: widths.reduce((a, c) => a + c, 0), type: WidthType.DXA },
    rows: rows.map(cells => new TableRow({
      children: cells.map((c, i) => new TableCell({
        width: { size: widths[i], type: WidthType.DXA },
        margins: { top: 60, bottom: 60, left: 100, right: 100 },
        borders: { top: BRD, bottom: BRD, left: BRD, right: BRD },
        children: [new Paragraph({ children: [run(c.t, { bold: !!c.b })], spacing: { after: 0, line: 276 } })],
      })),
    })),
  });
}

const numbering = {
  config: [{
    reference: "gbul",
    levels: [0, 1, 2, 3, 4, 5].map(i => ({
      level: i,
      format: LevelFormat.BULLET,
      text: ["●", "○", "■", "●", "○", "■"][i],
      alignment: AlignmentType.LEFT,
      style: { paragraph: { indent: { left: 720 * (i + 1), hanging: 360 } },
               run: { font: FONT, size: SZ } },
    })),
  }],
};

const kids = [];
const P = x => kids.push(x);

// ============================ 1. framing ============================
P(b(0, [run("What determines paraspeckle enrichment?", { bold: true })]));
P(b(1, "Goal from Oded: work out what about a gene sets its log2FoldChange in the NEAT1 pulldown. Started from the simplest hypotheses and worked down the list."));
P(b(1, "Data is all 12 libraries now, not just the two DE tables: NEAT1_input.xlsx (gene counts, 67,928 x 12) + ColData_NEAT1.xlsx. 6 conditions x 2 reps: neg, 20old, 40old, 40odd, 40even, 80. neg is the no-probe control."));
P(b(1, "Re-ran DESeq2 myself in pydeseq2 off the raw counts so I could change the design. My MLE log2FoldChange reproduces the given CSVs at r = 1.000 on the baseMean > 10 genes, so the tables and my pipeline agree and anything new is coming from the model, not the input."));
P(b(1, "Main response I use below = all 10 probe libraries vs the 2 neg, apeglm-shrunk, baseMean > 10, primary chromosomes, chrM and NEAT1 itself dropped. n = 12,235."));
P(b(2, "Sanity: NEAT1 itself is +3.61 (top gene in the whole table), so the pulldown definitely worked. MT-ATP6 and MTATP6P1 are the most depleted, which is what you want from a nuclear body pulldown."));
P(b(2, "Annotation: the 67,928 Geneids are exactly GENCODE v39 chr_patch_hapl_scaff. v38 has 67,049 and v40 has 67,939, and v42 onward reorders chr1, so v39 is the only release that lines up 1:1 and in order. Genome is GRCh38.p13 to match. Checked GAPDH gene-span GC = 0.599793 against the UCSC API, identical."));

// ============================ 2. simple hypotheses ============================
P(p([run("H1-H4, the simple stuff (abundance, length, GC, biotype)", { bold: true })]));
P(b(0, "Spearman rho against the shrunk LFC, and separately against 40even and 40odd so I can see if it replicates:"));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "feature", b: true }, { t: "rho vs pooled LFC", b: true }, { t: "40even", b: true }, { t: "40odd", b: true }],
  [{ t: "GC, gene body" }, { t: "-0.381" }, { t: "-0.377" }, { t: "-0.326" }],
  [{ t: "GC, 100 kb around gene" }, { t: "-0.360" }, { t: "-0.357" }, { t: "-0.317" }],
  [{ t: "GC, exons" }, { t: "-0.347" }, { t: "-0.335" }, { t: "-0.305" }],
  [{ t: "log10 intron length" }, { t: "+0.298" }, { t: "+0.331" }, { t: "+0.192" }],
  [{ t: "log10 gene length" }, { t: "+0.295" }, { t: "+0.326" }, { t: "+0.192" }],
  [{ t: "log10 exonic length" }, { t: "+0.112" }, { t: "+0.113" }, { t: "+0.083" }],
  [{ t: "log10 baseMean" }, { t: "+0.028" }, { t: "+0.011" }, { t: "+0.038" }],
  [{ t: "number of exons" }, { t: "+0.046" }, { t: "+0.044" }, { t: "+0.037" }],
], [3200, 2100, 1400, 1400]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, "So GC looks like the whole answer. rho = -0.38, replicates in both halves, and it survives everything I throw at it: partial rho | log baseMean is still -0.385, it holds inside intronless genes only (-0.312, n=440) and inside genes with 5+ introns (-0.403), so it isn't an intron-content proxy."));
P(b(0, "Length is the mirror image and it is intron length specifically. Partial | GC and expression: intron length +0.152, exonic length +0.048. GC and length are themselves correlated at rho = -0.512 (isochores), and gc_exon vs gc_win100k is +0.841, so these are all one axis."));
P(b(0, "lncRNA sits above protein-coding, median LFC +0.044 vs -0.001, MWU p = 2e-41."));
P(b(0, "At this point I had written down \"GC-poor, long, intron-rich genes go to paraspeckles\" and was about to go look for a mechanism. Then I checked whether the GC axis is even real."));

// ============================ 3. the permutation ============================
P(p([run("The GC result does not survive a label permutation", { bold: true })]));
P(b(0, "The worry: GC bias is the single most common library-prep artifact, and it is a per-library property, not a per-condition one. With only 2 neg libraries against 10 probe libraries, any library-level GC drift between those two groups becomes a \"biological\" GC effect."));
P(b(0, "Per-library GC profile (log2 of that library against the mean of all 12, rho vs gene GC). These should be ~0 if there is no GC drift:"));
P(b(1, "neg_Rep1 +0.416, neg_Rep2 +0.253, 20old_Rep1 -0.302, 20old_Rep2 -0.431, 40old_Rep1 +0.353, 40old_Rep2 -0.069, 40odd_Rep1 -0.222, 40odd_Rep2 +0.194, 40even_Rep1 -0.216, 40even_Rep2 -0.300, 80_Rep1 +0.165, 80_Rep2 +0.030."));
P(b(1, "They are all over the place, and both negs happen to land on the GC-high side. That is the entire \"biology\"."));
P(b(0, "Null contrasts, where there should be no signal at all:"));
P(b(1, "neg_Rep1 vs neg_Rep2: rho(GC) = +0.273. Two replicates of the same condition, and the GC slope is already 3/4 of the real effect."));
P(b(1, "80 vs 40even, both pulldowns: rho(GC) = +0.295."));
P(b(0, "Proper test. There are C(12,2) = 66 ways to pick which 2 libraries are \"the control\". Compute rho(GC, log ratio) for every one of them and see where the true split lands."));
P(b(1, "True split (neg vs rest) rho = -0.366. Rank 16 of 66 by |rho|. One-sided p = 0.106. Null SD 0.279, range -0.606 to +0.537."));
P(b(1, "Length is the same: true +0.281, rank 15/66, p = 0.091."));
P(b(1, "Restricting the null to the 6 splits that pair the two replicates of one condition (the like-for-like nulls) does not rescue it: 20old gives +0.429, 40even +0.324, 40old -0.178, 80 -0.114, 40odd +0.011. The true split is the most negative but it is inside the spread."));
P(b(0, [run("So the strongest-looking determinant in the whole dataset is not separable from library noise. ", { bold: true }),
        run("Not that GC is proven irrelevant, just that with n = 2 controls this design cannot tell. Anything correlated with GC or length inherits the problem, and that includes Alu content, which is why I did not chase IRAlu first.")]));
P(img("fig1_gc_is_technical.png", 630, 220));
P(cap([run("Fig 1. GC content looks like the answer and then does not survive label permutation. ", { bold: true }),
       run("(a) Shrunk log2FoldChange (10 probe libraries vs 2 neg) against gene-body GC fraction, r = -0.350, n = 11,931. (b) The same statistic for all 66 ways of choosing which two libraries are the control. The true split (vertical line) is rank 16/66, one-sided p = 0.106. (c) After conditional-quantile normalisation on GC and length, the response measured in batch 1 against batch 2, r = 0.617.")]));

// ============================ 4. CQN ============================
P(p([run("Fix: CQN, then redo everything", { bold: true })]));
P(b(0, "Took out the per-library GC/length curves the way cqn/EDASeq do: for each library fit log2 CPM ~ spline(GC) + spline(log gene length) + spline(log exonic length) and keep the residual. Response is then mean(residual over 10 probe) - mean(residual over 2 neg). Residual GC association per library drops to about -0.02."));
P(b(0, "The response gets more reproducible, not less, which is the point:"));
P(b(1, "Rep A libraries vs Rep B libraries, fully independent sets: r = 0.697."));
P(b(1, "Batch 1 (20old+40odd) vs batch 2 (40old+40even+80): r = 0.617, so reliability by Spearman-Brown is about 0.76. That is the ceiling on R2 for any gene feature."));
P(b(0, "Found a batch split while doing this that matters for the design. PCA of the libraries puts {40old, 40even, 80} on one side and {neg, 20old, 40odd} on the other (PC1 = 36% of variance), and hierarchical clustering agrees."));
P(b(1, "The negs sit with 20old and 40odd. So 20old/40odd vs neg is a within-batch contrast, and 40old/40even/80 vs neg is confounded with the batch axis. I carry both separately below."));
P(b(1, "Not probe identity: 40old is the older design and still groups with 40even. 40even and 40odd are disjoint halves of the same 80 and land on opposite sides. So this is handling, not oligos."));
P(b(1, "Chased the probe-cross-hybridisation idea anyway since it would have been the cleanest artifact: 208 genes show an \"even-oligo\" pattern (up in 40even and 80, flat in 40odd), e.g. TUB at 258 CPM in 40even and 52 in neg, and 33 show the odd version, e.g. PSRC1. But they carry no more NEAT1 sequence than controls (shared 16-mers with NEAT1 sense: 46% of even-only genes vs 42% of flat controls), so they are not annealing to a NEAT1 oligo. It is the batch."));

// ============================ 5. what died ============================
P(p([run("Hypotheses that died", { bold: true })]));
P(b(0, [run("Nuclear retention. ", { bold: true }), run("ENCODE HeLa-S3 nuclear vs cytosolic polyA RNA (ENCSR000CPQ/CPP, 2 reps each, nuc:cyt reproducible at r = 0.811). rho(response, log2 nuc:cyt) = -0.032 raw, +0.051 partialled on GC/length/expression. MALAT1 sits at nuc:cyt = 5.6 and has LFC -0.16. Being nuclear does not get you into a paraspeckle.")]));
P(b(0, [run("Inverted Alus in the 3'UTR, the textbook model. ", { bold: true }), run("Built it properly off RepeatMasker: Alu counts split by orientation relative to the gene, sense x antisense pair counts, inverted pairs within 2 kb, per region. Raw rho for 3'UTR IRAlu is +0.057, and genes with a 3'UTR IRAlu pair do have a higher median (+0.031 vs +0.003, p = 2e-10) - but after CQN it falls to +0.045 and it tracks the GC/length axis. Only 742 of 12,235 genes have one at all, so it cannot be the general rule here even if it is real for individual transcripts like NICN1 or CTN-RNA.")]));
P(b(0, [run("A sequence motif in the 3'UTR. ", { bold: true }), run("Scanned all 4,096 6-mers as density per kb in 3'UTRs (n = 10,221) and in whole canonical transcripts, scoring each against batch 1 and batch 2 separately. Best consistent 6-mer is GTTATC at rho = +0.040. Nothing. In particular no C-rich/HNRNPK signal (the Jacq et al. 15-mer has a 5' C stretch), no UG repeat for TDP-43, no AG-rich for the West et al. shell.")]));
P(b(0, [run("Sequence similarity to NEAT1. ", { bold: true }), run("Exact 25-mers shared with NEAT1 in sense orientation (probes would anneal) vs antisense (would base-pair with the lncRNA). 1,376 genes share a sense 25-mer, rho = +0.077; antisense rho = +0.036. The small sense > antisense gap is consistent with a little probe cross-reaction but it is tiny and it is Alu-driven - NEAT1 itself is full of L1 and Alu.")]));
P(b(0, [run("RBP binding. ", { bold: true }), run("ENCODE eCLIP peaks for NONO (K562), SFPQ, FUS x2, TARDBP x2, HNRNPK x2, MATR3 x2, HNRNPU x2, EWSR1, TAF15, AKAP8L, ZC3H11A, plus PTBP1/U2AF2/SRSF1/SUGP2 as non-paraspeckle controls. Peak density per kb, partialled on length and expression. Every single one is negative, the strongest being TARDBP_K562 exons at -0.067, and the paraspeckle proteins are indistinguishable from the controls (median partial rho -0.028 vs -0.044). Genes bound by abundant RBPs are slightly depleted, which is probably just that well-covered transcripts are the ones that get peaks.")]));
P(b(0, [run("Genomic position / compartment. ", { bold: true }), run("Distance to telomere looked good raw (rho = +0.172) but goes to +0.005 once GC and length are in the model, so it was the isochore again. Decisive version: spatial autocorrelation of the response between gene pairs on the same chromosome, binned by separation from 0.1 to 50 Mb, against a within-chromosome permutation. Real r never exceeds +0.011 at any separation and the permuted baseline is +0.00x. Neighbouring genes do not share a response.")]));
P(b(1, "That one negative kills the whole class at once - LADs, A/B compartment, speckle proximity, replication timing are all megabase-scale, so if any of them drove this the autocorrelation would be obvious."));
P(b(0, [run("Abundance. ", { bold: true }), run("After CQN there is a monotone trend, median response +0.041 in the lowest expression decile down to -0.049 in the highest. Ran it through the same 66-split permutation: rho = -0.081, rank 21/66, p = 0.121. Not real either. Glad I checked, I nearly wrote this one up.")]));

// ============================ 6. what survives ============================
P(p([run("What survives the permutation", { bold: true })]));
P(b(0, "Ran the 66-split test on everything, so the bar is the same for all of them. Floor on p is 1/66 = 0.015."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "effect", b: true }, { t: "true split", b: true }, { t: "rank", b: true }, { t: "p", b: true }],
  [{ t: "lncRNA minus everything else" }, { t: "+0.122" }, { t: "1/66" }, { t: "0.015" }],
  [{ t: "antisense/divergent minus rest" }, { t: "+0.137" }, { t: "1/66" }, { t: "0.015" }],
  [{ t: "within 2 Mb of NEAT1 minus rest" }, { t: "+0.103" }, { t: "1/66" }, { t: "0.015" }],
  [{ t: "GC" }, { t: "-0.366" }, { t: "16/66" }, { t: "0.106" }],
  [{ t: "gene length" }, { t: "+0.281" }, { t: "15/66" }, { t: "0.091" }],
  [{ t: "abundance" }, { t: "-0.081" }, { t: "21/66" }, { t: "0.121" }],
], [3900, 1500, 1200, 1200]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, "Three things, and they are the three maximally significant results the design can produce."));
P(b(1, "lncRNA class, +0.124 mean difference. Independent of the NEAT1 neighbourhood (+0.126 with chr11 excluded). Among the 212 genes that replicate in both batches, 26% are lncRNA against 9% background and 13% carry an -AS1/-DT/LINC name against 4% background."));
P(b(1, "The antisense/divergent effect is mostly inside the lncRNA effect - within lncRNAs the extra bump is +0.041, p = 0.18 - so I treat it as one thing."));
P(b(1, "Cis-proximity to the NEAT1 locus, +0.100 overall and +0.127 if you use protein-coding genes only, so it is not the lncRNA effect in disguise."));
P(b(0, "The cis one is the result I believe most, because it has a shape and a proper spatial null:"));
P(b(1, "Decay with radius: +0.173 within 0.5 Mb (n=30), +0.099 within 2 Mb (n=93), +0.060 within 3 Mb, +0.030 within 10 Mb, genome mean 0.000. 95% bootstrap CI excludes 0 at 0.5, 2 and 3 Mb."));
P(b(1, "Slid a 2 Mb window across the whole genome and kept the 55 windows holding 60-160 genes. The NEAT1 window is the top one. Only 1.8% of windows beat it, and the next three best are also chr11 at 66.2, 67.2 and 64.2 Mb - the same neighbourhood."));
P(b(1, "Leave-one-gene-out on the 93 genes: effect stays between +0.081 and +0.107, so it is not two or three outliers."));
P(b(1, "Partial replication of Yap et al. 2022 HyPro-seq: PC is at the 96th percentile and CCDC57 at the 88th; SF3B2, which was their negative, is at the 15th. NAA40 and EML3 do not come along."));
P(b(0, [run("The honest problem with the cis result, and why I still believe it. ", { bold: true }),
        run("It is not visible in the delivered DE tables at all - median LFC near NEAT1 is -0.03 for 80, -0.18 for 40even, -0.21 for 20old, i.e. the wrong way. It only appears after CQN. The reason is that chr11q13 is one of the most GC-rich neighbourhoods in the genome (median gene GC 0.557 against 0.436 genome-wide), so the technical GC axis buries it. That makes the result entangled with the correction, and GC over-correction would produce exactly this, so it needs a GC-matched control, not a genome-wide one.")]));
P(b(1, "Across the 48 windows with median GC > 0.50, the NEAT1 window is rank 1/48, and chr11 66.2 Mb is rank 2. The other GC-rich windows (chr16, chr17, chr19q13, chr8q24) are scattered around zero: window GC vs window effect is only rho = +0.151, nowhere near enough to make +0.10."));
P(b(1, "Gene-by-gene matching: pair each of the 93 window genes with a non-window gene of the same GC (within 0.015), 2000 draws. Difference +0.103, 95% CI [+0.043, +0.162], p = 0.002. Matching on GC and length and expression together: +0.106, CI [+0.045, +0.162], p = 0.001."));
P(b(1, "Inside the window GC runs the other way (rho = +0.116 against y), which it would not if this were leftover GC trend."));
P(b(0, "Checked the normalisation isn't doing the work. Swapped the splines for a crude median-centre within GC x length bins and re-ran the 66-split permutation at four settings (8x8, 12x12, 10x10 bins; min count 2, 5, 10). cis ranks 1/66 and lncRNA ranks 1/66 in every one; GC ranks 32-66/66 in every one. With no correction at all, lncRNA is still 1/66 but cis is 50/66, which is the masking above."));
P(img("fig2_cis_decay.png", 630, 220));
P(cap([run("Fig 2. The response decays with genomic distance from the NEAT1 locus. ", { bold: true }),
       run("(a) Mean CQN response for genes within r Mb of NEAT1 (chr11:65.43 Mb), 95% bootstrap intervals, dashed line is the genome mean. (b) The same 2 Mb window statistic computed at every position genome-wide, keeping windows with 60-160 genes; the NEAT1 window (vertical line) is 1 of 55. (c) Response along chr11 with a 4 Mb running mean; dotted line is NEAT1.")]));
P(img("fig3_what_survives.png", 630, 196));
P(cap([run("Fig 3. Only three effects clear the sample-label permutation. ", { bold: true }),
       run("(a) lncRNA minus non-lncRNA mean response, for all 66 two-vs-ten splits; the true split is the most extreme of the 66. (b) The same for genes within 2 Mb of NEAT1. (c) Every hypothesis on one axis; dashed line is p = 0.05 and the attainable floor is 1/66 = 0.015.")]));

// ============================ 7. hypothesis ============================
P(p([run("Where I land", { bold: true })]));
P(b(0, [run("Hypothesis: what gets labelled is set by where the transcript is made and how long it stays on chromatin, not by anything in the mature RNA.", { bold: true })]));
P(b(1, "Paraspeckles nucleate on nascent NEAT1 at the NEAT1 locus itself. If the labelling radius is short - ARTR-seq is about 45 nm and HyPro is comparable - then what you capture is whatever is physically there: NEAT1, nascent transcripts of neighbouring genes on chr11, and the chromatin-tethered transcripts that linger near their own locus. Those are disproportionately lncRNAs and divergent/antisense transcripts, which is exactly the class that comes out."));
P(b(1, "It explains all three survivors with one mechanism, and it explains the negatives too: there is no motif, no IRAlu requirement, no NONO/SFPQ/TDP-43 binding signature, because nothing is recognising the transcript. It is proximity."));
P(b(1, "It also explains the shape - a decay over ~2-3 Mb centred on the locus, with no broader spatial autocorrelation, is what you get from one nucleation site rather than from a compartment."));
P(b(0, [run("Caveat I cannot get around with this design. ", { bold: true }),
        run("The response is highly reproducible (reliability 0.76) but the three surviving features together give a leave-one-chromosome-out CV R2 of only 0.022. So 97% of the reproducible signal is gene-specific and unexplained by anything I measured. Some of that is real paraspeckle biology on individual transcripts. But some of it is almost certainly the capture chemistry: the neg control is no-probe, so it controls for the beads but not for hybridisation capture itself, and any transcript that sticks to an oligo-loaded bead scores as enriched reproducibly forever. Yap et al. used a scrambled probe set for exactly this reason.")]));

// ============================ 8. next ============================
P(p([run("What I want to do next", { bold: true })]));
P(b(0, "Ask Fei lab for a scrambled / non-targeting probe control, or a probe set against an unrelated abundant nuclear lncRNA. Without it we cannot separate \"near a paraspeckle\" from \"sticks to a capture oligo\", and that is currently the largest term."));
P(b(0, "More neg replicates. Two is why the GC question is unanswerable - with 4-6 negs the permutation null tightens enough that a real GC effect of rho = -0.37 would clear it easily."));
P(b(0, "Intron vs exon counts per gene, the Wu et al. Group A/B split. This is the single best test of the hypothesis above: if the signal is nascent and chromatin-proximal, intronic enrichment should beat exonic enrichment, and it should do so hardest near the NEAT1 locus. I have the three BAMs but they are 477-590 MB and over the staging limit, so I need them split or a featureCounts run with -O on an intron SAF."));
P(b(0, "Where the probes sit on NEAT1_2. If the two halves tile the middle vs the two ends, 40even and 40odd are sampling the core and the shell separately (West et al. core-shell, 5' and 3' ends in the shell, middle in the core, about 110 nm apart), which would make the even/odd difference interpretable rather than a nuisance. Also need to know whether any probe falls in the first 3.7 kb shared with NEAT1_1."));
P(b(0, "Hi-C contact frequency with chr11:65.43 Mb as a predictor, in place of linear distance. Linear distance already works out to 2-3 Mb; contacts would test the trans part and would be the direct version of the hypothesis."));
P(b(0, "Reporter: same promoter, same locus, swap the 3'UTR between a top gene (EMSY-DT, CCDC88B, TMEM9B-AS1) and a flat control, run through the same pulldown. If localisation is positional and not sequence-encoded, swapping the UTR should do nothing - which is the prediction that would actually falsify this."));

// ============================ 9. files ============================
P(p([run("Files", { bold: true })]));
P(b(0, "deseq_run.py - pydeseq2, per-condition and pooled probe-vs-neg, with apeglm shrinkage"));
P(b(0, "cqn.py - per-library GC/length spline removal, builds the response"));
P(b(0, "h_gcbias2.py, abund_perm.py - the 66-split label permutation"));
P(b(0, "repeats.py, neat1_kmers.py, motifs.py, eclip_fetch.py - the feature sets that failed"));
P(b(0, "cis.py, cis_control.py, spatial.py - the positional tests"));
P(b(0, "figs.py, style.py - figures above, same house style"));
P(b(0, "top_replicating_genes.tsv - the 212 genes that replicate in both batches"));

// ============================ 10. second pass: the raw data ============================
P(p([run("Second pass (16 Nov): went back to the BAMs and the probe table", { bold: true })]));
P(b(0, "Everything above was done off the two DE tables. Jingxuan's folder also has the 12 deduplicated STAR BAMs, the DESeq2 inputs, a box note describing the five probe sets, and two probe-position sheets. Went through all of it before adding any new hypothesis, because several of the open questions in \"what I want to do next\" are answerable straight from these files."));
P(b(1, "Box note (10 Sep): 20old = 20 probes over the whole NEAT1, 40old = 40 over the whole thing, 40odd = the 40 probes in the odd-numbered regions, 40even = the even regions, 80 = 40odd + 40even. So odd/even is not alternating oligos, it is alternating ~2 kb regions of NEAT1_2."));
P(b(1, "Probe sheet (2026_08 batch): 80 probes in 10 regions x 8, each a 20-nt target-complementary part plus a common 35-nt 3' tail. Mapped every 20-mer back onto NEAT1 (chr11:65,422,774-65,445,540): all 80 hit exactly once, sense, between 3,846 and 21,577 nt. Nothing in the first 3.7 kb, so NEAT1_1 is never targeted directly, and nothing in the last ~1.2 kb."));
P(b(1, "JXJ 401-420 (16 probes) = 20old. 40old = those + JXJ 535-576 (24). JXJ 783-822 (40) are the new design. Odd regions 1,3,5,7,9 hold 40odd, even regions hold 40even. Two probes (572, 810) are annotated as really sitting in the neighbouring region; used the corrected assignment."));
P(b(1, "So every probe has one of six set-membership vectors over (20old, 40old, 40odd, 40even, 80): {1,1,1,0,1}, {1,1,0,1,1}, {0,1,1,0,1}, {0,1,0,1,1}, {0,0,1,0,1}, {0,0,0,1,1}. This turns out to be the key to the whole batch problem, below."));
P(b(1, "Libraries: single-end, 100 nt after trimming, UMI-deduplicated, rRNA pre-filtered, unique mappers only (STAR --outFilterMultimapNmax 1), 3.9-8.0 M mapped reads after dedup. Stranded, read = transcript strand (GAPDH 8,794 fwd : 0 rev)."));
P(b(1, "Cell line: the raw reads contain HPV18 E6/E7 (1,066 sense reads per 4 M in neg_Rep1, zero antisense), no chrY, no XIST, CDKN2A high. HeLa. Same line as Yap et al. 2022, which helps later."));
P(b(1, "The delivered counts are whole-gene-span counts. featureCounts -s 1 on the GENCODE v39 gene spans reproduces NEAT1_input.xlsx exactly (67,928 x 12, zero differences), whereas exon-only counting gives 5.2 M assigned reads for neg_Rep1 instead of 7.0 M. So every LFC in the first pass mixes intronic and exonic reads, 27-33% of assigned reads are intronic, and that is where the gene-length / intron-length association came from. It also means I can now do the intron-vs-exon test directly."));

// ============================ 11. NEAT1 itself ============================
P(p([run("NEAT1 itself: the capture works on RNA fragments at the probe sites", { bold: true })]));
P(b(0, "Coverage along NEAT1 in 100-bp bins, CPM-normalised, all 12 libraries."));
P(b(1, "neg: 105 CPM/bp over the first 3.7 kb (the NEAT1_1 region), 15 over 3.8-21.6 kb, 31 over the 3' end. About 6x more NEAT1_1 than NEAT1_2 in HeLa total RNA, which is the known picture."));
P(b(1, "Any probe set: flat, ~300-370 CPM/bp over the whole 22.7 kb. Body enrichment log2 4.5-6.5, but the first 3.7 kb only log2 1.3, i.e. the 5' region comes along only as the 5' end of NEAT1_2 molecules. NEAT1_1 is not co-captured. If this were a labelling of everything inside a paraspeckle, or a pulldown of intact paraspeckle contents, the NEAT1_1 that is in them would come along too."));
P(b(1, "40odd vs 40even along NEAT1: log2(40odd/40even) oscillates with region parity, +0.45, -0.46, +0.77, -0.64, +1.10, -1.22, +0.29, -1.42, +1.50, -1.41 for regions 1-10. Perfect alternation, 2-3 fold. 20old against 80 does the same: its enrichment peaks over 8-12 kb and 17-20 kb, which is exactly where the 16 JXJ 4xx probes sit."));
P(b(1, "Toy model: fragment the RNA to length L, keep fragments that contain a probe site plus 10% background, predict the odd/even profile. r = 0.77 at L = 200-400 nt, 0.63 at 1 kb, 0.10 at 2 kb. The fragments are a few hundred nt."));
P(b(0, [run("What this says about the method. ", { bold: true }), run("The RNA is fragmented to a few hundred nt and fragments carrying a probe site are what gets pulled down, with sub-kb resolution along the RNA. That is hybridisation capture of fragmented RNA (ChIRP/RAP-like), not a proximity label with a radius. So a non-NEAT1 fragment has exactly three ways in: (a) it anneals to one of the 80 oligos itself, (b) it is crosslinked or base-paired to a NEAT1 fragment, (c) it sticks to the beads. neg controls for (c) only. (a) and (b) are not separable by neg, but (a) has a signature: it is probe-specific.")]));
P(img("fig4_neat1_profile.png", 630, 220));
P(cap([run("Fig 4. The pulldown captures NEAT1_2 fragments at the probe sites. ", { bold: true }),
       run("(a) Coverage along NEAT1 (100-bp bins, CPM per bp) in neg (grey) and 80 (black); dotted line is the NEAT1_1 3' end at 3.7 kb. (b) log2(40odd / 40even) along NEAT1 with the odd-region probes ticked on top and the even-region probes below. (c) log2(probe set / neg), 500-bp running mean, for 20old, 40old and 80; ticks are the 16 JXJ 4xx probes that make up 20old.")]));

// ============================ 12. the batch is an Alu probe ============================
P(p([run("The \"batch\" was never a batch: JXJ 572 is an Alu probe", { bold: true })]));
P(b(0, "Membership logic. If a gene is captured because its fragment anneals to oligo P, it is enriched in exactly the sets that contain P. A gene that is near a paraspeckle is enriched in all five sets, give or take efficiency (NEAT1 itself is +3.3 to +3.7 at the exon level in every set). Fit each gene's five exon-level log2(set/neg) values to the six membership vectors; keep genes with contrast > 1 log2, R2 > 0.8. 86 genes. Shuffling the five set labels within gene gives 0.7 genes per shuffle."));
P(b(1, "79 are {40old, 40even, 80}, i.e. the JXJ 5xx even-region class (14 probes), which is also exactly the batch split from the first pass. 7 are not: PSRC1, MCU, KCNT2, PIEZO2 are {40odd, 80} only (PSRC1 is +3.3 in 40odd, +2.9 in 80, +0.1 to +0.4 in the other three), TUB is {40even, 80} only (+3.2 / +2.8 vs -0.1), MIB1 {40old, 40odd, 80}, MRPL51 {20old, 40old, 40even, 80}. No handling batch can produce \"up in 40odd and 80, flat in 20old, 40old and 40even\". Those are oligos."));
P(b(1, "They are exon effects: for the 86, exon log2 in the sets that contain the matching probes is +1.57 (median), in the other sets -0.07; intron +0.40 vs +0.06. Mature RNA is being captured, which is what annealing looks like."));
P(b(0, [run("Found the sequences. ", { bold: true }), run("Pulled the read pile-ups in the matching set and scanned them against all 80 target sites. TUB: 558 reads in 40even vs 6 in 40odd on a 200-bp bin at chr11:8,104,844 that carries the JXJ 806 target site with 2 mismatches in 20 (JXJ 806 is a new even-region probe, so {40even, 80} is the right vector). PSRC1: JXJ 818 site, 4 mismatches, 99 vs 1. MCU: JXJ 815, 3 mismatches, 130 vs 17. And every one of the batch-2 genes I looked at is the same probe: MAP3K13 chr3:185,292,341 JXJ 572 site with 1 mismatch (114 vs 1 reads), SIRT7 JXJ 572 1 mismatch (158 vs 3), DHRS4-AS1 JXJ 572 2 mismatches (135 vs 2).")]));
P(b(0, [run("JXJ 572 sits in an Alu. ", { bold: true }), run("RepeatMasker on NEAT1: the JXJ 572 target (position 16,760) is inside an AluSz6 in the same orientation as NEAT1. The target AAATTAGTCAGGCATGGTGG is 3 mismatches from the Alu consensus AAATTAGCCGGGCGTGGTGG (antisense: 10). No other probe is within 6 mismatches of the consensus; 17 probes sit in old L1 fragments and JXJ 814 in a MIR, none of which are young enough to cross-hybridise. So one oligo in the 40old/40even/80 sets anneals to every transcript carrying a sense-oriented Alu, and the odds of a transcript carrying one scale with its Alu count.")]));
P(b(1, "Of the 79 batch-2 signature genes, 78 (99%) carry a sense exonic Alu against 43% of all tested genes and 14% of the other 7 signature genes. Median 3 sense exonic Alus vs 0."));
P(b(1, "Genome-wide it is a dose curve. Mean exon log2({40old,40even,80} / {20old,40odd}) by number of sense exonic Alus: 0: -0.044 (n=5,838), 1: -0.006, 2-3: +0.060, 4+: +0.125 (n=654). Antisense-only Alus: flat to negative at every count. Of all C(10,4) = 210 ways of choosing which 4 probe libraries are \"batch 1\", the true choice gives the largest sense-Alu contrast (rank 1/210); the antisense contrast ranks 188/210."));
P(b(1, "And the batch axis vanishes once Alu-carrying genes are removed. Correlation structure of the per-library log ratios: all genes, mean r within batch +0.11, between batches -0.30, and clustering splits {20old, 40odd} from {40old, 40even, 80}. Genes with no sense exonic Alu: -0.04 / -0.17 and the clustering collapses to replicate pairs. Genes with 2+ sense exonic Alus: +0.36 / -0.51. The \"batch\" is sets-with-JXJ-572 vs sets-without."));
P(b(0, [run("Genome-wide scan, to close it. ", { bold: true }), run("Scanned GRCh38 for all 80 target sites in both orientations at up to 3 mismatches (12-mer seed + Hamming). JXJ 572 has sense-strand sites within 2 mismatches in 10,302 genes; the next most promiscuous probe, JXJ 403 (in an L1), has 265, and the other 78 have 4-45. Of the 79 batch-2 signature genes, 59 carry a JXJ 572 site within 3 mismatches (51 within 1) and the remaining 20 all carry a sense exonic Alu that matches at 4+. Across all expressed genes, exon log2({40old, 40even, 80} / {20old, 40odd}) by best exonic JXJ 572 site: 0 mismatches +0.77 (n=7), 1 mismatch +0.22 (n=267), 2 mismatches +0.03 (n=100), 3 mismatches -0.01, no site -0.04 (n=9,813); fraction of genes above 2-fold 29%, 14%, 9%, 3%, 0.5%. One oligo, one dose curve.")]));
P(b(0, [run("Things in the first pass this overturns. ", { bold: true }), run("The 40old/40even/80 vs neg contrast was never confounded with handling, it was confounded with an Alu probe, which is worse for mature-RNA features and irrelevant for intronic ones. TMEM9B-AS1 (20old +0.89, 40old +2.94, 40odd +0.63, 40even +2.80, 80 +2.48, 4 sense exonic Alus) and EMSY-DT (-0.24, +2.81, +0.28, +2.59, +2.36, 2 Alus), two of the three genes I proposed for the reporter, are JXJ 572 captures. The \"208 even-oligo genes carry no more NEAT1 16-mers than controls\" test missed all of this because a 20-mer with 1-3 mismatches need not share a 16-mer.")]));
P(img("fig6_offtarget_sites.png", 630, 220));
P(cap([run("Fig 6. The batch-2 signature is cross-hybridisation of sense Alus to probe JXJ 572. ", { bold: true }),
       run("(a) Mean exon log2({40old, 40even, 80} / {20old, 40odd}) by number of exonic Alu elements in the sense (black) or only the antisense (grey) orientation, with s.e.m.; true-split rank among the 210 ways of choosing 4 \"batch 1\" libraries. (b) Coverage along TUB in 40even, 40odd and neg; shaded bar is the JXJ 806 target site (2 mismatches). (c) The same for MAP3K13 and the JXJ 572 site (1 mismatch).")]));
P(img("fig5_probe_signatures.png", 630, 215));
P(cap([run("Fig 5. Probe-set signature genes. ", { bold: true }),
       run("(a) Exon log2(set / neg) for the 86 genes whose five-set profile fits one membership vector (contrast > 1 log2, R2 > 0.8), sorted by the vector. (b) The six probe classes and the sets each belongs to. (c) Five examples, one per class: PSRC1 and TUB are the new-design classes, DHRS4-AS1 the JXJ 572 class.")]));

// ============================ 13. nascent RNA directly ============================
P(p([run("Nascent RNA, tested directly: intron vs exon", { bold: true })]));
P(b(0, "Counted exon-union and intron reads per gene separately (featureCounts -s 1; intron = gene span minus the union of same-strand exons of any gene). 8,912 genes with enough reads of both kinds. This is the Wu et al. Group A/B test I asked for in the first pass."));
P(b(0, "Raw, it looks great: median exon log2(probe/neg) -0.15, intron +0.09, intron minus exon +0.23 and positive for 76% of genes; holds in every library; near NEAT1 it is +0.45. 66-split rank 1/66 genome-wide. I nearly stopped here."));
P(b(0, "Then the same GC worry as before, but sharper: introns are AT-rich and the negs are the two most GC-high libraries, so intron-over-exon is exactly what the GC artifact produces too. Two GC-free checks:"));
P(b(1, "Reads crossing an exon-intron boundary unspliced vs reads spliced across the same boundary (same loci, same sequence). Unspliced fraction 5.2-5.5% in both negs, 5.8-7.1% in 8 of 10 pulldown libraries, but 5.1-5.2% in both 80 libraries. 66-split rank 5/66, p = 0.08. Near NEAT1 vs elsewhere on this statistic: rank 36/66, nothing (but only 41 near genes have junction reads)."));
P(b(1, "Region-level CQN: for each library fit log2 CPM ~ spline(GC) + spline(log length) separately for the exon part and the intron part of each gene, keep residuals, response = mean residual over 10 probe minus mean over 2 neg. Residual GC association drops to about -0.01 for both region types."));
P(b(0, [run("After the correction the genome-wide intron excess is gone completely. ", { bold: true }), run("Median corrected intron minus exon -0.011, fraction positive 0.486, 66-split rank 56/66. So \"the pulldown is enriched for unspliced RNA genome-wide\" was the GC axis again, in a new costume. The unspliced-junction statistic (which has no GC confound) agrees that whatever is there is small and absent in the 80 set. The per-library intron fraction tracks sequencing depth (rho = +0.85 across the 10 pulldowns), not NEAT1 capture efficiency (+0.30), so what nascent component exists looks like prep-to-prep chromatin carry-over, not a property of genes.")]));
P(b(0, [run("What survives is the cis part, and it is intronic. ", { bold: true }), run("Corrected intron response for genes within 2 Mb of NEAT1 minus the rest: +0.267, rank 1/66 (null -0.19 to +0.27). Exon response for the same genes: +0.079, also rank 1/66 but a third the size. Restricted to Alu-free, non-signature genes: intron +0.241 rank 1/66, exon +0.067 rank 2/66. Protein-coding only: intron +0.233, exon +0.053. 39 of the 59 genes have a positive intron response; leave-one-out range +0.233 to +0.277.")]));
P(b(1, "It is in every probe set, including the two that have no nascent signal genome-wide: 20old +0.20, 40old +0.34, 40odd +0.16, 40even +0.38, 80 +0.26 (near-minus-rest, intron); every single library is +0.14 to +0.42. The exon version is +0.04 to +0.10 in each set."));
P(b(1, "Shape: intron +0.50 within 0.5 Mb (n=17), +0.22 at 0.5-1 Mb, +0.15 at 1-2 Mb, then -0.03, -0.13, +0.07, +0.07 and -0.01 beyond 20 Mb. Exon: +0.18 within 0.5 Mb and nothing after 1 Mb. Sliding a 2 Mb window across all chromosomes (74 windows with 40-160 genes): chr11 65.2, 66.2, 64.2 and 67.2 Mb are the top four, i.e. the NEAT1 window and its three neighbours, then chr17 5.6 Mb at +0.14."));
P(b(1, "Top genes by corrected intron response within 2 Mb: VEGFB +1.55 (exon +0.12), SCYL1 +1.39 (exon -0.15), VPS51 +1.06, DPF2 +0.90, FOSL1 +0.85, EIF1AD +0.84 (exon -0.32), RAD9A, MAP4K2, PLCB3, MUS81, BRMS1. These are ordinary housekeeping genes whose introns come down with NEAT1 and whose mature mRNAs do not."));
P(b(1, "Not NEAT1 read-through. NEAT1 transcription does run past the annotated 3' end: + strand reads in the first 20 kb downstream are enriched log2 +2.3 to +2.7, then nothing (+0.05 at 30-40 kb, -0.2 to +0.1 from 60 kb on, MALAT1 at +50-60 kb is -0.19). A read-through artifact would only touch + strand genes downstream. The cis intron effect is upstream +0.23 (n=24) and downstream +0.29 (n=35), + strand +0.28 (n=38) and - strand +0.23 (n=21), and +0.25 over the 37 genes that are not + strand downstream. VEGFB, the top gene, is 1.2 Mb upstream."));
P(b(0, "Reproducibility of the corrected responses between the two independent library halves: exon r = 0.67, intron r = 0.50, intron-minus-exon r = 0.56."));
P(img("fig7_nascent_cqn.png", 630, 220));
P(cap([run("Fig 7. After GC correction the only nascent signal is cis to the NEAT1 locus. ", { bold: true }),
       run("(a) Corrected exon response against corrected intron response per gene, n = 8,912. (b) Mean corrected response for genes within r Mb of NEAT1, intron (black) and exon (grey), 95% bootstrap intervals; dashed lines are the genome means. (c) 66-split permutation for the contrasts named; black is the true split, grey the other 65, the rank is printed.")]));

// ============================ 14. lncRNA, Yap ============================
P(p([run("The lncRNA effect, re-examined", { bold: true })]));
P(b(0, "It is an exon effect, not an intron effect: lncRNA minus other, corrected exon +0.115 rank 3/66; intron +0.000 rank 35/66. So lncRNAs are not coming down as nascent transcripts."));
P(b(0, "lncRNA exons are Alu-rich (57% carry a sense exonic Alu vs 43% of mRNAs), so part of the first-pass lncRNA effect was JXJ 572. Removing every gene with a sense exonic Alu and every signature gene: lncRNA minus protein-coding, corrected exon, +0.068, rank 9/66, p = 0.14. Raw (uncorrected) the same contrast is +0.154, rank 3/66, and it is the same size in the sets with JXJ 572 (+0.15) and without (+0.16), so it is not the Alu probe, but after both corrections it is no longer a clean result."));
P(b(1, "By name class, Alu-free genes, raw exon: -DT +0.14 (n=7), unnamed lncRNA +0.05 (81), -AS +0.04 (29), LINC -0.17 (18), SNHG -0.03, protein-coding -0.18. The divergent/antisense/unannotated class is still the one above the mRNAs, and the intergenic LINCs are below them. I keep this as suggestive and nothing more."));
P(b(0, [run("Yap, Chung and Makeyev 2022 (HyPro-seq on NEAT1, same HeLa). ", { bold: true }), run("Their list of 267 NEAT1 targets (DESeq2 vs an enzyme-only, no-probe control) reads like a description of the cis effect above: 121 of 267 are on chr11, \"significant clusters of NEAT1 target genes mapped to a ~16 Mb region on the q-arm of chr11 comprising the NEAT1 locus itself\"; targets have higher intron retention than Pol II-matched controls; they interpret the transcripts as \"likely newly synthesized and retained in the vicinity of their transcription sites\". Gene-by-gene concordance here is weak: 65 of their targets pass my filters, corrected intron response median +0.05 vs -0.02 (MWU p = 0.27), exon +0.02 vs 0.00 (p = 0.10), and the 37 off-chr11 targets show nothing. So the two methods agree on the neighbourhood and not on individual genes, which is what you expect if both are picking up a small cis effect with different noise.")]));
P(b(0, "Hi-C. Only a GM12878 proxy was reachable (4DN HeLa needs a login). Coverage-normalised observed/expected contact between each chr11 gene bin and the NEAT1 bin at 250 kb adds nothing beyond linear distance: in a joint model of log distance and log O/E the O/E term has p = 0.4-0.7 for intron, exon and intron-minus-exon. Wrong cell line, so this only says the proxy does not help; it needs HeLa Hi-C or a 4C from the NEAT1 locus."));

// ============================ 15. where I land now ============================
P(p([run("Where I land now", { bold: true })]));
P(b(0, [run("Hypothesis (revised): nothing in this dataset is enriched because it is in a paraspeckle. The pulldown captures NEAT1_2 fragments at the 80 probe sites; everything else that comes down is either (i) mature RNA annealing directly to one oligo, dominated by sense-Alu transcripts on JXJ 572, or (ii) a small, GC-robust, intronic enrichment of genes transcribed within ~1-2 Mb of the NEAT1 locus. There is no sequence-encoded targeting of mature mRNAs, no genome-wide nascent-RNA enrichment, and the GC/length/abundance axes are technical.", { bold: true })]));
P(b(1, "The strongest statement I can make, and I have checked it every way I can: no transcript other than NEAT1 is enriched more than 2-fold at the exon level in all five probe sets. Three genes clear 1.7-fold (an unnamed chr22 lncRNA, CMTM6, HIC2), none near NEAT1, none with a story. If paraspeckle residents like CTN-RNA, NICN1 or the IRAlu mRNAs were being co-captured with the NEAT1 body, they would be in every set; they are in none. The capture is at the fragment level (Fig 4), which is why: a fragment of a resident RNA has no probe site, and the crosslink to NEAT1 that would carry it along is evidently not what this prep preserves."));
P(b(1, "(i) is now proven rather than inferred: the membership vectors (Fig 5), the pile-ups on the exact target sites (Fig 6b,c), the Alu dose curve (Fig 6a), the genome-wide site scan, and the collapse of the \"batch\" when Alu genes are removed all point at the same oligo. It accounts for the batch split, the 86 signature genes, TMEM9B-AS1 and EMSY-DT, and most of the first-pass lncRNA effect."));
P(b(1, "(ii) is the one piece of biology. It is rank 1/66 before and after GC correction, in Alu-free genes, in protein-coding genes only, in each of the five sets and in each of the ten libraries, it decays over ~1-2 Mb with the right shape, it is the top 2 Mb window in the genome together with its three chr11 neighbours, and it is intronic, with mature mRNAs of the same genes barely moving (+0.08). That is nascent transcripts of NEAT1's neighbours coming down with NEAT1. It is also what Yap et al. saw with an orthogonal method in the same cells (chr11q clustering, intron retention, \"retained in the vicinity of their transcription sites\")."));
P(b(1, "Mechanistically (ii) does not need a paraspeckle either. NEAT1 is transcribed at chr11:65.42 Mb and paraspeckles sit on the locus; nascent transcripts of genes in the same ~1-2 Mb neighbourhood are physically there, and a NEAT1 fragment crosslinked to chromatin or to a neighbouring nascent transcript carries that transcript's intron down with it. The signal is a map of what is near the NEAT1 gene, not of what is in the paraspeckle body."));
P(b(0, [run("What I am not claiming. ", { bold: true }), run("The lncRNA exon effect is +0.07 and p = 0.14 once Alu genes are out and GC is corrected; I carry it as a lead, not a result. The genome-wide unspliced-RNA excess is small (p = 0.08), absent in the 80 set and tracks depth, so I read it as chromatin carry-over. And the cis effect is +0.27 log2 over 59 genes: real, reproducible, and small, which is the honest size of \"paraspeckle localisation\" signal in a hybridisation-capture experiment with a bead-only control.")]));

// ============================ 16. next ============================
P(p([run("What I want to do next", { bold: true })]));
P(b(0, "Drop JXJ 572 from the probe set, or at minimum analyse 20old and 40odd (which lack it) as the clean sets. Also drop JXJ 403 and JXJ 406 (the other two with hundreds of genomic sites). Any future NEAT1 probe design should be screened against RepeatMasker; a probe in an Alu is a transcriptome-wide capture reagent."));
P(b(0, "The control that would settle (i) vs (ii) for good is a scrambled / non-targeting probe set with the same handle, run through the same prep. Beads-only does not control for annealing, and I have now shown that annealing is the largest term."));
P(b(0, "Test (ii) as a locus effect rather than a paraspeckle effect: a NEAT1-knockdown or paraspeckle-disrupting condition (NONO/SFPQ knockdown, or the NEAT1_2-deficient line) should leave the cis intronic signal in place if it is nascent-transcript proximity to the NEAT1 gene, and remove it if it needs the body. Alternatively, pull down a different locus-tethered nascent RNA on chr11 and ask whether NEAT1's neighbours come along."));
P(b(0, "4C or HeLa Hi-C from the NEAT1 promoter, to see whether the 1-2 Mb intronic halo is the contact domain. The GM12878 proxy cannot answer this."));
P(b(0, "More neg replicates (4-6), and a nuclear-extract input lane. Two negs is still why GC remains a one-sided argument everywhere above."));
P(b(0, "If anyone wants to look for genuine paraspeckle residents in this design: the test is \"enriched in all five sets, exon-level, no probe site\", and nothing passes it at 2-fold. A denser probe set with no repeat-overlapping oligos and a formaldehyde-only (no fragmentation) variant would be the way to recover co-captured residents, since whole-body capture needs intact crosslinked complexes."));

// ============================ 16b. the October probe set ============================
P(p([run("17 Nov: Oded says 572 is already known and a new probe set has been run", { bold: true })]));
P(b(0, "The shared folder has a second sheet, NEAT1 probe positions_2026_10_batch.xlsx: 36 new oligos, JXJ 1056-1091, same 35-nt handle, none of the old 80. The sequencing for it is not in the folder yet. Ran the 36 through the same screen that caught JXJ 572 so there is something to say on Sunday."));
P(b(1, "All 36 map once, sense, onto NEAT1, between 20,293 and 22,746 nt. So this set tiles only the last 2.5 kb of NEAT1_2 (the old 80 covered 3.8-21.6 kb). Still NEAT1_2-specific, still nothing in the NEAT1_1 region."));
P(b(1, "No repeat trouble. Closest match of any target to the Alu consensus is 7 mismatches (JXJ 1075); JXJ 572 was 3. Three probes (1072-1074) sit in an old HAL1ME L1 fragment, which is too diverged to matter."));
P(b(1, "Genome-wide, sense-strand sites within 2 mismatches: 310 hits in total for all 36, against 77,949 for the old 80. Per probe, 1-16 genes carry a sense site (JXJ 1084 is the top at 16, JXJ 1083 11, JXJ 1085 8); counting only exonic sites it is 1-6 genes, and the 1 is NEAT1 itself. For comparison the old 80 had a median of 3 and JXJ 572 had 10,302. Nothing here will produce a signature class."));
P(b(1, "Two things to expect from the new data. Because capture is fragment-level, a 2.5-kb window at the 3' end captures a smaller fraction of each NEAT1 molecule than the 80 did, so NEAT1 enrichment per molecule will be lower and the exon-level background cleaner. And the batch split should be gone: if 20old/40odd-like structure appears again between replicates it is handling for real this time."));
P(b(1, "Output: work/probes_oct36_screen.tsv, script analysis/probe_screen_oct.py."));

// ============================ 17. files (second pass) ============================
P(p([run("Files (second pass)", { bold: true })]));
P(b(0, "work/probes80.tsv - the 80 probes with region, parity, series, target 20-mer, position on NEAT1, set membership; work/probes80_repeats.tsv - the 19 probes that overlap a RepeatMasker element"));
P(b(0, "work/counts_exon.tsv, counts_intron.tsv, counts_genespan.tsv, counts_junc_unspliced.tsv, counts_split.tsv - featureCounts -s 1 per library; counts_genespan reproduces NEAT1_input.xlsx exactly"));
P(b(0, "work/neat1_cov_*.tsv - 100-bp coverage along NEAT1 per library; analysis/probe_scan_genome.py - the genome-wide site scan (work/probe_hits.tsv, probe_best_per_gene.pkl)"));
P(b(0, "work/alu_counts.pkl - sense/antisense Alu counts per gene, exonic and intronic; work/probe_pattern_exon.pkl - the membership-vector fits"));
P(b(0, "analysis/nascent_cqn.py - region-level GC/length correction of exon and intron counts, the 66-split permutation on it, cis decay, window null, HyPro concordance (work/nascent_cqn.pkl, nascent_perm66.pkl); analysis/fig7_nascent.py"));
P(b(0, "work/hic_chr11_gene_feature.pkl - GM12878 Hi-C O/E contact with the NEAT1 bin per chr11 gene; work/uniform_exon_enriched.tsv - the genes above 1.7-fold in all five sets"));
P(b(0, "ext/yap2022/neat1_hypro_targets.tsv - the 267 HyPro-seq targets from Yap et al. 2022 Table S2"));

// ============================ 18. the full Drive folder ============================
P(p([run("19 Nov: the whole rtRT-seq folder arrived, including NGS6 without JXJ 572", { bold: true })]));
P(b(0, "What came: NGS1 through NGS6, the MALAT1 experiments (NGS2, NGS3), the April NGS3 NEAT1/NEAT1_SA sets, FISH images, the plasmid and probe-design files, and Jingxuan's own analysis folders. Three write-ups in there matter: NEAT1_batch_findings.md, NEAT1_probe_specificity_check.md and NEAT1_RT_reach_NGS4.md."));
P(b(0, [run("They found JXJ 572 independently, and before I did. ", { bold: true }), run("Their specificity check (29 Oct) identifies the same probe, notes its target AAATTAGTCAGGCATGGTGG is a common Alu variant, finds a near-match in 72% of the enriched genes against 17% of length-matched controls, and shows reads piling up on the match site in P3H4, MTRFR, BRI3BP, VPS51 and GGT4P at 7-34x the sets without the probe. They then left it out of the NGS6 design on purpose. So the two analyses agree completely, by different routes: they went from the gene list to the probe, I went from the probe-set membership vectors to the probe.")]));
P(b(1, "One place they stopped short and I can close: they applied a >=16 continuous base-pair wash criterion and concluded direct hybridisation explains at most 5 of the 60 genes, leaving the other 55 unexplained. But the criterion is for a free oligo in solution. The genome-wide scan says the rest carry the same Alu site at 1-2 mismatches, the enrichment is a smooth dose curve in mismatches at the best exonic site (0 mm +0.77, 1 mm +0.22, 2 mm +0.03, none -0.04), and the whole batch axis disappears in Alu-free genes. A 19/20 duplex with one internal mismatch, held by a bead-tethered oligo at high local concentration, does not need to clear the same bar as a free 16-mer."));
P(b(0, [run("Correction to what I wrote about the method. ", { bold: true }), run("I had called this hybridisation capture of fragmented RNA. It is rtRT-seq: an MCP-tethered reverse transcriptase sits at each probe and labels RNA within its reach. Their RT_reach write-up measures the reach directly: enrichment is about 64x within 100 nt of a probe, 27x at 200-400 nt, 17x at 400-800 nt and settles at a 6-10x floor; RT starts are about 7.6x higher 1-10 nt upstream of a bound probe at 19 of 20 sites; the probe acts as a roadblock. MALAT1 in NGS2 gives the same picture. My fragment-length fit of 200-400 nt from the odd/even parity oscillation was measuring that reach, not a fragmentation size. The conclusion is unchanged and now better supported: the labelling is local along the RNA, so this cannot be whole-paraspeckle capture.")]));

// ============================ 19. NGS6 as a prospective test ============================
P(p([run("NGS6 is the experiment that tests all of it", { bold: true })]));
P(b(0, "NGS6 has no JXJ 572, a new 3' probe design (JXJ 1056-1091, which I screened on 17 Nov and found clean), five positives (3' ODD, 3' EVEN, 3' total, MED, TOTAL) and six negative samples, 12 negative libraries in all. Every prediction I wrote down on 16-17 Nov is testable against it, and I ran them before reading their conclusions on NGS6."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "prediction (16-17 Nov)", b: true }, { t: "result in NGS6", b: true }, { t: "verdict", b: true }],
  [{ t: "the 86 probe-signature genes go flat" }, { t: "median +0.08 to +0.26 log2 by set, the same as the global shift" }, { t: "confirmed" }],
  [{ t: "P3H4, MTRFR, SIRT7, DHRS4-AS1, MAP3K13, TMEM9B-AS1 flat" }, { t: "P3H4 is the most depleted, -0.25 to -0.56" }, { t: "confirmed" }],
  [{ t: "the sense-Alu dose curve disappears" }, { t: "0 Alu +0.12, 4+ Alu +0.18, rho +0.02" }, { t: "confirmed" }],
  [{ t: "GC fails once there are more negatives" }, { t: "rho -0.004, p = 0.73 against 2,000 splits" }, { t: "confirmed" }],
  [{ t: "no batch split beyond replicate noise" }, { t: "no probe-set structure; the negatives are the problem" }, { t: "confirmed" }],
  [{ t: "the lncRNA class effect" }, { t: "-0.106, the wrong direction" }, { t: "does not replicate" }],
  [{ t: "the cis intronic halo within 1-2 Mb" }, { t: "see below" }, { t: "not confirmed" }],
], [4300, 3600, 1700]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, [run("TUB is the clean prospective confirmation. ", { bold: true }), run("In NGS4, TUB was enriched in exactly 40even and 80, and I traced it to a 2-mismatch JXJ 806 site at chr11:8,104,844. JXJ 806 is a Region 6 probe. NGS6 has no JXJ 572 and no Region 6 probes in its three 3'-end sets, but MED covers Regions 2-6 and TOTAL is a whole-NEAT1 design. Prediction: TUB up in MED and TOTAL only. Result: 3' ODD +0.42, 3' EVEN +0.21, 3' total +0.28, MED +2.78, TOTAL +2.35. The probe explanation predicted the sign and the size of an effect in a batch I had not seen.")]));
P(b(0, [run("GC is settled. ", { bold: true }), run("The first pass could not separate GC from library drift with 2 negatives, and I left it as unanswerable. NGS6 has 12 negative libraries. After the same spline correction, the GC association of the response is -0.004 with a null spread of 0.007, p = 0.73 against 2,000 random 10-vs-12 splits. The GC axis was technical, as suspected, and the extra negatives were the thing needed to prove it.")]));

// ============================ 20. the cis signal does not replicate ============================
P(p([run("The one biological claim I had does not survive NGS6", { bold: true })]));
P(b(0, "The second-pass hypothesis kept exactly one positive result: intronic enrichment of genes transcribed within 1-2 Mb of the NEAT1 locus, +0.27 log2, rank 1/66, present in every NGS4 set and library. NGS6 does not support it."));
P(b(1, "The near-NEAT1 contrast in NGS6 is +0.053 and formally beats a random-split null (p < 0.0005), but the shape is wrong. Within 0.5 Mb it is -0.048, within 1 Mb -0.026, and it rises to +0.07 out to 10 Mb. In NGS4 it was +0.50 within 0.5 Mb and gone by 3 Mb. A mechanism anchored at the NEAT1 locus does not produce a signal that is absent at the locus and present 10 Mb away."));
P(b(1, "The spatial null agrees. Sliding a 2 Mb window across the genome, the NEAT1 window ranks 44th of 240 (18%), behind the chr6 histone cluster at 25-27 Mb. In NGS4 the NEAT1 window and its three chr11 neighbours were the top four of 74."));
P(b(1, "The genes do not match. The 15 strongest NGS4 cis-intron genes have a median NGS6 response of -0.087 against a genome median of +0.003. SCYL1 is -1.16, FOSL1 -0.71, MAP4K2 -0.77. The top near-NEAT1 genes in NGS6 are LRFN4, CFL1, CTSF and PRDX5, which sit at -0.10 to +0.23 in NGS4."));
P(b(1, "Gene-level agreement between the two batches is r = +0.078 genome-wide and +0.118 on chr11. Whatever is reproducible between NGS4 and NGS6 is close to nothing once NEAT1 and the JXJ 572 genes are out."));
P(b(0, [run("The fair caveat. ", { bold: true }), run("Only the gene-span count table came with NGS6, not its BAMs, so I cannot do the intron/exon split there, and that is where the NGS4 signal lived (+0.27 intronic against +0.08 exonic). Gene-span counts dilute it about threefold. On top of that, Jingxuan's own QC calls NGS6 a failed batch for co-capture: its positives pull NEAT1 down 7-16x but bring nothing else along, and its negatives are depleted for 160-400 genes, which manufactures false calls in both directions. So NGS6 is a weak test, not a refutation. But it is the only independent test available, and it does not reproduce the effect. I am moving the cis claim from \"the one thing that survives\" to \"unconfirmed, needs the NGS6 BAMs\".")]));

// ============================ 21. what replicates across batches ============================
P(p([run("What is actually enriched, across both batches", { bold: true })]));
P(b(0, "The strictest test the data can support: a gene must be up in all five NGS4 probe sets and in all five NGS6 sets, against the pooled negatives and against each NGS6 set's own matched negative. Ten positive libraries, two independent preps, two different probe designs."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "threshold (log2, every set in both batches)", b: true }, { t: "genes", b: true }],
  [{ t: "> 1.0 (2-fold)" }, { t: "1: NEAT1" }],
  [{ t: "> 0.75" }, { t: "2: NEAT1, CMTM6" }],
  [{ t: "> 0.5 (1.4-fold)" }, { t: "4: NEAT1, CMTM6, RUVBL1, HIC2" }],
  [{ t: "> 0.25" }, { t: "60" }],
], [5200, 4400]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, "NEAT1 is +3.4 to +3.7 in NGS4 and +4.2 to +5.4 in NGS6. Nothing else reaches 2-fold anywhere in either batch across all sets."));
P(b(0, [run("CMTM6 and RUVBL1 are the only leads worth a FISH probe. ", { bold: true }), run("Both are up in all ten positive libraries of NGS6 and all five NGS4 sets, and both are exonic effects in NGS4 (CMTM6 exon +0.80 to +1.03, intron -0.11 to +1.05). CMTM6 runs 116-205 CPM in the NGS6 positives against 11-46 in every negative; RUVBL1 219-386 against 38-58. Neither has a probe site within 3 mismatches, and in NGS6 there is no JXJ 572 to appeal to.")]));
P(b(1, "Against them: the effect size does not match between batches, about 1.8x in NGS4 against 3-5x in NGS6, and part of the NGS6 gap comes from the N-negatives being depleted for exactly these genes, which is the known NGS6 failure mode. HIC2 is only 1.4x against the good NGS6 negative. So these are candidates to test by imaging, not results."));
P(b(0, [run("And the lab's own number says why the list is this short. ", { bold: true }), run("Their RT_reach section 5 works out the detection threshold from the data: an RNA away from a probe is labelled at most 15-25% as well as the probe site, and about 91% of each library is background, so reaching 2x needs roughly 30-45% of that RNA's molecules to sit in paraspeckles. Paraspeckles occupy well under 1% of the nucleus, so even an RNA concentrated 3-4x in them, as P3H4 and MTRFR are by FISH, should be invisible. Their calculation and my empty cross-batch list are the same statement from two directions.")]));

// ============================ 22. where this leaves the hypothesis ============================
P(p([run("Where this leaves the hypothesis", { bold: true })]));
P(b(0, [run("Revised again: the assay measures proximity to the probe along the RNA, and at the current background it cannot see paraspeckle residents at all. Of the log2FoldChange column, the part that is explainable is probe cross-hybridisation, dominated by JXJ 572; the rest is library and background variation. The cis-to-NEAT1 intronic signal is the one candidate for real biology and it is unconfirmed. No property of a gene's mature RNA predicts recovery in either batch.", { bold: true })]));
P(b(1, "Three things are now settled rather than argued: the GC/length axis is technical (12 negatives, p = 0.73); the batch axis was one Alu-overlapping oligo (dose curve, pile-ups, and its removal); and no mature RNA other than NEAT1 is reproducibly captured (1 gene above 2-fold across 10 positive libraries and two probe designs)."));
P(b(1, "Two are open: whether the cis intronic halo is real (needs the NGS6 BAMs, or better, a working batch with intron-level counts), and whether CMTM6 and RUVBL1 are genuine (needs FISH)."));
P(b(1, "One is now quantitative: the sensitivity gap. Their 30-45% figure says the experiment as built cannot detect a 3-4x concentrated RNA. That is a design problem, not an analysis problem, and it explains every negative result in these notes."));

// ============================ 23. next ============================
P(p([run("What I want next", { bold: true })]));
P(b(0, "The NGS6 BAMs, so the intron/exon split can be done there. That is the single analysis that would settle the cis question with data already in hand."));
P(b(0, "Cut the background, since that is what sets the detection threshold. Their own estimate is that 91% of each library is background and an off-probe RNA is labelled at 15-25% of the probe site. Halving the background buys more than any analysis change."));
P(b(0, "FISH on CMTM6 and RUVBL1, with probes that do not include any capture oligo, and ideally alongside P3H4 and MTRFR as the known-artifact controls. Their earlier P3H4/MTRFR imaging needs checking for whether the imaging probe set included JXJ 572 or a set containing it."));
P(b(0, "A scrambled-probe control with the same handle, still the cleanest way to subtract annealing. It is cheaper than another full batch and it would have caught JXJ 572 on day one."));
P(b(0, "Keep the 12-negative design. It is what made the GC question answerable after a year, and it should be standard from here."));

// ============================ 24. the whole dataset ============================
P(p([run("21 Nov: all six batches, and the control that was in the folder the whole time", { bold: true })]));
P(b(0, "Going through every count table in the folder rather than just NGS4 and NGS6, the project turns out to contain three different anchors, not one. That changes what can be concluded, because two of them work as controls on the method."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "batch", b: true }, { t: "anchor", b: true }, { t: "cells", b: true }, { t: "libraries", b: true }, { t: "what it is good for", b: true }],
  [{ t: "NGS1" }, { t: "NEAT1, 20 probes" }, { t: "HeLa" }, { t: "8 pos, 16 neg" }, { t: "RT time and gel cut test; the two negative types are interchangeable (0 genes differ)" }],
  [{ t: "NGS2" }, { t: "MALAT1 probes; SON antibody" }, { t: "HFF" }, { t: "4 + 4" }, { t: "the method control" }],
  [{ t: "NGS3 (April)" }, { t: "NEAT1 normal, NEAT1 arsenite, MALAT1" }, { t: "HeLa / HeLa / HFF" }, { t: "22" }, { t: "stress arm, and a second MALAT1 pulldown" }],
  [{ t: "NGS4" }, { t: "NEAT1, five probe sets" }, { t: "HeLa" }, { t: "10 pos, 2 neg" }, { t: "the main dataset, with BAMs" }],
  [{ t: "NGS6" }, { t: "NEAT1, new 3' design, no JXJ 572" }, { t: "HeLa" }, { t: "10 pos, 12 neg" }, { t: "the clean prospective test" }],
], [1250, 2400, 900, 1350, 3700]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, [run("Two things I had wrong, both now fixed. ", { bold: true }), run("First, NEAT1_SA is not a probe control. SA is sodium arsenite: the SA negative libraries carry HMOX1 up 84-fold, MT2A 28-fold, HSPA1A 15-fold and ATF3 and DDIT3 15-fold, and the lab's own comparison sheet labels the two arms \"normal\" and \"SA\". It is a stress arm, and the JXJ 572 artefact is in it too (H3-3A +2.85, DHRS4-AS1 +2.54, TMEM9B-AS1 +2.48). Second, there is no scrambled or antisense probe anywhere in this project. Every oligo in every sheet is antisense to its target and every negative is a no-probe control. That gap is still open.")]));
P(b(0, [run("The MALAT1 and SON libraries are HFF, not HeLa. ", { bold: true }), run("I checked rather than assuming: chrY runs 617-946 CPM and COL1A2 1,677-2,801 CPM in all ten MALAT1 libraries, against 8 CPM and 0 in the HeLa NEAT1 libraries. The lab flagged the same thing on 3 Nov. So the MALAT1 arm is not a matched control for the HeLa experiments. It is still a control on the method, which is what I use it for below.")]));
P(b(1, "Also corrected: the NGS3 MALAT1 libraries are mislabelled, visible in the data because a \"negative\" carries 349,000 CPM of MALAT1. I first applied the documented count-sheet swap; the BAM filenames turn out to be scrambled more widely than that, and section 31 resolves them from the data. The two true negatives are the same either way, so everything below holds; only the names of the two positive conditions change."));

// ============================ 25. the method control ============================
P(p([run("The MALAT1 anchor shows what a real co-resident looks like", { bold: true })]));
P(b(0, "The single most useful thing in the folder is that the same chemistry, the same handle, the same pipeline was run against MALAT1, which lives in nuclear speckles. If the method can recover speckle residents with a speckle anchor, then an empty list with NEAT1 is a statement about paraspeckles and not just about sensitivity."));
P(b(0, [run("It can. ", { bold: true }), run("Across three independent MALAT1 pulldowns, the spliceosomal snRNAs come down and nothing comparable happens with NEAT1.")]));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "pulldown", b: true }, { t: "anchor log2", b: true }, { t: "spliceosomal snRNA median", b: true }, { t: "mRNA median", b: true }, { t: "p", b: true }],
  [{ t: "NGS2 MALAT1 (HFF)" }, { t: "+3.81" }, { t: "+1.34" }, { t: "+0.01" }, { t: "5e-6" }],
  [{ t: "NGS3 MALAT1 pair B (HFF)" }, { t: "+3.67" }, { t: "+1.09" }, { t: "-0.02" }, { t: "6e-6" }],
  [{ t: "NGS3 MALAT1 pair C (HFF)" }, { t: "+3.46" }, { t: "+0.85" }, { t: "-0.02" }, { t: "1e-5" }],
  [{ t: "NGS4 NEAT1, 10 libraries (HeLa)" }, { t: "+3.6" }, { t: "+0.06" }, { t: "0.00" }, { t: "0.50" }],
  [{ t: "NGS6 NEAT1, 10 libraries (HeLa)" }, { t: "+4.6" }, { t: "+0.04" }, { t: "0.00" }, { t: "0.76" }],
], [3000, 1500, 2400, 1300, 1000]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, "Thirty genes clear 2-fold in all three MALAT1 pulldowns. The list is coherent: MALAT1 itself, then U1 (RNU1-35P, RNU1-14P, RNVU1-28, RNVU1-31), U5 (RNU5F-1, RNU5B-1) and three 7SK pseudogenes. U1, U5 and 7SK are three unrelated families, so no single probe can be cross-hybridising to all of them, and in fact no MALAT1 probe shares even an exact 12-mer with U1, U5 or 7SK in either orientation. These are speckle and snRNP components coming down with a speckle RNA."));
P(b(0, [run("The NEAT1 anchor gives one gene. ", { bold: true }), run("Ten positive libraries, two batches, two probe designs, and the only thing above 2-fold in all of them is NEAT1. The honest caveat is that the MALAT1 comparison is cross-cell-line, so the contrast in effect size is not exact. The contrast in kind is harder to explain away: a reproducible, biologically coherent class of RNAs on one side, and an empty list on the other.")]));

// ============================ 26. the halo is the method ============================
P(p([run("The cis halo belongs to the assay, not to the paraspeckle", { bold: true })]));
P(b(0, "The intronic enrichment of genes near the NEAT1 locus was the last thing I thought might be real biology, and NGS6 had already failed to reproduce it. The MALAT1 anchor settles what it is. MALAT1's gene sits 52 kb from NEAT1's, so the same window of chromosome 11 is \"near\" for both anchors."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "anchor (corrected, intron / exon)", b: true }, { t: "0.5 Mb", b: true }, { t: "1 Mb", b: true }, { t: "2 Mb", b: true }, { t: "5 Mb", b: true }],
  [{ t: "NEAT1, NGS4, HeLa" }, { t: "+0.50 / +0.18" }, { t: "+0.38 / +0.10" }, { t: "+0.27 / +0.08" }, { t: "+0.09 / +0.03" }],
  [{ t: "MALAT1, NGS2, HFF" }, { t: "+0.34 / +0.13" }, { t: "+0.34 / +0.09" }, { t: "+0.17 / +0.07" }, { t: "+0.13 / +0.03" }],
  [{ t: "MALAT1, NGS3 pair C, HFF" }, { t: "+0.64 / +0.29" }, { t: "+0.56 / +0.11" }, { t: "+0.41 / +0.08" }, { t: "+0.20 / -0.00" }],
], [3400, 1600, 1600, 1600, 1600]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, "Same size, same decay, same three-to-one intron bias, in two different cell lines with two different anchor RNAs and two different probe sets. A speckle RNA in fibroblasts produces the halo as strongly as a paraspeckle RNA in HeLa. Whatever it is, it is not paraspeckle co-residency. The straightforward reading is that a tethered reverse transcriptase sitting at a locus labels nascent transcripts from the chromatin around it, and that is a property of the method."));
P(b(1, "What the data cannot do is separate \"proximity to the anchor\" from \"this stretch of chromosome 11 is simply prone to it\", because both anchors sit in the same place. An anchor on another chromosome would settle it in one experiment. SON would have done it, but SON is an antibody pulldown in HFF, and the lab has already marked that comparison invalid across cell lines."));
P(b(0, "The two anchors also do not capture each other. NEAT1 is -0.11, -0.37 and -0.39 in the three MALAT1 pulldowns, and MALAT1 is -0.18 in the NEAT1 pulldown. The two most abundant nuclear lncRNAs in the cell, with their genes 52 kb apart and both in nuclear bodies, show no co-capture at all. That is a clean upper bound on how much the assay carries over between neighbouring transcription sites at the level of mature RNA."));

// ============================ 26b. the odd/even control ============================
P(p([run("The cleanest control was inside the data all along: odd against even", { bold: true })]));
P(b(0, "The 40 probes were split into two halves tiling the same NEAT1 molecule, in the same cells, in the same run, sequenced together. Nothing differs between them except which oligos are in the tube. That makes it the one control in this project with no cell-line, batch or normalisation confound at all."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "batch", b: true }, { t: "ODD half, genes called", b: true }, { t: "EVEN half, genes called", b: true }],
  [{ t: "NGS2" }, { t: "4" }, { t: "495" }],
  [{ t: "NGS4" }, { t: "4" }, { t: "243" }],
], [2200, 3200, 3200]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, "A sixty to one hundred and twenty fold difference in how many genes a probe set calls, for two halves of one design against one RNA. If the assay were reporting what sits near NEAT1, the two halves would agree. They do not, and the reason is on the probe sheet: JXJ 572 is in Region 8, which is even. It is the only oligo of 119 flagged as suspect, it carries 155 of the 156 off-target sites at one mismatch or better and all 283 antisense sites, and the genic territory its sites cover is 51.5 Mb against 0.62 Mb for the whole odd half."));
P(b(1, "Odd and even are not different as classes. Their GC, melting temperature and off-target counts are indistinguishable once JXJ 572 is excluded (p = 1 for off-target, 0.83 for GC). It is one oligo, not a parity property."));
P(b(0, "In NGS4 the only genes called by both halves are NEAT1 and CMTM6. Across NGS3, NGS4 and NGS6 together, the only gene called in all three is NEAT1."));

// ============================ 26c. what does not fit ============================
P(p([run("Three things that do not fit, and I am not going to paper over them", { bold: true })]));
P(b(0, [run("Masking the probe sites removes about half the even calls, not all of them. ", { bold: true }), run("Discounting reads within 300 nt of any probe match site, in both arms, takes 40even from 243 calls to 143, and at 500 nt to 117. P3H4 goes 2.58 to 0.83 and MTRFR 2.44 to 1.12, which is the expected collapse. But 117 genes survive. The honest reading is that masking is a blunt instrument here: at two mismatches JXJ 572 has 171,143 genome-wide sites, 61% of non-enriched genes carry one, and masking costs real power, dropping NEAT1's own value from 3.72 to 2.66. So this neither clears nor convicts the remaining genes.")]));
P(b(0, [run("CMTM6 has no artefactual explanation. ", { bold: true }), run("It is the only non-NEAT1 gene called by both probe halves. It has no probe site within three mismatches, masking does not move it at all, and it is called against its own negative in NGS4 odd, NGS4 even and all five NGS6 sets. My own cross-batch test found it independently: it is one of only four genes above 1.4-fold in every set of both batches. Against it: it is 0 out of 16 against the pooled negative, and at about 2-fold it would need 30 to 45% of its molecules in paraspeckles, which is not credible for a CMTM6 messenger RNA. It is the cleanest residual in the dataset and nothing here tests it directly. PSRC1 is the mirror case, odd-only at +3.45 with no probe site, and also unexplained.")]));
P(b(0, [run("The probe-homology argument does not close on its own. ", { bold: true }), run("Against length-matched background genes the enriched set is strongly shifted toward probe homology (p = 2e-10), but against 100 randomly drawn non-enriched genes the same test gives p = 0.15, and three background genes carry perfect 20 of 20 probe sites with no enrichment at all. Only 5 of the 62 consistent genes have a perfect site. So direct pairing accounts for a handful of named genes cleanly, and the rest rests on the mismatch dose curve and on the fact that the whole set disappears when the probe is removed. Those two are strong, but they are indirect.")]));
P(b(0, [run("And one list should be retired. ", { bold: true }), run("The August 2025 \"paraspeckle gene\" lists, the most citable-looking output of the project, come from NGS1, which is the batch the lab's own pooled analysis excludes for having the most deviant negative. NEAT1 ranks 21st by fold and 33rd by p-value in them; the top entries are TMSB4X, GAPDH, SRSF3 and COX4I1, and 91% of NGS1's hits are not called against NGS1's own negative. The nuclear-encoded mitochondrial skew in that list, 11.3% against 4.9% of background, is interesting but is not separable from abundance on that batch.")]));

// ============================ 27. the A-to-I question ============================
P(p([run("Alu editing does not survive the Alu confound", { bold: true })]));
P(b(0, "The obvious biological hypothesis for paraspeckles is the published one: inverted-repeat Alus, A-to-I hyperedited, retained by NONO. The folder has HeLa editing data for exactly this test, and the trap is that JXJ 572 targets an Alu consensus, so Alu content and probe cross-hybridisation are the same variable in this dataset."));
P(b(0, "Joining the HeLa Slic-seq sites to the enrichment table, editing correlates with enrichment at rho = 0.180, but Alu density correlates at rho = 0.275, and editing and Alu density correlate with each other at rho = 0.41 because 93% of the sites sit in Alus. Editing is the weaker, nested variable. Mean editing sites in the enriched set against background is 3.28 versus 2.83, which is not significant (p = 0.85). The 1,777-gene high-confidence HeLa editing set overlaps the enriched list at 7.1% against 8.8% of background, so if anything it is depleted."));
P(b(1, "The lab's own Alu analysis reached \"paraspeckle genes have fewer Alus\", but that is a gene-length artefact: the enriched genes are half as long (median 32 kb against 47 kb), and per kb they have more Alu, not less. Either way it points at the probe, not at NONO."));
P(b(0, "Abundance does not predict enrichment either, in any compartment: the lab's own correlations against HeLa GRO-seq, nuclear RNA and polyA RNA are r = -0.05, 0.00 and -0.04."));

// ============================ 28. the final model ============================
P(p([run("The final model", { bold: true })]));
P(b(0, [run("Everything in the log2FoldChange column is one of four things, and only the first is the intended measurement.", { bold: true })]));
P(b(1, [run("1. The anchor itself. ", { bold: true }), run("NEAT1 at +3.4 to +4.9, MALAT1 at +3.5 to +3.8. This always works.")]));
P(b(1, [run("2. Probe cross-hybridisation. ", { bold: true }), run("One oligo, JXJ 572, overlapping an AluSz6 in Region 8 of NEAT1, explains the whole apparent batch structure. It carries 5.9 to 11.9% of the out-of-sample variance in the three NGS4 sets that contain it, 0.9 to 2.7% in the two that do not, and 0.3 to 0.5% in NGS6, which was built without it. Removable by design, and already removed.")]));
P(b(1, [run("3. A locus-proximity halo on nascent RNA. ", { bold: true }), run("Intron-biased, +0.3 to +0.6 log2 within 0.5 Mb, decaying over 1 to 2 Mb, reproduced by a speckle anchor in a different cell line. A property of the method.")]));
P(b(1, [run("4. Genuine co-residents, when the body concentrates them enough. ", { bold: true }), run("For MALAT1 and speckles these are the spliceosomal snRNAs. For NEAT1 and paraspeckles there is no such class in this data.")]));
P(b(0, [run("So the answer to the question of what about a gene determines its value: in the old data, its GC content and length, which are technical, and whether it contains an Alu matching JXJ 572. In the clean data, nothing. Gene properties explain 1.5 to 2.0% of the NGS6 column out of sample, against 10 to 24% in NGS4, and essentially all of that drop is the removal of one probe.", { bold: true })]));
P(b(0, [run("What is still open. ", { bold: true }), run("Half the even-set calls survive probe masking, and CMTM6 and PSRC1 have no artefactual explanation in any of this. I do not think they are paraspeckle residents, because the concentration that would require is not credible and because CMTM6 vanishes against the pooled negative. But \"I cannot explain them\" is where the evidence actually stands, and they are the obvious targets for the one imaging experiment worth doing.")]));
P(b(0, [run("What that means biologically, stated carefully. ", { bold: true }), run("Under these conditions, in HeLa, no messenger RNA is concentrated in paraspeckles to the degree that spliceosomal snRNAs are concentrated in speckles. The lab's own threshold calculation gives the scale: reaching 2-fold needs roughly 30 to 45% of an RNA's molecules inside paraspeckles, and paraspeckles occupy well under 1% of the nucleus. An RNA concentrated 3 to 4-fold, which is what P3H4 and MTRFR look like by FISH, is invisible here. The negative result is real at that threshold and says nothing below it.")]));

// ============================ 29. what I would do next ============================
P(p([run("What I would do next, in order", { bold: true })]));
P(b(0, [run("Run MALAT1 in HeLa, in the same batch as NEAT1. ", { bold: true }), run("This is the experiment that converts the whole argument from suggestive to decisive, and it is one extra set of probes that already exist. If the snRNAs come down with MALAT1 in the same cells where nothing comes down with NEAT1, the negative result is established. It also fixes the cross-cell-line problem in every comparison in these notes.")]));
P(b(0, [run("Put an anchor on another chromosome. ", { bold: true }), run("Any well-expressed nuclear RNA away from chromosome 11 will do. If the halo follows it to its own locus, component 3 is proven to be chromatin proximity and can be subtracted analytically from every future experiment.")]));
P(b(0, [run("Add the scrambled-probe control. ", { bold: true }), run("Same handle, same chemistry, no target. It is the only clean way to subtract annealing, it still does not exist anywhere in the project, and it would have caught JXJ 572 on day one.")]));
P(b(0, [run("Get the NGS6 BAMs. ", { bold: true }), run("Only the gene-span table was shared. The intron-level counts are what would confirm the halo in the clean batch, and the reads already exist.")]));
P(b(0, [run("Keep the twelve-negative design, and screen every new probe against RepeatMasker before ordering. ", { bold: true }), run("The first made the GC question answerable after a year. The second is a five-minute check that would have saved this project several months.")]));
P(b(0, "If the goal stays \"find the paraspeckle transcriptome\", the honest read is that this assay as built cannot reach it, and the way forward is to cut background rather than to analyse harder. The 30 to 45% threshold is a design number, and it is the only number that matters."));
P(img("fig8_anchors.png", 620, 465));
P(cap([run("Fig 8. ", { bold: true }), run("The MALAT1 anchor as a control on the method. (a) Median enrichment by RNA class for each anchor, relative to that library's own median. (b) The locus-proximity halo, corrected for GC and length, intron solid and exon dashed, for both anchors. (c) Spliceosomal snRNAs gene by gene. (d) Out-of-sample variance of the log2 enrichment explained by GC and length against the JXJ 572 Alu site, per probe set, before and after the probe was removed.")]));

// ============================ 30. read composition and the MLP ============================
P(p([run("Fourth pass, 1 December: read composition, and what an MLP finds in it", { bold: true })]));
P(b(0, "Oded asked two things. First, whether splitting the reads into intronic and exonic shows that the NEAT1 signal comes preferentially from unprocessed RNA, given that intronic enrichment beat exonic enrichment for about 78% of genes in NGS4. Second, and more interesting, whether read composition interacts with the other gene features, which is a question the earlier regressions could not answer because they only ever looked at one feature at a time holding the others fixed. An MLP can learn whatever interaction it likes, so I gave it everything and let it."));
P(b(0, [run("The 78% is one number, not 78% of a per-gene effect. ", { bold: true }), run("I reproduce it at 76.0%. But the median difference is +0.23 log2 and it is shared by every gene: subtract that single offset and exactly 50.0% of genes are above zero. The spread around it is 0.37, so the offset is 0.62 of a standard deviation. It is a shift of the whole distribution, which is a statement about the two libraries, not about which RNA the probes found.")]));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "contrast", b: true }, { t: "% intron > exon", b: true }, { t: "offset, log2", b: true }, { t: "% above its own offset", b: true }],
  [{ t: "NEAT1, HeLa, NGS4" }, { t: "75.5" }, { t: "+0.24" }, { t: "50.0" }],
  [{ t: "MALAT1, HFF, NGS2" }, { t: "34.7" }, { t: "−0.11" }, { t: "50.0" }],
  [{ t: "MALAT1, HFF, NGS3, pair B" }, { t: "80.8" }, { t: "+0.38" }, { t: "50.0" }],
  [{ t: "MALAT1, HFF, NGS3, pair C" }, { t: "84.5" }, { t: "+0.46" }, { t: "50.0" }],
], [3100, 2000, 1700, 2200]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, "Three pulldowns of the same RNA give offsets of −0.11, +0.38 and +0.46. The size of it tracks the library pair, not the anchor, and the NEAT1 number sits in the middle of that range. And all four land on 50.0% once each is measured against its own offset."));
P(b(0, [run("The offset itself is real, and I got this wrong the first time. ", { bold: true }), run("My first check normalised the exon-intron junction reads to counts per million, which is useless here because NEAT1 takes roughly 30% of each probe library and deflates everyone else's CPM. Done properly, as a ratio inside each library, the probe libraries do carry more unprocessed RNA: unspliced-junction reads per exonic read are 0.0206 against 0.0178, which is +0.21 log2, and the intron-to-exon ratio is +0.30. Those two measures are independent and the junction one cannot be a length or GC artefact, because the windows straddling an exon-intron boundary are all 20 nt. So a chromatin-proximal RT does pull down somewhat more unspliced RNA, which is what you would expect. With two negatives it is p = 0.03 and p = 0.18 across libraries, so it is suggestive rather than established.")]));
P(b(1, "The thing that matters is that none of it is per-gene. No gene is more unprocessed in the pulldown than any other gene is."));
P(p([run("The MLP", { bold: true })]));
P(b(0, "Eighteen features: intronic read fraction measured in the negatives, five GC measures, three lengths, exon and transcript counts, sense and antisense Alu in exons and in introns and per kb of each, and expression in the negatives. Response measured three ways, exonic, intronic, and intronic minus exonic, each after per-library GC and length correction of that region type. Scored by holding out whole chromosomes, with the 10 Mb halo around NEAT1 dropped so the one structure we already know about cannot leak in. 8,755 genes."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "model", b: true }, { t: "exonic reads", b: true }, { t: "intronic reads", b: true }, { t: "intron minus exon", b: true }],
  [{ t: "linear, main effects" }, { t: "5.86%" }, { t: "9.39%" }, { t: "7.43%" }],
  [{ t: "linear + products with read fraction" }, { t: "6.01%" }, { t: "9.89%" }, { t: "7.92%" }],
  [{ t: "splines, main effects" }, { t: "5.54%" }, { t: "10.39%" }, { t: "7.74%" }],
  [{ t: "splines + tensors with read fraction" }, { t: "4.96%" }, { t: "9.30%" }, { t: "6.65%" }],
  [{ t: "MLP, fixed settings (64-32, alpha 0.01)" }, { t: "1.74%" }, { t: "6.56%" }, { t: "5.00%" }],
  [{ t: "MLP, settings chosen inside the training folds" }, { t: "6.02%" }, { t: "10.06%" }, { t: "7.62%" }],
], [3400, 1900, 1900, 1800]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, [run("Flexibility buys nothing, and I had to correct myself here. ", { bold: true }), run("My first run fixed the MLP at 64-32 units with alpha 0.01 and it came last on all three responses, which I wrote up as flexibility actively hurting. That was my tuning, not the data: 64-32 is the worst architecture in the sweep and 8 units is the best, and raising alpha from 0.01 to 1.0 lifts the exonic response from 1.74% to 6.02%. Selecting alpha on the same held-out score I was reporting is selection on the test set, so I redid it with architecture and alpha chosen by an inner 3-fold split of the training chromosomes only. Then the MLP lands at 6.02%, 10.06% and 7.62% against the additive model's 5.54%, 10.39% and 7.74%. Parity, within half a point either way.")]));
P(b(1, "Which is the same answer stated more carefully. A model free to represent any interaction, tuned honestly, does exactly as well as one that cannot represent interactions at all. And it gets there by choosing to be nearly additive: the inner CV picks the smallest architecture on offer, 8 hidden units, in 20 of 23 folds for the exonic response and 22 of 23 for the intronic one, with the strongest penalty in the grid almost every time."));
P(b(1, "The explicit interaction terms are the cleaner statement anyway, because they are interpretable and they are unambiguous: spline tensors with read fraction cost 2.5, 1.3 and 3.0 points against the additive model on the three responses."));
P(b(0, [run("The relabelling null says the same thing twice over. ", { bold: true }), run("Under all 66 ways of calling two of the twelve libraries the negatives, the real split's interaction gain is −1.87% and ranks 43rd of 66. Forty-two fake contrasts gain more from interaction terms than the real one does. On the intronic response the gain is −0.80%, rank 26 of 66. Friedman's H, which measures how much of the fitted surface is interaction rather than addition, ranks the real contrast 23rd to 66th of 66 across the eight pairs Oded cared about, so the true split is less interactive than almost every fake one.")]));
P(b(1, "Worth noting while I am here: the main-effects model explains 9.68% of the intronic response out of sample, and that ranks 15th of 66. Fourteen relabellings do better. So even the main effects on the intronic response are not specific to the pulldown, they are the generic GC, length and Alu structure that any 2-against-10 split of these libraries produces. The permutation uses 3-fold chromosome-grouped folds rather than full leave-one-out, so its numbers are a shade below the table above."));
P(p([run("The three questions, one at a time", { bold: true })]));
P(b(0, "Splitting genes into terciles of intronic read fraction and re-estimating each feature effect inside each tercile, against a 500-draw permutation of the tercile labels. Partial rho with the intronic response, covariates held:"));
P(b(1, "Intron length: +0.067, +0.064, +0.063. Flat, p = 0.94. The answer to \"does intron length matter more for intron-rich genes\" is no."));
P(b(1, "Intronic GC: +0.022, −0.015, −0.026, p = 0.18. Exonic GC: −0.009, −0.052, −0.046, p = 0.27. No."));
P(b(1, [run("Intronic Alu: +0.192, +0.297, +0.308, p < 0.001. ", { bold: true }), run("This one is real as a statistical fact, and it is the only one of the eight.")]));
P(b(0, [run("It is not the probe. ", { bold: true }), run("My first guess was JXJ 572, since Alu content and probe cross-hybridisation are the same variable in this dataset. The internal control says otherwise. The gradient is present in all five NGS4 probe sets, including 20old and 40odd which do not contain JXJ 572: the rise across terciles is +0.118 on average in the three sets that carry it and +0.079 in the two that do not. What JXJ 572 does control is the level, not the slope: the main effect is +0.256 to +0.315 in the sets carrying it and +0.061 to +0.104 in the sets without it, a three to five fold difference, which is one more clean confirmation of the probe story but is not an interaction.")]));
P(b(0, [run("It is measurement noise. ", { bold: true }), run("An exon-rich gene has few intronic reads, so its intronic enrichment is measured badly, and a noisily measured response drags every correlation toward zero. The libraries come in two replicates, so I can measure that directly: compute the response twice, independently, and correlate the two. Reliability goes 0.650, 0.763, 0.816 across the terciles, in exactly the order the Alu correlation does. Dividing out the square root of reliability moves the three values to +0.239, +0.340, +0.341, which shrinks the rise from 0.116 to 0.102 but does not kill it, so that alone would not settle it.")]));
P(b(0, [run("Holding read depth fixed does settle it. ", { bold: true }), run("Intronic read fraction and intronic read depth correlate at +0.46, and depth is what sets the precision. Splitting genes by depth first and then by composition inside each depth stratum: in the worst-measured third the gradient is +0.105, in the middle third +0.119, and in the best-measured third it is −0.022. Gone. In the third of genes where the intronic response is actually measured well, intron-rich and exon-rich genes show the same Alu effect, +0.33 against +0.31. The level moves with depth too, +0.125 to +0.327, which is what attenuation predicts.")]));
P(b(1, "So the one interaction in the data is between Alu content and how many reads a gene got, which is a property of the measurement, not of the RNA."));
P(p([run("And none of it transfers", { bold: true })]));
P(b(0, "The intron and exon counts only exist for NGS4, because only the gene-span table was shared for NGS6. NGS4 is the batch whose column is dominated by JXJ 572. So the final check is to fit every model on the NGS4 gene-span column and score it, unchanged, on NGS6."));
P(b(1, "Main-effects splines: 10.67% held out within NGS4, −11.2% on NGS6. The tensor model: 6.06% and −10.9%. The MLP: 9.35% and −11.3%. Negative R² means worse than predicting the mean, and the rank correlation between the two batches' columns is +0.021 across 11,672 genes."));
P(b(1, "Fitted to NGS6 directly and held out by chromosome, the same features give 3.45% for additive splines, 2.07% with interactions and 2.40% for the MLP. The MLP is worse than the additive model there too."));
P(p([run("What I would tell Oded", { bold: true })]));
P(b(0, "The idea is right and the result is negative, cleanly. There is no interaction between read composition and the other gene features, by four independent tests: the out-of-sample gain from interaction terms is negative, it ranks 43rd of 66 relabellings, Friedman's H puts the real contrast below almost every fake one, and the single gradient that did appear is attenuation and disappears in the well-measured genes."));
P(b(0, "The nascent question has a real answer but a smaller one than the 78% suggests. These libraries do carry about 15 to 20% more unprocessed RNA than their negatives, by two independent measures. That is a global property of a chromatin-proximal reverse transcriptase, it varies more between library pairs than between anchors, and no individual gene is preferentially unprocessed in the pulldown."));
P(b(0, [run("The one thing that would change this: the NGS6 BAMs. ", { bold: true }), run("Everything above rests on a batch I already know is dominated by one bad oligo, and the clean batch cannot be split into introns and exons without the alignments. The reads exist. This is now the top item on the list, above the ones in the previous section, because it is the only way to ask Oded's question in data where the answer would mean something.")]));
P(img("fig10_mlp_curves.png", 620, 469));
P(cap([run("Fig 10. ", { bold: true }), run("Fitting diagnostics for the MLP. (a) Training loss, solid, and the internal validation R2, dashed, per epoch. (b) Out-of-sample variance explained against hidden layer size, dotted lines being the additive spline model on the same features. (c) The same against the L2 penalty. (d) The same against training set size. The model I first used, 64-32 units at alpha 0.01, is the worst point in (b) and sits at the left of (c), which is why the first write-up overstated the case.")]));
P(img("fig9_readcomp.png", 620, 486));
P(cap([run("Fig 9. ", { bold: true }), run("Read composition, and what a free-form model finds in it. (a) The per-gene difference between intronic and exonic log2 enrichment, for the NEAT1 anchor and the three MALAT1 pulldowns; dotted lines are each contrast's own median. (b) Out-of-sample variance explained with whole chromosomes held out, by model class and response; the two MLP bars are the fixed settings I first used and the same model with architecture and penalty chosen inside the training folds. (c) The partial correlation between intronic Alu content and intronic enrichment, across terciles of intronic read fraction, with genes first split by intronic read depth. (d) Models fitted on NGS4 and scored on NGS6, against models fitted on NGS6 itself.")]));

// ============================ 31. NGS3 and the blockers ============================
P(p([run("NGS3, the blockers, and a labelling problem in my own analysis", { bold: true })]));
P(b(0, "Oded pointed at NGS3: MALAT1 plus a set of blocking oligos meant to stop the tethered RT running too far along the anchor. I had already used NGS3 as the method control, but I had not looked at the blockers, and looking properly turned up something I had wrong."));
P(b(0, [run("The six NGS3 MALAT1 BAM filenames are scrambled, and scrambled differently from the count-sheet swap I had been applying. ", { bold: true }), run("The folder's own MALAT1_coverage_NGS3 README documents this and says so explicitly: \"this is not the neg_Rep2 to 40probes_Rep1 swap documented for the NGS3 count sheets, it is a different, wider scramble\". My counts came from those BAMs, so the count-sheet swap was the wrong fix to apply to them.")]));
P(b(0, "I resolved the labels from the data rather than taking the README's word for it. Two statistics, both unambiguous:"));
P(b(1, "MALAT1's share of nuclear reads separates negatives from positives with no overlap: 4.8% and 5.9% against 36.6 to 42.5%. My numbers reproduce the folder's to two decimal places, so the two pipelines agree exactly."));
P(b(1, "Coverage shape along the transcript body pairs the libraries at r = 0.981 to 0.995 within a pair, against 0.43 to 0.74 between pairs. Three clean pairs, with a gap of 0.25 to the next best partner in every case."));
P(new Paragraph({ spacing: { before: 60, after: 120 } }));
P(tbl([
  [{ t: "BAM filename", b: true }, { t: "MALAT1 % of nuclear", b: true }, { t: "what it actually is", b: true }],
  [{ t: "MALAT1_40probes_Rep1" }, { t: "4.76" }, { t: "negative" }],
  [{ t: "MALAT1_neg_Rep1" }, { t: "5.89" }, { t: "negative" }],
  [{ t: "MALAT1_40block_Rep1" }, { t: "42.47" }, { t: "pair B" }],
  [{ t: "MALAT1_neg_Rep2" }, { t: "39.08" }, { t: "pair B" }],
  [{ t: "MALAT1_40block_Rep2" }, { t: "36.64" }, { t: "pair C" }],
  [{ t: "MALAT1_40probes_Rep2" }, { t: "37.79" }, { t: "pair C" }],
], [3000, 2600, 2600]));
P(new Paragraph({ spacing: { after: 100 } }));
P(b(0, [run("What this breaks, and what it does not. ", { bold: true }), run("My old swap put both true negatives in the negative group, which is the part that matters, so every MALAT1-against-negative result stands: the spliceosomal snRNAs come down with MALAT1 at +1.09 and +0.85 by pair against mRNA at −0.02, p = 6e-6 and 1e-5, MALAT1 itself at +3.67 and +3.46, NEAT1 negative in both. The halo is still there, +0.54 and +0.64 intron within 0.5 Mb. The intron-minus-exon offsets are +0.38 and +0.46. What it does break is that what I called \"40 probes\" and \"40 block\" each contained one library from each pair, so they were two arbitrary mixtures of the same four positives, not two conditions. Numerically they came out at +0.37 and +0.48 against the correct +0.38 and +0.46, which is why nothing downstream moved; but the labels were wrong and they are now corrected everywhere.")]));
P(b(0, [run("Which pair carries the blockers, I cannot tell from the data, and I think nobody can from this design. ", { bold: true }), run("I tried three ways and all three fail for the same structural reason.")]));
P(b(1, "Per-site RT stops at the blocker's high edge. The 40 blockers sit in nine tight patches with 2 to 60 nt internal spacing, so a window taken above one blocker usually contains another. Requiring 120 nt of clear space on both sides leaves zero of the 40 blockers usable."));
P(b(1, "Within-library coverage step across each blocker. Gives block-to-probe ratios of 0.96 and 0.96 in pair B against 0.93 and 0.93 in pair C, consistent in direction across replicates but not significant (p = 0.10 to 0.81), and the negatives, which have no oligos at all, score 0.91 and 0.77. A statistic that moves that much in libraries with nothing to block is not measuring blocking."));
P(b(1, "Patch-level steps normalised to the negatives, which would remove MALAT1's intrinsic coverage shape. The 40 RT probes have median spacing about 175 nt and tile the same stretch, so every one of the nine blocker patches has an RT probe within 200 nt. Zero usable patches."));
P(b(0, "So the blockers and the RT probes occupy the same territory at similar density, and the probes are themselves RT initiation sites that reshape coverage locally. There is no window in which a blocker's effect can be read without a probe's effect sitting on top of it. The folder's own test, an RT-stop peak at exactly +19 with a step ratio of 1.38 against 1.12, uses all 40 blockers and so carries that confound; I would not call it settled, and the README itself says the assignment \"has not yet been confirmed against the sample sheet\"."));
P(b(0, [run("This is worth someone's five minutes. ", { bold: true }), run("Pulling the actual sample sheet for the April NGS3 run would settle in one look what three statistical approaches cannot. Until then both NGS3 MALAT1 conditions should be reported as pair B and pair C.")]));
P(b(0, [run("And the thing I actually wanted from NGS3 is not in it. ", { bold: true }), run("The reason to care about blockers is that RT reach is the parameter setting how far probe cross-hybridisation and the locus halo can travel, and it has only ever been inferred in this project, never measured. Measuring it needs coverage decaying away from an isolated initiation site, and with 40 probes at 175 nt median spacing only 4 of them have a kilobase of clear space below. That is not enough. If the next MALAT1 experiment leaves a few deliberate 1 to 2 kb holes in the probe layout, the reach falls straight out of the coverage, and it would constrain component 3 of the model directly.")]));

const doc = new Document({
  numbering,
  styles: { default: { document: { run: { font: FONT, size: SZ } } } },
  sections: [{
    properties: { page: { size: { width: 12240, height: 15840 }, margin: { top: 1440, right: 1440, bottom: 1440, left: 1440 } } },
    children: kids,
  }],
});
Packer.toBuffer(doc).then(buf => { fs.writeFileSync("Regev Lab notes - paraspeckle determinants.docx", buf); console.log("written"); });
