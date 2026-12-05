"""Build the presentation preparation guide as a PDF (docs/PRESENTATION_GUIDE.pdf).

Written in plain language for readers new to bioinformatics, but keeping the technical
terms (each is explained in the key-terms table). Organised by the five evaluation areas:
problem/dataset/questions, methodology, analysis of results (with each figure explained),
visualizations and delivery, and Q&A. All numbers come from results/.

Usage:
    python -m src.guide_pdf   (after the analysis modules and src.report_pdf)
"""

from __future__ import annotations

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.platypus import KeepTogether, PageBreak, SimpleDocTemplate, Spacer

from src.report_pdf import BODY, FIG, P, ROOT, bullets, captioned, figure

OUT = ROOT / "docs" / "PRESENTATION_GUIDE.pdf"


def say(text: str):
    return P(f"<b>Say:</b> <i>“{text}”</i>")


def fig(code: str, file: str, width: float, caption: str, see: str, read: str, means: str) -> list:
    """A figure with three plain-language explanations underneath."""
    return [figure(FIG / file, width, f"<b>Figure {code}.</b> {caption}"),
            P(f"<b>What you see:</b> {see}"),
            P(f"<b>How to read it:</b> {read}"),
            P(f"<b>What it means:</b> {means}"),
            Spacer(1, 4)]


def qa(items: list[tuple[str, str]], start: int) -> list:
    return [KeepTogether([P(f"<b>Q{i}. {q}</b>"), P(a)]) for i, (q, a) in enumerate(items, start=start)]


def footer(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont(BODY, 9)
    canvas.drawCentredString(A4[0] / 2, 1.2 * cm, f"Presentation preparation guide  |  page {doc.page}")
    canvas.restoreState()


def build() -> list:
    s: list = []
    # ------------------------------------------------------------------ cover
    s += [P("Presentation Preparation Guide", "title"),
          P("Molecular Signatures of Convergent Evolution: Comparative Sequence Analysis of "
            "Independently Evolved Luciferases", "sub"),
          Spacer(1, 8),
          P("This guide explains the project from the ground up, in plain words, so you can present and "
            "defend it. Technical terms are kept, because the professor will expect them, and each one is "
            "explained in Table 1. Every number comes from the project's result files."),
          P("<b>The whole project in four sentences.</b> Many living things make light, and each group "
            "evolved its light-making protein from a <i>different, unrelated</i> protein. We asked whether "
            "these proteins became alike at the molecular level. They share no sequence, and their chemistry "
            "mostly reflects their ancestors. One weak pattern survived a strict test: light-making proteins "
            "carry slightly more aromatic amino acids than their non-glowing relatives, mostly on the "
            "protein surface.")]
    s += captioned("Table 1. Key terms in plain words (read this first).", [
        ["Term", "Plain meaning"],
        ["Luciferase / luciferin", "The enzyme that makes light / the small molecule it burns to make light"],
        ["Photoprotein", "A light-making protein triggered by calcium (e.g. aequorin from jellyfish); not a classic luciferase"],
        ["Convergent evolution", "Unrelated ancestors evolve the same function (like wings in birds and bats)"],
        ["Parallel evolution", "The same ancestral protein family is turned into the same function twice, independently"],
        ["Homology", "Two proteins are related by a common ancestor"],
        ["Control", "A close non-glowing relative of a luciferase, from the same protein family"],
        ["Sequence identity", "Percent of positions with the same amino acid after aligning two proteins"],
        ["Global / local alignment", "Needleman-Wunsch lines up whole proteins; Smith-Waterman finds the best-matching piece"],
        ["BLOSUM62", "A score table saying how likely one amino acid swaps for another"],
        ["z-score (alignment)", "How far a real alignment score is above scores of shuffled (scrambled) sequences. "
         "About 0 = no better than random; above 3 = probably real"],
        ["BLAST, E-value", "Fast homology search; E-value = how many hits this good you would expect by pure chance"],
        ["Motif (PROSITE)", "A short sequence pattern that marks a protein family"],
        ["Tryptic peptide", "A piece left after the enzyme trypsin cuts a protein, as in mass spectrometry"],
        ["GRAVY", "Average hydrophobicity (water-repelling). Negative = water-loving"],
        ["Aromaticity", "Fraction of aromatic (ring-containing) amino acids: F, W, Y"],
        ["pI", "Isoelectric point: the pH at which the protein has no net charge"],
        ["PCA", "Squashes many features into 2 axes so similar proteins appear close together"],
        ["Ward clustering, ARI", "Groups proteins automatically; ARI scores the match with true families (1 perfect, 0 chance)"],
        ["Kruskal-Wallis", "Tests whether groups differ, using ranks (no normal-distribution assumption)"],
        ["p-value", "How surprising the result would be if there were no real effect. Below 0.05 = significant"],
        ["Sign test", "Counts how many families point the predicted way, like counting coin flips"],
        ["Permutation test", "Shuffle the labels many times to see how often chance alone gives our result"],
        ["Holm correction", "Adjusts p-values when testing several things, so we do not get lucky by testing a lot"],
        ["Pre-registration", "Writing the prediction down before seeing the new data, so we cannot fit it afterwards"],
        ["Pseudo-replication", "Counting related (non-independent) data points as if they were independent"],
        ["AlphaFold, pLDDT", "AI that predicts 3D protein structure; pLDDT is its confidence (0-100, above 70 is reliable)"],
        ["C-alpha burial", "Count of neighbouring atoms within 10 Å: many = buried in the core, few = on the surface"],
    ], [4.2, 12.8])

    # ------------------------------------------------------------------ 1
    s += [PageBreak(), P("1. Problem statement, dataset and research questions", "h1"),
          P("1.1 The problem and why it matters", "h2"),
          *bullets([
              "<b>Domain:</b> comparative protein bioinformatics and molecular evolution.",
              "<b>Background:</b> bioluminescence (living light) evolved independently many times. Each time, "
              "a <b>luciferase</b> enzyme oxidises a <b>luciferin</b> and light comes out.",
              "<b>The puzzle:</b> each lineage built its luciferase from a different protein family. Beetles "
              "used an acyl-CoA synthetase (ACS), <i>Renilla</i> (sea pansy) a haloalkane dehalogenase (HLD), "
              "bacteria a flavin monooxygenase, jellyfish a calcium-binding EF-hand protein, a deep-sea shrimp a "
              "lipocalin-like protein. Same job, different ancestors: <b>convergent evolution</b>.",
              "<b>Motivation:</b> a shared signature could help find new luciferases or engineer brighter ones. "
              "If there is none, that is also a finding: nature solved one problem in many unrelated ways.",
              "<b>Why proteins, not DNA:</b> unrelated genes share nothing at DNA level, and the function lives "
              "in the protein.",
          ]),
          say("Bioluminescence evolved independently dozens of times, each time from a different, unrelated "
              "protein. They converged in function. We ask whether they also converged in sequence or chemistry.")]

    s += [P("1.2 Research questions", "h2")]
    s += captioned("Table 2. Research questions and how each was tested.", [
        ["Question", "In plain words", "How we tested it"],
        ["RQ1 (H1)", "Do unrelated light-making proteins share any sequence, motif or peptide? (We expect: no)",
         "Alignment + z-scores, dot plots, BLAST, motif scan, trypsin peptides, trees"],
        ["RQ2", "Is a protein's chemistry decided by its ancestors or by making light?",
         "PCA, clustering (ARI), Kruskal-Wallis"],
        ["RQ3 (H2)", "Is every luciferase shifted in the <i>same direction</i> away from its own non-glowing relatives?",
         "Sign test and within-family permutation test, pre-registered"],
        ["RQ4 (exploratory)", "Do proteins burning the same luciferin (coelenterazine) look alike?",
         "Exact test over all 210 sets of 4 families"],
        ["RQ5 (exploratory)", "If there is a shift, is it inside the protein or on its surface?",
         "AlphaFold 3D models, burial, permutation test"],
    ], [2.6, 8.2, 6.2])
    s += [P("<b>Null hypothesis (H0) for H2:</b> properties are inherited from the family, and the luciferase-vs-"
            "control differences point in random directions. \"Exploratory\" means the test was designed after "
            "seeing earlier results, so it is a lead, not proof.")]

    s += [P("1.3 The dataset", "h2"),
          *bullets([
              "<b>Sources:</b> UniProt (76 proteins) and NCBI Protein (5). 3D models from the AlphaFold Database.",
              "<b>Size: 81 proteins</b> = <b>62 light-making</b> proteins in <b>10 families</b> (<b>11 independent "
              "origins</b>: the <i>Renilla</i>-type family holds two separate origins) + <b>19 non-glowing controls</b> "
              "in 7 of the families.",
              "<b>Structure:</b> one file, <i>data/seeds.csv</i>, lists every protein with its ID, source, family, "
              "role (luciferase or control), organism and the <b>reason</b> it was included. The code downloads "
              "from it and re-checks every record against live UniProt.",
              "<b>Features computed for each protein:</b> length, weight, pI, GRAVY, aromaticity and the percentage "
              "of each of the 20 amino acids. Across families we compare composition features, not length or "
              "weight (size mostly reflects how many domains a protein has).",
          ])]
    s += captioned("Table 3. The dataset.", [
        ["Family", "Glowing", "Controls (non-glowing relatives)", "Ancestral protein family"],
        ["Firefly", "8", "2 (fruit-fly CG6178, mealworm luciferase-like)", "ACS"],
        ["Click beetle", "4", "1 (non-glowing click beetle AbLL)", "ACS, separate origin from fireflies"],
        ["Renilla-type", "3 (2 Renilla, 1 brittle star)", "3 dehalogenases", "HLD, recruited twice"],
        ["Bacterial LuxA", "10", "3 (SsuD)", "Flavin monooxygenase"],
        ["Fungal Luz", "9", "3 (Luz proteins of non-glowing fungi)", "Luz family"],
        ["Photoprotein (new)", "6", "4 (3 calcium-binding proteins, calmodulin)", "EF-hand"],
        ["Oplophorus shrimp (new)", "1", "3 (fatty-acid-binding proteins)", "Lipocalin-like"],
        ["Copepod / Dinoflagellate / Ostracod", "10 / 8 / 3", "none available", "Unique families"],
        ["<b>Total</b>", "<b>62</b>", "<b>19</b>", "<b>11 origins</b>"],
    ], [4.4, 3, 5.6, 4], bold_last=True)
    s += [P("<b>Preprocessing (cleaning) rules.</b>"),
          *bullets([
              "Must have <b>experimental evidence</b> of making light; sequences must be <b>complete</b> (a few "
              "near-complete ones are kept and flagged <i>allow_partial</i>).",
              "No two sequences in a family may be <b>97% identical or more</b>, so near-copies do not inflate the counts.",
              "Expert-reviewed (Swiss-Prot) entries preferred; every record versioned and checked.",
              "Controls for the two new families were picked by a fixed rule <b>without looking at their properties</b>.",
          ]),
          P("<b>Why this dataset fits:</b> it spans many independent origins, and 7 families have matched "
            "relatives. Comparing a luciferase with its own relative cancels out everything inherited from the "
            "family; whatever difference is left may relate to making light. <b>Weak spots</b> (say them "
            "yourself): photoproteins are calcium-triggered, not classic luciferases, so results are also shown "
            "without them; the shrimp family has only one glowing protein; three families have no controls; "
            "signal peptides were kept."),
          say("We have 81 proteins: 62 light-making proteins from 10 families and 11 origins, plus 19 non-glowing "
              "relatives. The relatives are the key: comparing each luciferase with its own relatives separates "
              "what it inherited from what is linked to making light.")]

    # ------------------------------------------------------------------ 2
    s += [PageBreak(), P("2. Methodology", "h1"),
          P("Think of the pipeline as five ways of looking at the same 81 proteins: <b>sequence</b>, "
            "<b>homology search</b>, <b>motifs and peptides</b>, <b>chemical properties</b> and <b>3D structure</b>. "
            "The first three test RQ1; properties test RQ2 and RQ3; structure tests RQ5. Each stage writes files "
            "that the next stage reads (e.g. <i>seeds.csv</i> to <i>features.csv</i> to the statistics). Everything "
            "runs in Python 3.13 (Biopython, pandas, NumPy, SciPy, scikit-learn, Matplotlib) plus local BLAST+, "
            "and re-runs from one notebook.")]
    s += captioned("Table 4. The 13 experiments: what, how and why.", [
        ["#", "Experiment and how it works", "Why we did it"],
        ["E1", "<b>Properties</b> (ProtParam): GRAVY, pI, aromaticity, 20 amino-acid %",
         "Proteins can share chemistry even when sequences differ"],
        ["E2", "<b>Pairwise alignment</b> of all 3,240 pairs: global (Needleman-Wunsch) for identity, local "
         "(Smith-Waterman) for a score. BLOSUM62; gap penalties -10 open, -0.5 extend. <b>z-score</b>: scramble "
         "one protein 20 times, re-align, and see how far the real score is above the scrambled ones",
         "Identity alone fools you: any two random proteins reach about 20%. The z-score tells chance from real"],
        ["E3", "<b>Dynamic programming by hand</b>: filled the Needleman-Wunsch score table for HEAGAWGHEE vs "
         "PAWHEAE; score -8, same as Biopython", "Shows we understand the algorithm, not just the library"],
        ["E4", "<b>Dot plots</b>: slide a 10-letter window along both proteins; put a dot where they match well "
         "(BLOSUM62 score 23 or more)", "A picture of similarity: a diagonal line means related"],
        ["E5", "<b>BLAST</b>: every protein searched against all others; keep hits with E below 0.001",
         "The standard, most sensitive homology test"],
        ["E6", "<b>Trees</b>: neighbour joining on Poisson-corrected distance, <b>inside each family only</b>, "
         "rooted on a control", "Checks the data make biological sense; unrelated proteins cannot share one tree"],
        ["E7", "<b>Motif scan</b>: every PROSITE pattern known for these proteins turned into a search pattern "
         "(regex) and run on all 81", "A shared short motif would be a signature even if whole proteins differ"],
        ["E8", "<b>Trypsin digest</b>: cut after K or R (not before P), keep 6-30 letter pieces, compute mass",
         "Mass-spectrometry view: shared sequence would give shared peptides"],
        ["E9", "<b>Clustering and statistics</b>: PCA, Ward clustering into 10 groups vs true families (ARI), "
         "Kruskal-Wallis, sign test", "Does chemistry group by family or by function?"],
        ["E10", "<b>AlphaFold confidence</b> (pLDDT) for each predicted structure", "Know which 3D models to trust"],
        ["E11", "<b>Pre-registered test</b> with a within-family permutation test (explained below)",
         "Test RQ3 fairly, without fitting the data"],
        ["E12", "<b>Substrate test</b>: are the 4 coelenterazine families closer in chemistry than random sets of 4?",
         "Does the luciferin shape the protein?"],
        ["E13", "<b>Surface vs core</b>: split each AlphaFold model into buried and exposed residues and compare",
         "Where in the protein does any difference sit?"],
    ], [1.1, 9.4, 6.5])

    s += [P("2.1 Three rules that make the analysis fair", "h2"),
          *bullets([
              "<b>Compare like with like.</b> Each luciferase is compared with its own non-glowing relatives, so "
              "family traits cancel out.",
              "<b>Count families, not proteins.</b> Ten firefly luciferases share one ancestor, so they are one "
              "piece of evidence, not ten. Counting them as ten is <b>pseudo-replication</b>.",
              "<b>Always compare with chance.</b> Every similarity claim is measured against scrambled sequences "
              "(z-score), chance hits (E-value) or shuffled labels (permutation).",
          ])]

    s += [P("2.2 The new (novelty) tests, explained simply", "h2"),
          P("<b>Pre-registration (E11).</b> In our first 5 families, every luciferase was less hydrophobic and more "
            "aromatic than its relatives. But we spotted this <i>after</i> looking, so testing it on the same data "
            "would be circular. So we wrote the prediction into the project plan and committed it to git "
            "(commit <i>d2978e2</i>) <b>before</b> downloading two new, independent families (photoproteins and "
            "the Oplophorus shrimp). The git date proves the order."),
          P("<b>Within-family permutation test (E11).</b> Imagine each family as a separate box of cards marked "
            "\"glowing\" or \"control\". (1) Measure how different the glowing proteins are from the controls in "
            "each box, in standard units (z-scores), and add up over the boxes. (2) Shuffle the cards <b>only "
            "inside each box</b> and measure again. (3) Repeat 10,000 times (random seed 1, so it is reproducible). "
            "(4) The p-value is the share of shuffles that look at least as extreme as the real data. Because cards "
            "never move between boxes, family ancestry cannot fake a result."),
          P("<b>Safety checks.</b> <b>Holm correction</b> for testing two properties. <b>Robustness</b>: re-run "
            "with the two beetle families merged (they share an ancestor), without photoproteins, and leaving out "
            "each family in turn. <b>Calibration</b>: on 500 random, meaningless features the test should say "
            "\"significant\" about 5% of the time; it said 4%, so it is not biased."),
          P("<b>Substrate test (E12).</b> Average each family's chemistry into one point (a centroid), measure the "
            "distance between those points, and check whether the 4 coelenterazine families sit closer together "
            "than every other possible set of 4 families (all 210 sets checked: an exact test)."),
          P("<b>Surface vs core (E13).</b> In each AlphaFold model, count how many atoms surround each amino acid "
            "(within 10 Å). Many neighbours = <b>buried</b> (core); few = <b>exposed</b> (surface); the "
            "cut-off is each protein's median. Only confident residues (pLDDT 70 or more) are used. Then compare "
            "aromatic % and hydrophobicity, glowing vs control, with the same permutation test."),
          say("We noticed a pattern, wrote the prediction into git, and only then added two new families. Our test "
              "shuffles labels only inside each family, so ancestry cannot fake a signal, and we checked on random "
              "data that it gives false alarms only at the expected rate.")]

    # ------------------------------------------------------------------ 3
    s += [PageBreak(), P("3. Analysis of results (with every figure explained)", "h1"),
          P("Present the results as three acts: <b>(1)</b> no shared sequence, <b>(2)</b> chemistry follows "
            "ancestry, <b>(3)</b> one weak signal, tested strictly. Each figure has three notes: what you see, "
            "how to read it, and what it means. Section 4 says when to show each one.")]

    s += [P("Act 1: no shared sequence (answers RQ1)", "h2")]
    s += captioned("Table 5. Alignment results by pair type.", [
        ["Pair type", "Pairs", "Median identity", "Median z-score", "Meaning"],
        ["Same family", "209", "68%", "130", "Clearly related"],
        ["Luciferase vs its own control", "113", "30%", "15", "Still related (same ancestor)"],
        ["Firefly vs click beetle", "32", "49%", "137", "Related: both from ACS"],
        ["All other cross-family pairs", "1,650", "20%", "0", "Same as random"],
    ], [5, 1.6, 2.6, 2.4, 5.4])
    s += fig("A", "similarity_by_category.png", 14,
             "Identity (left) and Smith-Waterman z-score (right) for each type of protein pair.",
             "Two box plots. Each box covers the middle half of the pairs in that group; the red line in the "
             "box is the median (middle value). The dashed line on the right is z = 3.",
             "Compare the last box (unrelated families) with the others. On the left it still sits at about 20%, "
             "which looks like \"some\" similarity. On the right it sits on zero.",
             "The 20% is just chance: two scrambled proteins score the same. Unrelated luciferases share no "
             "sequence. Of 1,650 unrelated pairs, 45 passed z = 3 (max 6.7); with so many tests a few such "
             "flukes are expected, and BLAST confirmed none.")
    s += fig("B", "identity_heatmap.png", 11.5,
             "Identity between every pair of the 81 proteins, sorted by family (white lines separate families).",
             "A grid: each row and column is one protein; the colour of a square is their identity. Yellow = "
             "high, dark purple = low.",
             "Bright squares along the diagonal are families matching themselves. Look off the diagonal: it is "
             "dark everywhere except one green patch, where fireflies meet click beetles.",
             "Similarity stays inside families. The one bridge is the two beetle groups, which share an ancestor "
             "(ACS), so that is ancestry, not convergence.")
    s += fig("C", "dotplots.png", 16,
             "Dot plots: two fireflies; firefly vs a non-glowing ACS relative (AbLL); firefly vs bacterial LuxA.",
             "Each panel compares two proteins: positions along protein A on one axis, protein B on the other. "
             "A dot means the two stretches match well.",
             "A solid diagonal line = similar along the whole length (479 dots). A broken diagonal = related "
             "but changed over time (334 dots). Scattered dots = nothing in common (6 dots).",
             "The visual version of Table 5: same family is a line, unrelated families are noise.")
    s += [P("<b>The other sequence tests agree.</b>"),
          *bullets([
              "<b>BLAST:</b> 684 significant hits; the only hits between families are fireflies with click beetles.",
              "<b>Motifs:</b> 4 PROSITE patterns found, none shared by independent families. The AMP-binding motif "
              "appears in beetle luciferases <i>and</i> their controls, so it marks the ACS family, not light. The "
              "bacterial luciferase motif is in all LuxA and in no control.",
              "<b>Peptides:</b> of 1,976 trypsin peptides only 2 appear in two families (both beetles). Each "
              "family has its own mass fingerprint.",
              "<b>Hand DP table:</b> score -8, the same as Biopython.",
          ])]
    s += fig("D", "trees.png", 12,
             "Neighbour-joining trees, one per family. [control] marks non-glowing relatives.",
             "Each tree shows how related the proteins in one family are. The x-axis is evolutionary distance "
             "(substitutions per site): the further right two names end, and the deeper their branches join, "
             "the more different they are.",
             "Look at the Renilla-type tree (top right). The brittle-star luciferase (<i>Amphiura filiformis</i>) "
             "joins its own non-glowing dehalogenase (also <i>Amphiura</i>), not the <i>Renilla</i> luciferases.",
             "The trees match known biology, which shows our data behave sensibly. The brittle-star result "
             "independently repeats a 2025 paper (Lau et al.): the same enzyme family became a luciferase twice "
             "(parallel evolution).")
    s += [say("Six independent methods agree: unrelated luciferases share no sequence. The only exception, fireflies "
              "and click beetles, comes from a shared ancestor, not convergence.")]

    s += [P("Act 2: chemistry follows ancestry (answers RQ2)", "h2")]
    s += fig("E", "pca_features.png", 11.5,
             "PCA of 23 composition features for the 62 luciferases, coloured by family.",
             "Each dot is one luciferase. PCA squashes 23 numbers into 2 axes: PC1 keeps 25% of the variation, "
             "PC2 19%. Dots that are close have similar chemistry.",
             "Dots of the same colour sit together. The title gives ARI = 0.82: when the computer groups the "
             "proteins on its own, it almost reproduces the 10 real families (1 would be perfect).",
             "Chemistry is a fingerprint of ancestry, not of light-making. Most mix-ups are fireflies with click "
             "beetles, which are relatives.")
    s += fig("F", "feature_boxplots.png", 15,
             "Four properties per family: luciferases as boxes, non-glowing controls as red crosses.",
             "Four panels: GRAVY, pI, aromaticity, cysteine %. One box per family.",
             "The boxes are at very different heights from family to family (Kruskal-Wallis p between "
             "1.8 x 10<super>-8</super> and 3.3 x 10<super>-7</super>). Within a family, the red crosses sit "
             "near the box but a little shifted.",
             "Families differ hugely, so comparing all luciferases together would be meaningless. We must compare "
             "each luciferase with its own relatives (the red crosses). That small shift is what RQ3 tests.")

    s += [P("Act 3: one weak signal, tested strictly (answers RQ3)", "h2")]
    s += fig("G", "control_differences.png", 15,
             "Luciferase minus control (medians) for the 7 families with controls.",
             "Two bar charts: GRAVY (left) and aromaticity (right). A bar to the left (red) means the luciferase is "
             "lower than its relatives; to the right (blue) means higher.",
             "Look at whether the colours agree across families. Aromaticity is blue in 6 of 7. GRAVY is red in "
             "6 of 7, but Oplophorus has one long blue bar.",
             "This is the raw evidence for RQ3. The next figure shows what happened when we tested it properly.")
    s += [P("<b>The test.</b> The pattern \"less hydrophobic and more aromatic\" came from the first 5 families. "
            "We predicted it would also hold in the 2 new families. It did <b>not</b>: each new family broke one "
            "half of the prediction.")]
    s += captioned("Table 6. Pre-registered prediction on the two new families (luciferase minus control).", [
        ["New family", "GRAVY (predicted lower)", "Aromaticity (predicted higher)"],
        ["Photoprotein", "-0.32: as predicted", "-0.007: wrong way (tiny)"],
        ["Oplophorus shrimp", "+0.76: wrong way (large)", "+0.032: as predicted"],
    ], [5, 6, 6])
    s += fig("H", "h2_replication.png", 15,
             "Difference between luciferase and controls per family, in standard-deviation (SD) units. Blue: "
             "the 5 original families. Orange: the 2 new, pre-registered families.",
             "One bar per family. SD units put both properties on the same scale: a bar of 1 means the "
             "luciferase differs by one typical spread of that property.",
             "GRAVY (left): all bars point left except one huge orange bar to the right, Oplophorus at +3.7 SD. "
             "Aromaticity (right): all point right except one small orange bar, photoproteins at -0.36 SD.",
             "One exception is huge and wipes out the GRAVY pattern; the other is tiny, so the aromaticity "
             "pattern survives. Table 7 gives the statistics.")
    s += captioned("Table 7. Statistical tests across all 7 families with controls.", [
        ["Test", "Families in predicted direction", "Sign test p", "Permutation p (Holm)", "Verdict"],
        ["GRAVY lower", "6 of 7", "0.0625", "0.55 (0.55)", "Not supported"],
        ["<b>Aromaticity higher</b>", "<b>6 of 7</b>", "0.0625", "<b>0.010 (0.021)</b>", "<b>Supported</b>"],
        ["Aromaticity, beetles merged", "5 of 6", "0.11", "0.014 (0.028)", "Still supported"],
        ["Aromaticity, no photoproteins", "6 of 6", "0.016", "0.009 (0.019)", "Still supported"],
        ["Aromaticity, leave one family out", "5-6 of 6", "-", "0.0003 to 0.072", "Weakest without LuxA"],
    ], [5, 3.3, 2.2, 3.3, 3.2])
    s += [P("<b>How to explain Table 7.</b>"),
          *bullets([
              "<b>Why GRAVY fails although 6 of 7 agree:</b> the permutation test adds up the <i>sizes</i> of the "
              "differences, not just their directions. Oplophorus is so far the wrong way (+3.7 SD) that it cancels "
              "the six small effects.",
              "<b>Why aromaticity passes:</b> p = 0.010 means only about 1 in 100 random shuffles look this strong. "
              "After Holm correction it is still 0.021, below 0.05. It survives merging the beetles and removing "
              "photoproteins.",
              "<b>Why the sign test is not enough:</b> with only 7 families, 6 of 7 can never give a p below "
              "0.0625, however strong the effect. The permutation test uses all proteins and the effect sizes.",
              "<b>Honest caveats:</b> leaving out bacterial LuxA weakens it to p = 0.072, and only one of the two "
              "new families agreed. So we call it a <b>modest association</b>.",
              "<b>Extra (not predicted):</b> cysteine % also differs (p = 0.013); pI shows nothing (p = 0.45).",
          ])]

    s += [P("Exploratory results (answer RQ4 and RQ5)", "h2")]
    s += fig("I", "aromatic_burial.png", 15,
             "Luciferase minus control in buried (dark) and exposed (light) residues, from AlphaFold models.",
             "Paired bars per family. Left: aromatic %. Right: hydrophobicity. Dark = core, light = surface.",
             "In the left panel the light (surface) bars are positive in 6 of 7 families; the dark (core) bars "
             "go both ways. The photoprotein is +4.4 on the surface but -5.1 in the core.",
             "The extra aromatic residues sit on the <b>surface</b> (p = 0.0001), not in the core (p = 0.70). "
             "Hydrophobicity shows nothing in either (p = 0.45 and 0.98). It also explains the photoprotein "
             "\"failure\": its surface gain is cancelled by a core loss when the whole protein is counted.")
    s += [P("<b>Caveat:</b> \"exposed\" also includes the lining of open binding pockets, so we cannot separate "
            "pockets from the general surface. This analysis was planned after E11, so it needs confirming.")]
    s += fig("J", "substrate_distance.png", 10,
             "Chemistry distance between every pair of families. * = uses coelenterazine; the red box groups them.",
             "A grid of families. Colour = how different their average chemistry is: yellow = similar, dark "
             "purple = different.",
             "If sharing a luciferin made proteins alike, the red box would be yellow. It is not: the average "
             "distance inside it is 8.2, while a typical random set of 4 families gives 6.3.",
             "p = 0.995: the coelenterazine families are, if anything, <i>more</i> different than random. Sharing "
             "a luciferin does not make unrelated proteins alike.")
    s += fig("K", "alphafold_plddt.png", 14,
             "AlphaFold confidence (mean pLDDT) for each protein; blue = luciferase, orange = control.",
             "One dot per protein. Shaded bands: above 90 = very high confidence, 70-90 = confident.",
             "Most families sit around 90-97. Copepods sit low (median 56), ostracods 73.",
             "Most 3D models are trustworthy. Copepod luciferases are small, secreted and hard to predict, which "
             "is why E13 uses only residues with pLDDT 70 or more. 76 of 81 proteins have models (the 5 from "
             "NCBI do not).")

    s += [P("Do the results answer the research questions?", "h2")]
    s += captioned("Table 8. Answers.", [
        ["Question", "Answer", "Key evidence"],
        ["RQ1: shared sequence?", "<b>No</b>", "z about 0 for unrelated pairs; BLAST, motifs, peptides agree"],
        ["RQ2: ancestry or function?", "<b>Ancestry</b>", "ARI 0.82; families differ (p below 10<super>-6</super>)"],
        ["RQ3: same-direction shift?", "<b>Partly</b>", "GRAVY no (p 0.55); aromaticity yes (p 0.010, Holm 0.021)"],
        ["RQ4: same luciferin, same chemistry?", "<b>No</b>", "p 0.995"],
        ["RQ5: core or surface?", "<b>Surface</b> (exploratory)", "Surface p 0.0001; core p 0.70"],
    ], [5.2, 3.6, 8.2])
    s += [P("<b>Final answer.</b> Unrelated light-making proteins converged in <b>function, not sequence</b>. "
            "Their chemistry mostly follows ancestry. The one cautious exception is a modest extra share of "
            "aromatic amino acids, mostly on the surface. This is an <b>association, not a cause</b>."),
          P("<b>What is new compared with published work.</b> Papers mostly study one family at a time or compare "
            "families in words; the closest work looks at individual residues inside beetles only (He 2024, Zhang "
            "2020). In our literature search we did <b>not find</b> a number-based test of light-making proteins "
            "against their own relatives across many families, or a test of the shared-luciferin idea. (Say \"we "
            "did not find\", never \"we are the first\".) We also independently repeated two published results: "
            "brittle star vs <i>Renilla</i>, and firefly vs click beetle."),
          P("<b>Limitations:</b> only 7 families have controls; the shrimp family has one glowing protein and "
            "distant controls; photoproteins are not classic luciferases; signal peptides were kept; burial is a "
            "rough stand-in for pocket detection; E12 and E13 are exploratory; this is a course project, not "
            "peer-reviewed. <b>Future work:</b> test more families with controls (ctenophore photoproteins, "
            "<i>Odontosyllis</i>, tunicate luciferase), use real pocket detection on the luciferin site, remove "
            "signal peptides, compare 3D structures directly.")]

    # ------------------------------------------------------------------ 4
    s += [PageBreak(), P("4. Visualizations and delivery", "h1"),
          P("Show each figure at the moment you discuss its result (as in Section 3), never all figures in a "
            "block. The talk follows the story: puzzle, data, method, three acts, answer. Aim for about 15-18 "
            "minutes.")]
    s += captioned("Table 9. Talk flow, what to show and how to move to the next part.", [
        ["Part", "Show", "Time", "Bridge sentence into the next part"],
        ["Puzzle and questions", "Table 2 (questions)", "2 min",
         "To answer this we needed a careful dataset."],
        ["Dataset", "Table 3", "1.5 min",
         "With these proteins, here is how we compared them."],
        ["Method", "Pipeline diagram (final report, Figure 1); Table 4 briefly; the three fairness rules", "3 min",
         "First question: do they share any sequence?"],
        ["Act 1", "Figures A, B, C, then D", "3 min",
         "Sequence says no. But proteins could still share chemistry."],
        ["Act 2", "Figures E, F", "2 min",
         "Chemistry follows ancestry, so we compared each luciferase with its own relatives."],
        ["Act 3", "Figure G, Table 6, Figure H, Table 7", "3 min",
         "Our prediction half-failed. What survived, and where in the protein is it?"],
        ["Exploratory", "Figures I, J (K only if asked)", "2 min",
         "Putting it all together, here is what we can and cannot claim."],
        ["Close", "Table 8, limitations, future work", "1.5 min", "Thank you; we are happy to take questions."],
    ], [2.6, 6, 1.5, 6.9])
    s += [P("<b>Delivery tips</b>"),
          *bullets([
              "Start with the puzzle (\"same job, unrelated proteins\"), not with the code.",
              "For each figure: first say what the axes are, then point to the one thing to notice, then say the "
              "one-line meaning. Do not read the figure title aloud.",
              "Say the failed prediction yourself and with confidence. It shows the test was honest; that is the "
              "strongest sign of good science in the talk.",
              "Always say \"association\", never \"cause\".",
              "Keep backup material ready: the dataset table, the hand DP table (<i>results/dp_example.txt</i>: "
              "HEAGAWGHEE / --P-AWHEAE, score -8), Figure K, and the final report PDF.",
              "If presenting as a team, split by part: dataset and method / Acts 1-2 / Act 3 and conclusion.",
              "If you do not know an answer, say what the code does and what you would test next.",
          ])]

    # ------------------------------------------------------------------ 5
    s += [PageBreak(), P("5. Q&amp;A preparation", "h1"),
          P("Answer in three steps: the direct answer, the reason, then any caveat.")]
    s += [P("Dataset and preprocessing", "h2")]
    s += qa([
        ("Isn't \"no shared sequence\" obvious?",
         "Biologists expect it. We measured it against chance on one dataset with six methods. The new part of "
         "the project is RQ3 to RQ5."),
        ("Convergent vs parallel evolution: which do you have?",
         "Both. Firefly vs bacteria is convergent (unrelated ancestors). <i>Renilla</i> and the brittle star are "
         "parallel (the same dehalogenase family recruited twice)."),
        ("Why only 81 proteins?",
         "Only proteins with experimental evidence. And the unit of evidence is the family: more firefly sequences "
         "would not add independent evidence."),
        ("Why do three families have no controls?",
         "Copepod, dinoflagellate and ostracod luciferases have no well-defined non-glowing relatives. They are "
         "used for RQ1, RQ2 and RQ4, not RQ3."),
        ("Why include photoproteins?",
         "They are an independent light-making system. Because they are calcium-triggered, every result is also "
         "shown without them; aromaticity still holds (p = 0.009)."),
        ("How were the controls chosen?",
         "Close non-glowing relatives from the same protein family. For the new families, by a fixed rule written "
         "before the download, without looking at their properties."),
        ("Why remove sequences 97% identical or more?",
         "Near-copies would over-count well-studied species and bias the results."),
    ], 1)
    s += [P("Methods and algorithms", "h2")]
    s += qa([
        ("Global vs local alignment?",
         "Both fill a score table by dynamic programming. Global (Needleman-Wunsch) aligns the whole proteins. "
         "Local (Smith-Waterman) finds the best matching stretch, never letting scores drop below zero."),
        ("Why BLOSUM62 and these gap penalties?",
         "It is the standard matrix for moderately different proteins and BLAST's default; -10/-0.5 are standard "
         "penalties. Our unrelated pairs are so different that no matrix would create similarity."),
        ("Why is unrelated identity 20% and not 0%?",
         "With gaps allowed, any two proteins line up about 15-25% of letters by chance. That is why we use z-scores."),
        ("How does the z-score work, and why only 20 shuffles?",
         "Scramble one protein (same letters, random order), re-align, repeat 20 times; z = (real score - average "
         "scrambled score) / spread. Twenty is a compute trade-off for 3,240 pairs; it easily separates 0 from 130. "
         "Borderline values are checked by BLAST."),
        ("Why not one tree or one alignment of all luciferases?",
         "They are unrelated, so the alignment would match noise and the tree would be meaningless."),
        ("Why Poisson-corrected distance?",
         "Over long times one position can change several times; d = -ln(1 - p) corrects for the hidden changes."),
        ("Did you use Hidden Markov Models?",
         "Only through Pfam/InterPro domain annotations (built from profile HMMs) when checking proteins. We trained "
         "none, because unrelated proteins cannot form one profile."),
        ("Why composition, not length or weight?",
         "Size reflects the number of domains (the dinoflagellate luciferase has three and is about 1,240 letters "
         "long), not chemistry."),
    ], 8)
    s += [P("Statistics and novelty tests", "h2")]
    s += qa([
        ("What is pre-registration and how do you prove it?",
         "Writing the prediction down before seeing the data. Git commit d2978e2 is dated before the new families "
         "were downloaded."),
        ("Why shuffle labels only inside families?",
         "So that whatever a family inherited moves with it in every shuffle. Only the glowing-vs-control "
         "difference is tested."),
        ("Sign test p = 0.0625 but permutation p = 0.010. Which is right?",
         "Both agree in direction. The sign test only counts directions over 7 families, so 6 of 7 can never go "
         "below 0.0625. The permutation test also uses effect sizes and every protein; it was chosen in advance "
         "and checked on random data, so it is the main test."),
        ("Why does stats.csv say 0.125?",
         "That sign test is two-sided (no direction assumed). The pre-registered one is one-sided because the "
         "direction was predicted."),
        ("GRAVY was 6 of 7 too. Why not significant?",
         "The test adds up sizes. Oplophorus is +3.7 SD the wrong way and cancels six small effects."),
        ("Why Holm correction?",
         "We tested two properties, which raises the chance of a lucky result. Holm adjusts for that and is more "
         "powerful than Bonferroni."),
        ("How do you know the test is fair?",
         "On 500 random features it gave p below 0.05 only 4% of the time, close to the expected 5%."),
        ("Is aromaticity driven by one family?",
         "Leaving out LuxA weakens it to p = 0.072; others leave it significant. That is why we call it modest."),
        ("Why is 0.0001 the smallest p-value?",
         "With 10,000 shuffles (plus 1) the minimum is 1/10,001. No shuffle beat the real data."),
        ("Aren't E12 and E13 data-dredging?",
         "They are labelled exploratory, designed after E11, and the burial test is two-sided. They are leads that "
         "need confirmation."),
        ("Why 10 Å, a median split and pLDDT 70?",
         "Standard simple choices. The median split makes \"buried\" relative to each protein, so size does not "
         "matter. pLDDT below 70 means unreliable positions."),
    ], 16)
    s += [P("Results and contribution", "h2")]
    s += qa([
        ("Did the project succeed if the prediction failed?",
         "Yes. The strict test stopped us reporting a false pattern (GRAVY) and kept a narrower one (aromaticity)."),
        ("Why would aromatic residues be on the surface?",
         "We claim no mechanism. Aromatic amino acids (Tyr, Trp) are common where proteins bind other molecules, "
         "and our \"surface\" includes open binding pockets. Testing this needs real pocket analysis and lab work."),
        ("Does aromaticity cause light production?", "No. It is an association only."),
        ("Why do fireflies and click beetles share sequence?",
         "Both made their luciferase from the same ACS family, independently. That is shared ancestry (49% "
         "identity), which is why we also merge them in a robustness test."),
        ("What is your contribution?",
         "A curated dataset with matched relatives; a fair, checked statistical test across families; an honestly "
         "reported pre-registered test; a substrate test; locating the signal in 3D; and two published results "
         "reproduced. We did not find such a cross-family test in the literature."),
        ("What would disprove your aromaticity result?",
         "More independent families with relatives where the direction is mixed, or where dropping one family "
         "removes it. Our own leave-one-out already shows it leans on LuxA."),
        ("How can someone reproduce this?",
         "Run the modules in the order given in CLAUDE.md or execute the notebook. Every protein is listed in "
         "seeds.csv and every random step has a fixed seed."),
    ], 27)

    s += [P("Numbers to remember", "h2")]
    s += captioned("Table 10. Quick reference.", [
        ["Item", "Value"],
        ["Dataset", "81 proteins = 62 glowing + 19 controls; 10 families, 11 origins; 7 with controls"],
        ["Alignment", "3,240 pairs; unrelated: 20% identity, z = 0; same family: 68%, z = 130"],
        ["Other sequence tests", "BLAST 684 hits (cross-family only beetles); 4 motifs, none shared; 2 of 1,976 peptides shared"],
        ["Clustering", "ARI 0.82; PC1 25%, PC2 19%"],
        ["Pre-registration", "Git commit d2978e2"],
        ["Aromaticity / GRAVY", "6 of 7, p 0.010 (Holm 0.021) / 6 of 7, p 0.55"],
        ["Calibration", "4% false alarms (expected 5%)"],
        ["Substrate", "8.2 vs 6.3, p 0.995 (210 sets)"],
        ["Surface vs core", "surface p 0.0001; core p 0.70"],
        ["AlphaFold", "76 of 81 models; copepod median pLDDT 56"],
    ], [4.5, 12.5])
    return s


def run() -> None:
    doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm,
                            topMargin=1.8 * cm, bottomMargin=2 * cm,
                            title="Presentation preparation guide", author="Luciferase project")
    doc.build(build(), onFirstPage=footer, onLaterPages=footer)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    run()
