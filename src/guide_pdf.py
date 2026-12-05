"""Build the presentation preparation guide as a PDF (docs/PRESENTATION_GUIDE.pdf).

Organised around the five evaluation criteria: problem/dataset/questions, methodology,
analysis of results, visualizations and delivery, and Q&A. Reuses the styles and
figures of src.report_pdf. All numbers come from results/ and docs/FINAL_REPORT.md.

Usage:
    python -m src.guide_pdf   (after the analysis modules and src.report_pdf)
"""

from __future__ import annotations

from reportlab.lib.pagesizes import A4
from reportlab.lib.units import cm
from reportlab.platypus import KeepTogether, PageBreak, SimpleDocTemplate, Spacer

from src.report_pdf import BODY, FIG, P, ROOT, S, bullets, captioned, figure

OUT = ROOT / "docs" / "PRESENTATION_GUIDE.pdf"


def say(text: str) -> list:
    """A 'what to say' script paragraph, shown in italics."""
    return [P(f"<b>Say:</b> <i>{text}</i>")]


def qa(items: list[tuple[str, str]]) -> list:
    out = []
    for i, (q, a) in enumerate(items, start=1):
        out.append(KeepTogether([P(f"<b>Q{i}. {q}</b>", "p"), P(f"<b>A.</b> {a}", "p")]))
    return out


def footer(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont(BODY, 9)
    canvas.drawCentredString(A4[0] / 2, 1.2 * cm, f"Presentation preparation guide  |  page {doc.page}")
    canvas.restoreState()


def build() -> list:
    s: list = []
    s += [P("Presentation Preparation Guide", "title"),
          P("Molecular Signatures of Convergent Evolution: Comparative Sequence Analysis of "
            "Independently Evolved Luciferases", "sub"),
          Spacer(1, 10),
          P("This guide follows the five areas on which the professor will evaluate the talk. Every "
            "number comes from the project's own result files and matches the final report "
            "(docs/FINAL_REPORT.pdf). Nothing here is assumed: each method named was implemented, "
            "and each result was produced by the code in <i>src/</i>.")]
    s += captioned("Table 1. Evaluation areas and where they are covered.", [
        ["Evaluation area", "Section", "Suggested talk time"],
        ["1. Problem statement, dataset and research questions", "1", "3 min"],
        ["2. Methodology", "2", "4 min"],
        ["3. Analysis of results", "3", "6 min"],
        ["4. Visualizations and delivery", "4 (the order in which to show each figure)", "woven into 1 to 3"],
        ["5. Q&amp;A", "5 (42 prepared questions)", "after the talk"],
    ], [8, 5.5, 3.5])
    s += [Spacer(1, 6),
          P("<b>Storyline in one breath.</b> Many organisms evolved the ability to make light, each time from "
            "an unrelated protein. We asked whether those proteins also converged at the molecular level. "
            "They did not converge in sequence, and their chemistry mostly follows ancestry. But a "
            "pre-registered test of a pattern we had noticed gave a mixed verdict: hydrophobicity failed "
            "and aromaticity held, mainly on the protein surface.")]

    # ------------------------------------------------------------------ 1
    s += [PageBreak(), P("1. Problem statement, dataset and research questions", "h1")]
    s += [P("1.1 Domain, problem and motivation", "h2"),
          *bullets([
              "<b>Domain.</b> Comparative protein bioinformatics and molecular evolution.",
              "<b>Background.</b> Bioluminescence (light made by living organisms) evolved independently many "
              "times. In each case an enzyme called a <b>luciferase</b> oxidises a small molecule, a "
              "<b>luciferin</b>, and light is released.",
              "<b>The puzzle.</b> Different lineages recruited luciferases from unrelated protein families: "
              "acyl-CoA synthetases in beetles, haloalkane dehalogenases in the sea pansy <i>Renilla</i>, "
              "flavin monooxygenases in bacteria, calcium-binding EF-hand proteins in jellyfish, "
              "a lipocalin-like protein in a deep-sea shrimp. Same function, different ancestors: "
              "<b>convergent evolution</b>.",
              "<b>Motivation.</b> If a shared molecular signature exists, it could help recognise unknown "
              "luciferases and guide enzyme engineering. If none exists, nature found many unrelated "
              "solutions to the same problem. Both answers are informative.",
              "<b>Why proteins and not DNA.</b> Unrelated genes share nothing at DNA level, and function "
              "lives in the protein. (The original proposal said 'shared DNA'; we changed it to protein "
              "for this reason and recorded the decision.)",
          ]),
          *say("Bioluminescence evolved independently dozens of times, and each time evolution turned a "
               "different, unrelated protein into a light-making enzyme. They converged in function. "
               "Our project asks whether they also converged in sequence or in chemistry.")]

    s += [P("1.2 Research questions and hypotheses", "h2")]
    s += captioned("Table 2. Research questions.", [
        ["", "Question or hypothesis", "How tested"],
        ["RQ1 / H1", "Do independent luminous families share any sequence, motif or peptide?",
         "Alignment with shuffle z-scores, dot plots, BLAST, PROSITE scan, trypsin peptides, trees"],
        ["RQ2", "Is a protein's chemistry set by ancestry or by being luminous?",
         "PCA, Ward clustering with adjusted Rand index, Kruskal-Wallis"],
        ["RQ3 / H2", "Does each luciferase differ from its own non-luminous relatives in the same "
         "direction across families?", "Sign test and within-family permutation test (pre-registered)"],
        ["RQ4 (exploratory)", "Do proteins that use the same luciferin (coelenterazine) converge in composition?",
         "Exact test over all 210 four-family sets"],
        ["RQ5 (exploratory)", "If there is a shift, is it in the core or on the surface?",
         "AlphaFold models, C-alpha burial, permutation test"],
    ], [2.6, 8, 6.4])
    s += [P("<b>H0 for H2.</b> Properties are set by family ancestry, and the luciferase-minus-control "
            "differences point in random directions.")]

    s += [P("1.3 Dataset", "h2"),
          *bullets([
              "<b>Sources.</b> UniProt (76 proteins, the main source) and NCBI Protein (5 sequences not in "
              "UniProt). Structures come from the AlphaFold Database.",
              "<b>Size.</b> <b>81 proteins</b>: <b>62 luminous</b> in <b>10 families</b> (<b>11 independent "
              "origins</b>, because the <i>Renilla</i>-type family contains two separate recruitments) and "
              "<b>19 non-luminous controls</b> in 7 families.",
              "<b>Structure.</b> <i>data/seeds.csv</i> is the single source of truth, one row per protein: "
              "accession, source, family, role (luciferase or control), label, organism, flags and a "
              "written reason for inclusion. <i>src/download.py</i> builds <i>data/curated/</i> from it; "
              "<i>src/verify_data.py --live</i> re-checks every record against live UniProt.",
              "<b>Features.</b> From each sequence: length, molecular weight, isoelectric point (pI), "
              "GRAVY (mean hydrophobicity, Kyte-Doolittle), aromaticity (fraction of F, W, Y) and the "
              "percentage of each of the 20 amino acids. Cross-family comparisons use composition-type "
              "features (not length or weight, which mostly reflect domain architecture).",
          ])]
    s += captioned("Table 3. The curated dataset.", [
        ["Family", "Luminous", "Controls", "Ancestral family"],
        ["Firefly", "8", "2 (Drosophila CG6178, Tenebrio luciferase-like)", "Acyl-CoA synthetase (ACS)"],
        ["Click beetle", "4", "1 (non-luminous click beetle AbLL)", "ACS, independent origin"],
        ["Renilla-type", "3 (2 Renilla, 1 brittle star)", "3 dehalogenases (LinB, DhaA, DafA)",
         "Haloalkane dehalogenase, recruited twice"],
        ["Bacterial LuxA", "10", "3 (SsuD)", "Luciferase-like monooxygenase"],
        ["Fungal Luz", "9", "3 (Luz-domain proteins, non-luminous fungi)", "Luz family"],
        ["Photoprotein (new)", "6", "4 (3 sarcoplasmic Ca-binding proteins, calmodulin)", "EF-hand"],
        ["Oplophorus shrimp (new)", "1", "3 (fatty-acid-binding proteins)", "Lipocalin / calycin"],
        ["Copepod", "10", "none", "Unique"],
        ["Dinoflagellate", "8", "none", "Unique, three-domain enzyme"],
        ["Ostracod", "3", "none", "Cypridinid"],
        ["<b>Total</b>", "<b>62</b>", "<b>19</b>", "<b>11 independent origins</b>"],
    ], [3.8, 3.2, 6, 4], bold_last=True)
    s += [Spacer(1, 4), P("1.4 Preprocessing and curation rules", "h2"),
          *bullets([
              "Functional evidence of light production is required for every luminous protein.",
              "Sequences must be complete. A few near-complete clones and 3 mature-chain controls (no "
              "initiator Met) are kept and flagged <i>allow_partial</i>.",
              "Within a family, no two sequences may be 97% identical or more, so near-duplicates do not "
              "inflate the statistics.",
              "Reviewed (Swiss-Prot) entries are preferred. Every record is versioned and hashed.",
              "Controls for the two new families were chosen by a fixed rule (reviewed, same superfamily, "
              "one per phylum or order) <b>without looking at their properties</b>.",
              "Analysis uses <i>data/curated/</i> only, never <i>data/raw/</i>.",
          ]),
          P("<b>Why this dataset suits the question.</b> (1) It covers many independent origins, which a "
            "convergence question needs. (2) Seven families have matched non-luminous relatives, so each "
            "luciferase can be compared with its own kin and inherited family traits cancel out. (3) It "
            "is fully reproducible from one CSV."),
          P("<b>Honest caveats.</b> Photoproteins are Ca<super>2+</super>-triggered, not classic turnover "
            "enzymes, so every result is also reported without them. Oplophorus has a single luminous "
            "sequence and distant controls. Copepod, dinoflagellate and ostracod have no controls. "
            "Signal peptides were kept."),
          *say("Our dataset has 81 proteins: 62 light-producing proteins from 10 families, covering 11 "
               "independent origins, plus 19 non-luminous relatives. The relatives matter most. For "
               "example, firefly luciferase is compared with a fruit-fly enzyme from the same family, so "
               "we separate what a protein inherited from what is associated with making light.")]

    # ------------------------------------------------------------------ 2
    s += [PageBreak(), P("2. Methodology", "h1"),
          P("The pipeline (report Figure 1) runs from public databases to curated dataset, then five parallel analyses "
            "(sequence, homology search, motifs and peptides, properties, structure), which feed the "
            "statistical tests. Stages connect through shared files: <i>seeds.csv</i> feeds "
            "<i>features.csv</i> and the alignment tables; those feed clustering, trees and the "
            "convergence tests; AlphaFold models feed the burial analysis."),
          P("Environment: Python 3.13, Biopython 1.86, pandas, NumPy, SciPy, Matplotlib, scikit-learn, "
            "local BLAST+ 2.17.0. The whole pipeline re-runs from one notebook with zero errors.")]
    s += captioned("Table 4. Pipeline, algorithms and the reason for each.", [
        ["Step", "Module", "What it does and how", "Why we used it"],
        ["E1 Properties", "features.py",
         "Biopython ProtParam: GRAVY (Kyte-Doolittle mean), pI, aromaticity, 20 amino-acid %",
         "Proteins can converge in composition even when sequences differ"],
        ["E2 Pairwise similarity", "align.py",
         "All 3,240 pairs. Global Needleman-Wunsch identity; local Smith-Waterman score. BLOSUM62, gap "
         "open -10, extend -0.5. z-score: shuffle sequence B 20 times, z = (score - mean) / SD",
         "Identity alone misleads (random proteins reach about 20%); the z-score gives a chance baseline"],
        ["E3 DP by hand", "align.py",
         "Hand-coded Needleman-Wunsch table on HEAGAWGHEE vs PAWHEAE, gap -8; score -8 equals Biopython",
         "Shows the algorithm is understood, not just called"],
        ["E4 Dot plots", "dotplot.py",
         "10-residue window slides over both sequences; dot where BLOSUM62 window score is 23 or more",
         "Visual form of similarity: diagonal means homology"],
        ["E5 BLAST", "blast.py",
         "Local BLAST+ blastp all-vs-all, E below 10<super>-3</super>. Run in a temp folder because "
         "BLAST cannot read paths with spaces",
         "Most sensitive standard homology test, with calibrated E-values"],
        ["E6 Trees", "phylo.py",
         "Poisson distance d = -ln(1 - p), neighbour joining, <b>within families only</b>, rooted on the "
         "most distant control (midpoint if none)",
         "Checks the data behave sensibly; unrelated proteins cannot be aligned into one tree"],
        ["E7 Motifs", "motifs.py",
         "Every PROSITE pattern UniProt lists for the dataset is converted to a regex and scanned "
         "against all proteins",
         "A shared local motif would be a signature even if whole proteins differ (multiple pattern matching)"],
        ["E8 Trypsin digest", "digest.py",
         "Cut after K or R unless next is P; keep 6-30 aa; monoisotopic mass",
         "Mass-spectrometry view: shared sequence implies shared peptides"],
        ["E9 Clustering and tests", "analysis.py",
         "23 standardized composition features; PCA; Ward linkage cut at 10 clusters vs family labels "
         "(adjusted Rand index); Kruskal-Wallis; sign test",
         "Does chemistry group by family or by function?"],
        ["E10 AlphaFold", "structure.py", "Mean pLDDT per model from the AlphaFold DB API",
         "Judges which predicted structures are reliable"],
        ["E11 Pre-registered test", "convergence.py",
         "Within-family label permutation (10,000, seed 1), Holm correction, robustness runs, calibration",
         "Tests H2 without circular reasoning"],
        ["E12 Substrate test", "convergence.py",
         "Family centroids in standardized composition space; exact test over 210 four-family sets",
         "Does the same luciferin shape composition?"],
        ["E13 Surface vs core", "pockets.py",
         "AlphaFold PDBs; C-alpha neighbours within 10 A; pLDDT 70 or more; median split per protein",
         "Where in the 3D structure does any difference sit?"],
    ], [2.6, 2.2, 7.2, 5])

    s += [P("2.1 Three design principles to state out loud", "h2"),
          *bullets([
              "<b>Matched controls.</b> Each luciferase is compared with its own non-luminous relatives, "
              "cancelling family-level traits.",
              "<b>The family is the unit of evidence.</b> Proteins in one family share an ancestor and are "
              "not independent. Counting ten firefly sequences as ten data points would be "
              "<i>pseudo-replication</i>. So sign tests count families, and permutations shuffle labels "
              "only inside families.",
              "<b>Every claim has a chance baseline:</b> shuffle z-scores, BLAST E-values, permutation nulls.",
          ])]

    s += [P("2.2 The novelty experiments in detail", "h2"),
          P("<b>Pre-registration (E11).</b> In the first five families with controls, each luciferase was "
            "less hydrophobic (lower GRAVY) and more aromatic than its controls. We found that pattern "
            "after looking at the data, so testing it on the same data would be circular. We wrote the "
            "prediction and the pass/fail rule into <i>PLAN.md</i> and committed it to git (commit "
            "<i>d2978e2</i>) <b>before</b> downloading two new independent families, photoproteins and "
            "the Oplophorus shrimp. The git timestamp is the proof."),
          P("<b>Within-family permutation test, step by step.</b> (1) Standardize the feature across all "
            "proteins. (2) For each family compute mean luciferase z minus mean control z, and add up "
            "across families: the observed statistic. (3) Shuffle luciferase/control labels <b>only "
            "inside each family</b>, recompute, and repeat 10,000 times (seed 1). (4) p = (shuffles at "
            "least as extreme + 1) / 10,001, so it is never zero and the minimum is about 0.0001. A "
            "family trait such as size moves with the family in every shuffle, so ancestry cannot create "
            "a false signal."),
          P("<b>Supporting checks.</b> Holm correction over the two predicted properties; robustness runs "
            "(firefly and click beetle merged as one ACS origin, photoproteins excluded, leave-one-family-"
            "out, original five only); calibration on 500 random features, of which 4% gave p below 0.05 "
            "(about 5% expected), showing the test is not biased toward false positives."),
          P("<b>Substrate test (E12, exploratory).</b> Four unrelated families all use coelenterazine: "
            "Renilla-type, copepod, photoprotein, Oplophorus. Average each family's standardized "
            "composition into a centroid, take the mean pairwise centroid distance among those four, and "
            "compare with all C(10,4) = 210 possible four-family sets. Exact, with no random sampling."),
          P("<b>Surface vs core (E13, exploratory).</b> For each residue of each AlphaFold model count the "
            "other C-alpha atoms within 10 A. Keep residues with pLDDT 70 or more. Within each protein, "
            "above the median count is 'buried' (core or pocket-lining) and the rest is 'exposed'. "
            "Compare aromatic % and hydropathy between luciferases and controls with the same "
            "permutation test, two-sided because this analysis was not predicted."),
          *say("Our key experiment is a pre-registered test. We noticed a pattern, wrote the prediction "
               "into git, and only then downloaded two new independent families. Our permutation test "
               "shuffles labels only inside each family, so a family's inherited traits cannot fake a "
               "signal, and we calibrated it on random features.")]

    # ------------------------------------------------------------------ 3
    s += [PageBreak(), P("3. Analysis of results", "h1"),
          P("Tell it as three acts: (1) no shared sequence, (2) composition follows ancestry, (3) one "
            "cautious signal tested properly. The verdict per hypothesis is in Table 9.")]
    s += [P("Act 1. H1: no shared sequence (supported)", "h2")]
    s += captioned("Table 5. Pairwise alignment by pair type (3,240 pairs).", [
        ["Pair type", "Pairs", "Median identity", "Median SW z-score"],
        ["Same family", "209", "68%", "130"],
        ["Luminous protein vs its own control", "113", "30%", "15"],
        ["Firefly vs click beetle (shared ACS ancestor)", "32", "49%", "137"],
        ["All other cross-family pairs", "1,650", "20%", "0.0 (chance)"],
    ], [8, 2.2, 3.2, 3.6])
    s += [*bullets([
        "<b>Reading.</b> Same-family pairs are clearly homologous. Luciferases stay related to their own "
        "controls because both descend from one enzyme. Unrelated luciferases look exactly like "
        "shuffled sequences. The 20% identity is what random proteins give once gaps are allowed, which "
        "is why we use the z-score.",
        "<b>Weak hits.</b> 45 of 1,650 unrelated pairs reached z above 3 (maximum 6.7). Across 1,650 "
        "tests with only 20 shuffles, some are expected by chance, and BLAST supported none of them.",
        "<b>BLAST.</b> 684 significant hits (E below 10<super>-3</super>). The only cross-family hits "
        "link fireflies and click beetles, with E so small it prints as 0.",
        "<b>Dot plots.</b> Same family: continuous diagonal, 479 dots. Luciferase vs control: broken "
        "diagonal, 334 dots. Firefly vs bacterial LuxA: scattered noise, 6 dots.",
        "<b>DP check.</b> The hand-written table scores -8, equal to Biopython.",
        "<b>Motifs.</b> 4 PROSITE patterns hit: AMP-binding (firefly, click beetle and their controls, so "
        "it marks the ACS family, not light), bacterial luciferase (all LuxA, no SsuD control), EF-hand "
        "(photoproteins and their controls), FABP (only the FABP controls; Oplophorus is too divergent). "
        "None crosses independent families.",
        "<b>Peptides.</b> 1,976 tryptic peptides, only 2 shared across families, both firefly and click "
        "beetle. Each independent family has its own mass fingerprint.",
        "<b>Trees.</b> They reproduce known biology (firefly subfamilies, Vibrio vs Photobacterium LuxA, "
        "the Armillaria Luz cluster). The brittle-star luciferase groups with its own non-luminous "
        "dehalogenase DafA, not with Renilla: an independent reproduction of Lau et al. 2025 (the same "
        "enzyme family turned into a luciferase twice, which is parallel evolution).",
        "<b>Conclusion.</b> Six independent methods agree. The one exception, firefly and click beetle, "
        "is shared ancestry, not convergence.",
    ])]

    s += [P("Act 2. Properties follow ancestry", "h2"),
          *bullets([
              "<b>Clustering.</b> Ward clustering on 23 composition features recovers the 10 families: "
              "adjusted Rand index <b>0.82</b> (1 is perfect, 0 is chance). Most errors are fireflies and "
              "click beetles mixing, as expected for relatives. PCA: PC1 explains 25% and PC2 19% of variance.",
              "<b>Kruskal-Wallis</b> across the 10 families: p from 1.8 x 10<super>-8</super> (GRAVY) to "
              "3.3 x 10<super>-7</super> (pI). Every property differs strongly by family.",
              "<b>Meaning.</b> Globally a protein's chemistry is set by its family, not by whether it makes "
              "light. That supports H0 and is why matched controls are needed to look for anything subtler.",
          ])]

    s += [P("Act 3. H2 and the novelty phase", "h2"),
          P("<b>Step 1, the hint.</b> In the 5 original families with controls, GRAVY was lower in 5 of 5 and "
            "aromaticity higher in 5 of 5, but found after looking at the data."),
          P("<b>Step 2, the pre-registered replication failed.</b> Each new family contradicted one of the "
            "two predictions.")]
    s += captioned("Table 6. Pre-registered replication on the two new families (luciferase minus control).", [
        ["New family", "GRAVY (predicted lower)", "Aromaticity (predicted higher)"],
        ["Photoprotein", "-0.32 (as predicted)", "-0.007 (opposite)"],
        ["Oplophorus shrimp", "+0.76 (opposite)", "+0.032 (as predicted)"],
    ], [5, 6, 6])
    s += [Spacer(1, 4), P("<b>Step 3, main test across all 7 families with controls.</b>")]
    s += captioned("Table 7. Family-stratified tests (10,000 permutations, one-sided).", [
        ["Analysis", "Property", "Families in direction", "Sign test p", "Permutation p (Holm)"],
        ["All 7 families", "GRAVY lower", "6/7", "0.0625", "0.55 (0.55)"],
        ["All 7 families", "<b>Aromaticity higher</b>", "<b>6/7</b>", "0.0625", "<b>0.010 (0.021)</b>"],
        ["Beetles merged as one origin", "Aromaticity", "5/6", "0.11", "0.014 (0.028)"],
        ["Photoproteins excluded", "Aromaticity", "6/6", "0.016", "0.009 (0.019)"],
        ["Leave-one-family-out (7 runs)", "Aromaticity", "5/6 or 6/6", "-", "0.0003 to 0.072"],
        ["Original 5 families (the hint)", "GRAVY / aromaticity", "5/5 and 5/5", "0.031", "0.0001 / 0.0003"],
    ], [4.8, 3.4, 3, 2.3, 3.5])
    s += [*bullets([
        "<b>GRAVY is not supported.</b> Six families point the predicted way, but the Oplophorus "
        "luciferase is 3.7 SD <i>more</i> hydrophobic than its controls, which outweighs the others "
        "(p = 0.55).",
        "<b>Aromaticity is supported with caveats.</b> It stays significant after Holm correction and "
        "survives merging the beetles and removing photoproteins. It weakens to p = 0.072 when "
        "bacterial LuxA is left out, and only one of the two new families (Oplophorus) agreed.",
        "<b>Not predicted (two-sided):</b> cysteine % shifts (p = 0.013); pI shows nothing (p = 0.45).",
        "<b>Calibration:</b> 4% of 500 random features gave p below 0.05, so the test is trustworthy.",
    ]),
          P("<b>Step 4, substrate (E12, exploratory).</b> The four coelenterazine families have mean "
            "centroid distance 8.2, against a null median of 6.3. Exact p = 0.995 over 210 sets. They are "
            "if anything <i>more</i> different. Sharing a luciferin does not make unrelated proteins "
            "compositionally similar."),
          P("<b>Step 5, surface vs core (E13, exploratory, 76 AlphaFold models).</b>")]
    s += captioned("Table 8. Luminous-minus-control differences by burial (two-sided permutation).", [
        ["Measure", "Exposed residues", "Buried residues"],
        ["Aromatic %", "higher in 6/7 families, p = 0.0001 (photoprotein +4.4, Oplophorus +6.4 points)",
         "no pattern, p = 0.70 (photoprotein -5.1)"],
        ["Hydropathy", "p = 0.45", "p = 0.98"],
    ], [3.2, 8.4, 5.4])
    s += [P("The photoproteins, which failed the whole-protein aromaticity prediction, do carry more "
            "aromatic residues on their surface and lose them in the core; the two effects cancel in the "
            "whole-protein number. Caveats: 'exposed' includes the lining of open binding clefts, so the "
            "proxy cannot separate pockets from general surface, and E13 was designed after E11."),
          P("<b>AlphaFold confidence (E10).</b> 76 of 81 proteins have models (the 5 NCBI-only sequences do "
            "not). Median pLDDT for luminous proteins is about 90 to 97 for most families, 86 for "
            "dinoflagellate, 85 for Oplophorus, 73 for ostracod and 56 for copepod (small, secreted, "
            "disulfide-rich, few relatives). This is why E13 keeps only residues with pLDDT 70 or more.")]

    s += [P("Do the results answer the research questions?", "h2")]
    s += captioned("Table 9. Verdict per question.", [
        ["Question", "Verdict", "Evidence"],
        ["RQ1 / H1: shared sequence?", "<b>Supported: none shared</b>",
         "z about 0 for 1,650 unrelated pairs; BLAST, motifs and peptides all silent across independent families"],
        ["RQ2: ancestry or function?", "<b>Ancestry</b>", "ARI 0.82; Kruskal-Wallis p below 10<super>-6</super>"],
        ["RQ3 / H2: consistent shift?", "<b>Mixed</b>",
         "GRAVY rejected by the pre-registered test (p = 0.55); aromaticity supported (p = 0.010, Holm 0.021)"],
        ["RQ4: same luciferin, same composition?", "<b>No</b>", "Exact p = 0.995"],
        ["RQ5: core or surface?", "<b>Surface</b> (exploratory)", "Exposed p = 0.0001; buried p = 0.70"],
    ], [5, 4, 8])
    s += [*say("Independently evolved luminous proteins converged in function, not in sequence. Their "
               "composition is set mainly by ancestry. The one cautious exception is a modest, "
               "family-controlled enrichment of aromatic residues, mostly on the surface. It is an "
               "association, not a cause."),
          P("<b>Contribution beyond the literature.</b> The literature mostly studies one family at a "
            "time or compares families qualitatively; residue-level convergence has been described "
            "within beetles (He 2024; Zhang 2020). In a search on 2026-11-24 we did <b>not find</b> a "
            "quantitative cross-family test against each family's own non-luminous relatives, or a "
            "substrate-convergence test. We say 'did not find', never 'first'. Our contributions: a curated "
            "multi-origin dataset with matched controls; a calibrated family-stratified permutation "
            "framework; a pre-registered replication honestly reported as partly failed; a substrate "
            "test; a structural localisation; and independent reproduction of two published findings "
            "(brittle star vs Renilla; firefly vs click beetle)."),
          P("<b>Limitations to state before being asked.</b> Only 7 families have controls; Oplophorus has "
            "one luminous sequence and distant controls; photoproteins are not classic luciferases; "
            "signal peptides were kept; the burial measure is a proxy; E12 and E13 are exploratory; this "
            "is a course project, not peer-reviewed research. <b>Future work:</b> confirm the surface "
            "result on more families (ctenophore photoproteins, Odontosyllis, tunicate luciferase), use "
            "real pocket detection, analyse mature proteins, compare structures directly.")]

    # ------------------------------------------------------------------ 4
    s += [PageBreak(), P("4. Visualizations and delivery", "h1"),
          P("Recommended order: show each figure together with its result, never all figures first. The "
            "talk has four movements and each ends with a sentence that opens the next. Figure numbers "
            "below are this guide's own; the full report numbers them differently."),
          P("<b>Suggested flow and transitions</b>", "h3")]
    s += captioned("Table 10. Talk flow.", [
        ["Order", "Show", "Time", "Transition sentence into the next part"],
        ["1", "Pipeline diagram (report Figure 1) and Table 3 (dataset)", "3 min",
         "Now that we know what data we have, how do we ask whether these proteins are alike?"],
        ["2", "Figures A, B, C (similarity, heatmap, dot plots), then D (trees)", "3 min",
         "Sequence says no. But proteins can still share chemistry, so we looked at composition."],
        ["3", "Figures E, F (PCA, boxplots)", "2 min",
         "Chemistry follows ancestry, so we need each luciferase's own relatives to see anything subtler."],
        ["4", "Figures G, H (control differences, pre-registered replication)", "3 min",
         "We predicted a pattern and it half-failed. What survived, and where does it sit?"],
        ["5", "Figures I, J (surface vs core, substrate)", "2 min",
         "Putting it all together, here is what we can and cannot claim."],
        ["6", "Verdict Table 9, limitations, future work", "2 min", "Thank you; questions."],
    ], [1.3, 6, 1.6, 8.1])
    s += [Spacer(1, 6)]

    figs = [
        ("A", "similarity_by_category.png", 12,
         "Figure A. Identity (left) and Smith-Waterman z-score (right) by pair type; dashed line z = 3.",
         "This is the single figure that answers H1. Point to the cross-family box: about 20% identity "
         "looks like some similarity, but z is about 0, which is what shuffled sequences give. Only "
         "firefly vs click beetle stays high, because of shared ancestry.",
         "The 20 percent is chance. The z-score shows these alignments are no better than shuffled protein."),
        ("B", "identity_heatmap.png", 12,
         "Figure B. All-vs-all global identity for 81 proteins, ordered by family (white lines).",
         "Bright blocks along the diagonal are families; everything off the diagonal is dark except one "
         "warm patch (firefly by click beetle). Use it as the one-picture summary of H1.",
         "Similarity stays inside families. The only bridge is the two beetle families."),
        ("C", "dotplots.png", 16,
         "Figure C. Dot plots: two fireflies, firefly vs a non-luminous ACS relative, firefly vs LuxA.",
         "A continuous diagonal means similarity along the whole protein (479 dots); a broken diagonal "
         "means related but diverged (334 dots); scatter means nothing (6 dots). The middle panel's "
         "control is AbLL, a non-luminous relative from the same enzyme family.",
         "A diagonal is homology, a broken diagonal is distant kin, scatter is nothing."),
        ("D", "trees.png", 16,
         "Figure D. Within-family neighbour-joining trees, rooted on a control where one exists.",
         "Show these to prove the data behave sensibly, then point to the Renilla-type tree: the brittle "
         "star groups with its own dehalogenase DafA, reproducing Lau et al. 2025.",
         "The same enzyme family was recruited into a luciferase twice: parallel evolution."),
        ("E", "pca_features.png", 12,
         "Figure E. PCA of 23 composition features for the 62 luciferases, coloured by family.",
         "Points of one colour cluster together. The title gives ARI = 0.82. This is the figure for "
         "'composition follows ancestry'.",
         "Chemistry is a fingerprint of ancestry, not of light production."),
        ("F", "feature_boxplots.png", 16,
         "Figure F. Properties by family (boxes) with non-luminous controls (red crosses).",
         "The boxes differ strongly between families, so a global comparison is meaningless. Within a "
         "family the red cross sits close to the box but shifted: that small shift is what H2 tests.",
         "The big differences are between families, so we compare each luciferase only with its own relatives."),
        ("G", "control_differences.png", 14,
         "Figure G. Luciferase minus control median per family (red lower, blue higher).",
         "Look for colour consistency: aromaticity is higher in 6 of 7 families; GRAVY is lower in 6 of "
         "7 with one big exception.",
         "A consistent direction across independent families is the signature we were looking for."),
        ("H", "h2_replication.png", 16,
         "Figure H. Difference in SD units. Blue: original 5 families. Orange: the 2 pre-registered new families.",
         "The key figure of the novelty phase. GRAVY: all bars negative except one large orange bar, "
         "Oplophorus at +3.7 SD. Aromaticity: all positive except one small orange bar, photoproteins "
         "at -0.36 SD. So GRAVY collapses and aromaticity survives.",
         "Each new family broke one prediction. One exception is huge, the other is small, and that is the whole story."),
        ("I", "aromatic_burial.png", 16,
         "Figure I. Where the luciferase-minus-control difference sits: buried (dark) vs exposed (light).",
         "Light aromatic bars are positive in 6 of 7 families; dark bars scatter around zero. The "
         "photoprotein shows +4.4 exposed and -5.1 buried, explaining its failure at whole-protein level.",
         "The aromatic excess is on the surface, not in the core."),
        ("J", "substrate_distance.png", 10,
         "Figure J. Distances between family centroids; coelenterazine families starred and boxed in red.",
         "If the substrate shaped composition, the red box would be pale. It is not: mean distance 8.2 vs "
         "a null median of 6.3, exact p = 0.995.",
         "Sharing a luciferin does not make unrelated proteins alike."),
        ("K", "alphafold_plddt.png", 14,
         "Figure K. AlphaFold mean pLDDT per protein, by family and role.",
         "Backup figure. Use it if asked why only some residues were used or why copepod models are "
         "unreliable (median 56).",
         "High confidence for most families, low for copepods, which is why we filter at pLDDT 70."),
    ]
    for code, file, width, cap, how, line in figs:
        s += [KeepTogether([P(f"<b>Figure {code}</b>: how to read it", "h3"), figure(FIG / file, width, cap),
                            P(f"<b>Interpretation.</b> {how}"), P(f"<b>One-line takeaway:</b> <i>{line}</i>")]),
              Spacer(1, 6)]

    s += [P("Tables and other outputs to have ready", "h2"),
          *bullets([
              "<b>Dataset table</b> (Table 3 here, Table 1 in the report): show during part 1.",
              "<b>Alignment table</b> (Table 5): the numbers behind Figure A.",
              "<b>PROSITE, GO and tryptic tables</b> (report Tables 3 to 5): show only if asked; headline "
              "numbers are 4 patterns, none crossing families, and 2 of 1,976 peptides shared.",
              "<b>Pre-registered replication and family-stratified tests</b> (Tables 6 and 7): the "
              "centrepiece; keep on screen while discussing Figure H.",
              "<b>results/dp_example.txt</b>: the hand-made DP table. Show it if asked about dynamic "
              "programming. Alignment: <i>HEAGAWGHEE / --P-AWHEAE</i>, score -8.",
              "<b>results/example_alignments.txt, blast_summary.csv, trees/*.nwk</b>: backup material.",
              "<b>notebooks/01_analysis.ipynb</b> and <b>docs/FINAL_REPORT.pdf</b>: proof of reproducibility.",
          ]),
          P("<b>Delivery tips.</b> Open with the puzzle, not the method. Say the failed replication "
            "yourself and with confidence: it is the strongest evidence of rigour. Always say 'association', "
            "never 'cause'. If you do not know, say what the code does and what you would test next. "
            "Divide the talk by act (sequence, chemistry, novelty) if presenting in a team.")]

    # ------------------------------------------------------------------ 5
    s += [PageBreak(), P("5. Q&amp;A preparation", "h1"),
          P("Answers are based on the actual implementation. Group them by topic when thinking, and "
            "answer in this order: direct answer, reason, caveat.")]

    s += [P("5.1 Problem, dataset and preprocessing", "h2"),
          *qa([
              ("Isn't H1 obvious? What is new?",
               "Biologists expect it. Our contribution there is to quantify it with null models on one "
               "curated dataset (shuffle z-scores, BLAST E-values, peptide overlap). The new science is H2 "
               "and the novelty phase."),
              ("What is the difference between convergent and parallel evolution in your data?",
               "Convergent: unrelated ancestors reach the same function (firefly vs bacteria). Parallel: the "
               "same ancestral family is recruited twice (Renilla and the brittle star, both from "
               "haloalkane dehalogenases). We see both."),
              ("Why only 81 proteins?",
               "Quality over quantity: only proteins with functional evidence. Also, the statistical unit "
               "is the family, not the protein, so more firefly sequences would not add independent evidence."),
              ("Why do copepod, dinoflagellate and ostracod have no controls?",
               "They have no well-defined non-luminous relatives in reviewed databases. They are used for "
               "H1, the clustering and the substrate test, but not for H2."),
              ("Why include photoproteins if they are not luciferases?",
               "They are an independent luminous system that uses coelenterazine. Because they are "
               "Ca<super>2+</super>-triggered rather than turnover enzymes, every result is also reported "
               "without them; aromaticity is still significant (p = 0.009)."),
              ("How did you choose the controls?",
               "For the original families, close non-luminous relatives from the same protein family. For "
               "the two new families, by a fixed rule written before the download (reviewed, same "
               "superfamily, one per phylum or order), without looking at their properties."),
              ("Why remove sequences 97% identical or more?",
               "Near-duplicates would inflate within-family counts and bias the statistics toward the "
               "best-sampled species."),
              ("What are the data-quality weaknesses?",
               "Signal peptides are kept; Oplophorus has one luminous sequence and distant controls; "
               "three mature-chain controls lack the initiator Met and are flagged. Records are verified "
               "against live UniProt."),
          ])]

    s += [P("5.2 Methodology and algorithms", "h2"),
          *qa([
              ("Why BLOSUM62 and these gap penalties?",
               "BLOSUM62 is the standard matrix for moderately diverged proteins and BLAST's default. Open "
               "-10 and extend -0.5 are standard affine penalties. Our cross-family pairs are so distant "
               "that the matrix choice will not create a similarity that is not there."),
              ("Explain Needleman-Wunsch vs Smith-Waterman.",
               "Both are dynamic programming over a score table. Needleman-Wunsch is global: the best "
               "alignment of the whole sequences. Smith-Waterman is local: the best-scoring segment pair, "
               "scores floored at zero. We use global identity for overall relatedness and local score "
               "for the z-score test."),
              ("How does the shuffle z-score work, and why only 20 shuffles?",
               "Shuffle sequence B (same composition, no order), re-align, repeat; z = (real score - mean "
               "shuffled) / SD. Twenty is a compute trade-off over 3,240 pairs; it separates z about 0 "
               "from z about 130 easily. Borderline values of 3 to 7 are noisy, which is why BLAST is the "
               "confirmation."),
              ("Why is cross-family identity about 20% rather than 0%?",
               "With gaps allowed, any two proteins reach about 15 to 25% identity by chance. That is the "
               "reason identity alone is not trusted."),
              ("Why not one multiple sequence alignment or tree for all luciferases?",
               "They are unrelated, so an alignment would align noise and a tree would be an artefact. "
               "Trees are within families only."),
              ("Why Poisson-corrected distance for trees?",
               "Raw p-distance underestimates divergence because of multiple substitutions at one site; "
               "d = -ln(1 - p) corrects for it."),
              ("Did you use HMMs?",
               "Only indirectly: Pfam and InterPro profile-HMM domains were used during curation and to "
               "choose controls. We did not train an HMM because unrelated luciferases cannot be aligned "
               "into one profile."),
              ("How does a PROSITE pattern become a search?",
               "Each pattern (for example the AMP-binding signature) is converted to a regular expression "
               "and every protein is scanned with it: multiple-pattern matching."),
              ("What does the trypsin digest add?",
               "It is a mass-spectrometry view: cut after K or R unless followed by P, keep 6 to 30 "
               "residues, compute monoisotopic mass. Shared sequence would produce shared peptides; only "
               "2 of 1,976 are shared."),
              ("Why composition features and not length or weight?",
               "Length and weight mostly reflect domain architecture (dinoflagellate luciferase has three "
               "domains and is about 1,240 residues), not chemistry."),
          ])]

    s += [P("5.3 Statistics and the novelty tests", "h2"),
          *qa([
              ("What is pre-registration and how do you prove it?",
               "Fixing the hypothesis and analysis before seeing the new data. The prediction and pass/fail "
               "rule are in git commit d2978e2, dated before the new families were downloaded."),
              ("Why a within-family permutation test?",
               "It shuffles luciferase/control labels only inside each family, so family traits cannot "
               "create a signal; it uses every protein and the size of each difference, and makes no "
               "distributional assumption."),
              ("Sign test gives 0.0625 but permutation gives 0.010. Which do you trust?",
               "Both point the same way. The sign test counts only direction over 7 families, so 6 of 7 "
               "can never go below 0.0625. The permutation test also uses effect sizes and all proteins. "
               "It was fixed in advance and is calibrated, so it is primary."),
              ("Why does stats.csv show sign-test p = 0.125 but convergence_tests.csv 0.0625?",
               "analysis.py uses a two-sided test (no direction assumed); convergence.py is one-sided "
               "because the direction was pre-registered."),
              ("Why is the one-sided test legitimate?",
               "Only because the direction was fixed in advance. The burial and the two unpredicted "
               "properties (pI, cysteine) are two-sided."),
              ("GRAVY was 6 of 7 too. Why is it not significant?",
               "The statistic sums standardized differences. Oplophorus is 3.7 SD the wrong way and "
               "outweighs six small effects. Counting directions alone would hide this."),
              ("Why Holm, and over what?",
               "Holm controls the family-wise error rate and is uniformly more powerful than Bonferroni. "
               "It is applied over the two predicted properties (GRAVY and aromaticity)."),
              ("How do you know the test is not producing false positives?",
               "We ran it on 500 random features: 4% gave p below 0.05, matching the 5% expected."),
              ("Could aromaticity be driven by one family?",
               "Leave-one-out p ranges from 0.0003 to 0.072. Removing bacterial LuxA weakens it most, which "
               "we report; hence 'modest association'."),
              ("Why is p = 0.0001 the smallest possible?",
               "With 10,000 permutations and the +1 correction, the minimum is 1/10,001. No shuffle beat "
               "the observed value."),
              ("Why seed 1?", "Reproducibility: anyone re-running gets identical p-values."),
              ("Are the substrate and burial analyses data-dredging?",
               "They are labelled exploratory, designed after E11, and the burial test is two-sided. They "
               "need independent confirmation, and we say so."),
              ("Why 10 A and a median split for burial?",
               "A standard simple C-alpha contact-count proxy; the median split makes 'buried' relative "
               "within each protein so size does not matter. Real pocket detection (fpocket) is future work."),
              ("Why only residues with pLDDT 70 or more?",
               "Low-confidence regions have unreliable coordinates, so burial there would be noise."),
          ])]

    s += [P("5.4 Results, limitations and contribution", "h2"),
          *qa([
              ("Did the project succeed if the replication failed?",
               "Yes. A pre-registered test did its job: it rejected an apparent pattern (lower GRAVY) "
               "that would otherwise have been reported as a finding, and it left a narrower one "
               "(aromaticity) that survived."),
              ("Why would aromatic residues be on the surface?",
               "We claim no mechanism. Tyr and Trp are common at protein-ligand and protein-protein "
               "interfaces, and 'exposed' in our proxy includes the lining of open clefts. Testing it "
               "needs real pocket detection and experiments."),
              ("Does aromaticity cause light production?",
               "No. It is an association. A modest shift, controlled for family, is all we show."),
              ("Why do firefly and click beetle share sequence if they evolved independently?",
               "Both recruited luciferase independently from the same ACS enzyme family, so they share "
               "ancestry (49% identity), not convergence. We merge them in a robustness check."),
              ("What did you reproduce from the literature?",
               "Two findings with simple methods: brittle star vs Renilla (the brittle star groups with "
               "its own dehalogenase) and firefly vs click beetle (same superfamily, separate luminous origins)."),
              ("What is the novelty compared with the literature?",
               "In a limited search we did not find a quantitative cross-family test against each "
               "family's own non-luminous relatives, nor a substrate-convergence test. Prior convergence "
               "work is residue-level and within beetles. We say 'did not find', not 'first'."),
              ("What are your biggest limitations?",
               "Only 7 families with controls; Oplophorus has one luminous sequence; photoproteins are not "
               "classic luciferases; signal peptides kept; burial is a proxy; two analyses are exploratory."),
              ("What would you do with more time?",
               "Confirm the surface result on more families (ctenophore photoproteins, Odontosyllis, "
               "tunicate luciferase), use real pocket detection on the luciferin site, and analyse mature "
               "proteins."),
              ("How would someone reproduce your work?",
               "Run the modules in the order in CLAUDE.md, or execute notebooks/01_analysis.ipynb; every "
               "protein is defined in seeds.csv and every random step uses a fixed seed."),
              ("What would falsify your aromaticity claim?",
               "A larger set of independent families with controls where the direction is mixed, or where "
               "removing one family removes the effect. Our own leave-one-out shows it is sensitive to "
               "bacterial LuxA."),
          ])]

    s += [P("Quick-reference numbers", "h2")]
    s += captioned("Table 11. Numbers to memorise.", [
        ["Item", "Value"],
        ["Proteins", "81 = 62 luminous + 19 controls; 10 families, 11 origins; 7 families with controls"],
        ["Pairs aligned", "3,240; 1,650 unrelated: 20% identity, z = 0"],
        ["Same family", "68% identity, z = 130"],
        ["BLAST / motifs / peptides", "684 hits (cross-family only beetles); 4 patterns, none cross; 1,976 peptides, 2 shared"],
        ["Clustering", "ARI 0.82; PC1 25%, PC2 19%"],
        ["AlphaFold", "76 of 81 models; copepod median pLDDT 56"],
        ["Pre-registration", "Commit d2978e2"],
        ["Aromaticity (7 families)", "6/7; permutation p 0.010; Holm 0.021"],
        ["GRAVY (7 families)", "6/7; p 0.55 (Oplophorus +3.7 SD)"],
        ["Calibration", "4% false positives at the 5% level"],
        ["Substrate test", "mean distance 8.2 vs null median 6.3; p 0.995 (210 sets)"],
        ["Surface vs core", "exposed p 0.0001; buried p 0.70"],
    ], [5, 12])
    return s


def run() -> None:
    doc = SimpleDocTemplate(str(OUT), pagesize=A4, leftMargin=2 * cm, rightMargin=2 * cm,
                            topMargin=2 * cm, bottomMargin=2 * cm,
                            title="Presentation preparation guide", author="Luciferase project")
    doc.build(build(), onFirstPage=footer, onLaterPages=footer)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    run()
