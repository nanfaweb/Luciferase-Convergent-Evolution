# Presentation walkthrough: Convergent Evolution of Luciferases

A speaking guide for the technical presentation. Every number here comes from
the files in `results/` and matches `docs/FINAL_REPORT.pdf`. Figure and table
numbers refer to the PDF.

**How to use this guide.** Each section has three parts:
- **Key points:** what must be said.
- **Script:** sentences you can say more or less as written.
- **Likely questions:** what the professor may ask, with a short answer.

The script is written to be spoken, so it is simpler than the report.

**Suggested timing for a 15–20 minute talk.**

| Section | Time |
|---|---|
| 1. Introduction | 2 min |
| 2. Dataset | 2 min |
| 3. Methodology | 3 min |
| 4. Experiments | 2 min (keep this short and refer to it while showing results) |
| 5 + 6. Outputs and results | 7–8 min (this is the core) |
| 7. Conclusion | 2 min |

Sections 5 and 6 are written separately below, as you asked. In the talk,
present each figure together with its result. Do not show all the figures
first and all the results afterwards.

---

## 1. Introduction & Research Problem

### Key points
- **The phenomenon.** Bioluminescence, light made by living organisms, evolved
  independently many times.
- **The chemistry.** Each time, an enzyme called a **luciferase** oxidises a
  small molecule called a **luciferin**, and the energy is released as light.
- **The puzzle.** Different lineages built luciferases from completely
  unrelated protein families:
  - beetles from acyl-CoA synthetases (ACS);
  - the sea pansy *Renilla* from haloalkane dehalogenases (HLD);
  - bacteria from flavin monooxygenases;
  - jellyfish from calcium-binding EF-hand proteins;
  - a deep-sea shrimp from a lipocalin-like protein.
- **This is convergent evolution.** These proteins perform the same function
  but have different ancestors.
- **The question.** Did these proteins also converge at the **molecular** level?
  Do they share any sequence or any physicochemical property?
- **Why the protein level and not DNA.** Unrelated genes share nothing at the
  DNA level, and function lives in the protein.
- **Hypotheses.**
  - **H1:** luminous proteins from independent origins share no detectable
    sequence, motifs or peptides.
  - **H2:** if light production imposes common constraints, each luminous
    protein should differ from its own non-luminous relatives **in the same
    direction** in every family.
  - **H0 for H2:** properties are set by ancestry, and the differences point
    in random directions.
- **Significance.** Convergent evolution is a central question in
  evolutionary biology. If a shared molecular signature exists, it could
  help:
  - recognise unknown luciferases;
  - engineer brighter enzymes.

  If none exists, that is also informative: nature found many unrelated
  chemical solutions to the same problem.
- **Objectives.**
  1. Build one curated, reproducible dataset covering many independent
     origins.
  2. Test H1 with several independent sequence methods.
  3. Test H2 against matched non-luminous controls, using statistics that
     treat the **family** as the unit.
  4. Go beyond the literature with a pre-registered test, a substrate test and
     a structural test.

### Script
> "Bioluminescence, living things making light, has evolved independently
> dozens of times: in fireflies, bacteria, jellyfish, fungi, deep-sea shrimp
> and many more. Each time, evolution needed an enzyme to oxidise a luciferin
> molecule and release light. Interestingly, each lineage took a different,
> unrelated protein and turned it into a luciferase. Fireflies used an enzyme
> that normally activates fatty acids. *Renilla* used a dehalogenase.
> Bacteria used a flavin monooxygenase.
>
> So these proteins converged in function. Our question is whether they also
> converged at the molecular level. Do they share any sequence, or at least
> any physicochemical property, despite having different ancestors?
>
> We tested two hypotheses. H1 says there is no shared sequence. H2 says that
> if making light imposes common requirements, each luciferase should differ
> from its own non-luminous relatives in the same direction across families.
> The null for H2 is that properties are simply inherited from ancestry.
>
> We work at the protein level because unrelated genes share nothing at the
> DNA level, and because function lives in the protein."

### Likely questions
- **"Isn't H1 obvious?"**
  - Biologists expect it, yes.
  - Our contribution there is to **quantify** it with null models on one
    dataset: shuffle z-scores, BLAST E-values and peptide overlap.
  - The new science is in H2 and the novelty phase.
- **"What is the difference between convergent and parallel evolution?"**
  - Convergent: unrelated ancestors reach the same function (for example,
    firefly vs bacteria).
  - Parallel: the same ancestral family is recruited twice independently
    (*Renilla* and the brittle star, both from HLDs).
  - We see both.

---

## 2. Dataset

### Key points
- **Sources.** UniProt (the main source) and NCBI Protein (5 sequences that
  are not in UniProt).
- **Size.** **81 proteins**:
  - **62 luminous proteins** from **10 families**, representing **11
    independent origins**. The *Renilla*-type family holds two origins:
    *Renilla* and a brittle star.
  - **19 non-luminous controls**.
- **Structure.**
  - `data/seeds.csv` is the **single source of truth**. It has one row per
    protein: accession, source, family, role (luciferase or control), label,
    organism, flags, and a written **reason** for including the protein.
  - `src/download.py` fetches the sequences into `data/curated/`, and
    `src/verify_data.py --live` re-checks them against live UniProt.

**Families (PDF Table 1)**

| Family | Luminous | Controls | Ancestral family |
|---|---|---|---|
| Firefly | 8 | 2 (*Drosophila* CG6178, *Tenebrio* luciferase-like) | ACS |
| Click beetle | 4 | 1 (non-luminous click beetle AbLL) | ACS, independent of fireflies |
| *Renilla*-type | 3 (2 *Renilla*, 1 brittle star) | 3 dehalogenases (LinB, DhaA, DafA) | HLD, recruited twice |
| Bacterial LuxA | 10 | 3 SsuD | Luciferase-like monooxygenase |
| Fungal Luz | 9 | 3 Luz-domain proteins from non-luminous fungi | Luz family |
| Photoprotein (new) | 6 (aequorin ×2, mitrocomin, obelin ×2, clytin) | 4 (3 sarcoplasmic Ca-binding proteins, calmodulin) | EF-hand |
| Oplophorus shrimp (new) | 1 | 3 fatty-acid-binding proteins | Lipocalin/calycin superfamily |
| Copepod | 10 | none | Unique |
| Dinoflagellate | 8 | none | Unique, three domains |
| Ostracod | 3 | none | Cypridinid |

- **Features.** Each protein has its sequence, plus properties computed from
  it:
  - length and molecular weight;
  - isoelectric point (pI);
  - **GRAVY** (average hydrophobicity on the Kyte–Doolittle scale; negative
    means hydrophilic);
  - **aromaticity** (fraction of F, W and Y);
  - the percentage of each of the 20 amino acids.
- **Preprocessing and curation rules.**
  - There must be functional evidence that the protein makes light.
  - The sequence must be complete. A few near-complete clones and 3
    mature-chain controls are kept and flagged with `allow_partial`.
  - Within a family, no two sequences may be ≥ 97% identical. This removes
    near-duplicates that would inflate the statistics.
  - Reviewed (Swiss-Prot) entries are preferred.
  - Every record is versioned and hashed.
- **Why it suits the question.**
  1. It covers many independent origins, which is what a convergence question
     needs.
  2. Seven families have **matched non-luminous relatives**. This is the key
     design feature: comparing a luciferase with its own relative cancels out
     everything it inherited from its family.
  3. It is fully reproducible from one CSV.

### Script
> "Our dataset has 81 proteins from UniProt and NCBI: 62 light-producing
> proteins from 10 families, covering 11 independent origins, plus 19
> non-luminous controls.
>
> The controls are the most important design choice. For seven families we
> included close relatives that do not make light. For example, firefly
> luciferase is compared with a fruit-fly enzyme from the same ACS family,
> and bacterial luciferase with SsuD, a related monooxygenase. This
> separates what a protein inherited from its family from what is associated
> with making light.
>
> Everything is defined in one file, `seeds.csv`, with a written reason for
> every protein. We required functional evidence of light production and
> complete sequences, and we removed near-duplicates above 97% identity so
> that no family is over-counted."

### Likely questions
- **"Why only 81 proteins?"**
  - Quality was more important than quantity: only luciferases with
    functional evidence were included.
  - Also, the statistical unit is the **family**, not the protein. Adding
    more firefly sequences would not add independent evidence.
- **"Why do three families have no controls?"**
  - Copepod, dinoflagellate and ostracod luciferases have no well-defined
    non-luminous relatives in reviewed databases.
  - They are used for H1 and the substrate test, but not for H2.
- **"Photoproteins are not luciferases. Why include them?"**
  - They are an independent luminous system: Ca²⁺-triggered and using
    coelenterazine.
  - Because they are not classic turnover enzymes, every result is also
    reported **without them** (robustness check).
- **"Why keep signal peptides?"** This is a known limitation, listed in
  future work.

---

## 3. Methodology

The framework is shown in PDF Figure 1. Walk through it from left to right.

### Pipeline, step by step

1. **Curation (W3: databases).**
   - `seeds.csv` → download → verify → `data/curated/`.
   - *Why:* a clean, documented dataset is the foundation for everything
     else.
2. **Physicochemical properties (W14: proteomics), `src/features.py`.**
   - Biopython ProtParam computes GRAVY, pI, aromaticity and the
     amino-acid percentages.
   - *Why:* proteins can converge in **composition** even when their sequence
     is completely different.
3. **Pairwise alignment (W6–W8), `src/align.py`.**
   - All 3,240 protein pairs are aligned with Needleman–Wunsch (global) and
     Smith–Waterman (local), using BLOSUM62 with gap open −10 and extend
     −0.5.
   - *How the z-score works:*
     - The second sequence is shuffled 20 times. This keeps its composition
       but destroys its order.
     - Each shuffle is re-aligned.
     - z = (real score − mean shuffled score) / SD.
   - *Why:* identity alone is misleading. Any two random proteins reach about
     20% identity once gaps are allowed. The z-score asks whether the
     alignment beats chance: z ≈ 0 means no better than random, and z > 3
     suggests a real signal.
4. **Dynamic programming by hand (W8).**
   - A hand-written Needleman–Wunsch table for the textbook pair HEAGAWGHEE /
     PAWHEAE.
   - *Why:* to show we understand the algorithm, not just the library call.
5. **Dot plots (W9), `src/dotplot.py`.**
   - A 10-residue window slides along both sequences, and a dot is drawn
     where the BLOSUM62 window score is ≥ 23.
   - *Why:* this is the visual form of similarity. A diagonal line means
     homology.
6. **BLAST (W12), `src/blast.py`.**
   - Local BLAST+ all-vs-all blastp, E < 10⁻³.
   - *Why:* BLAST is the standard, most sensitive practical homology test,
     and it gives statistically calibrated E-values.
7. **Phylogenetic trees (W10), `src/phylo.py`.**
   - Neighbour joining on Poisson-corrected distance, d = −ln(1 − p).
   - Trees are built **within families only**. Each is rooted on the control
     most distant from the luciferases, or at the midpoint when the family
     has no control.
   - *Why within families:* unrelated proteins cannot be aligned
     meaningfully. A tree mixing them would be an artefact.
8. **Motif search (W2, W12), `src/motifs.py`.**
   - Every PROSITE pattern that UniProt lists for any protein in the dataset
     is converted to a regex and scanned against **all** proteins
     (multiple-pattern matching).
   - *Why:* a motif shared across families would be a local sequence
     signature, even if the whole proteins are unrelated.
9. **In-silico trypsin digest (W5, W14), `src/digest.py`.**
   - Cut after K or R unless the next residue is P; keep peptides of 6–30
     amino acids; compute monoisotopic mass.
   - *Why:* a mass-spectrometry view. Shared sequence would mean shared
     peptides.
10. **Clustering and statistics (W11), `src/analysis.py`.**
    - Uses 23 standardized composition features on luciferases.
    - PCA for a picture.
    - Ward clustering compared with the true family labels using the
      **adjusted Rand index** (ARI: 1 = perfect match, 0 = chance).
    - Kruskal–Wallis test across families.
    - Sign test, luciferase vs own control.
11. **AlphaFold (W15: deep learning), `src/structure.py`.**
    - Downloads predicted structures and their confidence (pLDDT) from the
      AlphaFold Database.
12. **Novelty tests, `src/convergence.py` and `src/pockets.py`.**
    - A pre-registered convergence test with a within-family permutation
      test.
    - A substrate-convergence test.
    - A surface-vs-core analysis on AlphaFold models.

    These are explained in Section 4.

### Three design principles to state clearly
1. **Matched controls.** Each luminous protein is compared with its own
   relatives, so family traits cancel out.
2. **The family is the statistical unit.**
   - Proteins in one family are not independent: they share an ancestor.
   - Counting 10 firefly sequences as 10 data points would be
     **pseudo-replication**.
   - So sign tests count families, and permutations shuffle labels only
     within families.
3. **Every similarity claim has a chance baseline:** shuffle z-scores,
   E-values, and permutation nulls.

### Script
> "Our pipeline works at five levels: sequence, homology search, motifs and
> peptides, physicochemical properties, and 3D structure.
>
> For sequence, we aligned all 3,240 pairs of proteins, globally and locally.
> Percent identity alone is misleading, because two random proteins already
> reach about 20% identity. So for every pair we also shuffled one sequence
> 20 times and computed a z-score: how far the real alignment score is above
> what shuffled sequences get. A z near zero means no better than chance.
>
> We confirmed this with BLAST, dot plots, a PROSITE motif scan and an
> in-silico trypsin digest. Each is an independent way to detect shared
> sequence.
>
> For properties, we computed hydrophobicity, aromaticity, charge and amino
> acid composition, then clustered and tested them.
>
> Three principles run through everything. First, each luciferase is
> compared with its own non-luminous relatives. Second, the family, not the
> individual protein, is our unit of evidence, because proteins in one
> family share an ancestor and are not independent. Third, every similarity
> claim is compared against a chance baseline."

### Likely questions
- **"Why BLOSUM62?"**
  - It is the standard matrix for moderately diverged proteins, and BLAST's
    default.
  - Our cross-family pairs are very distant, so the choice of matrix will
    not create a similarity that is not there.
- **"Why only 20 shuffles?"**
  - It is a compute trade-off for 3,240 pairs.
  - It is enough to separate z ≈ 0 from z ≈ 130.
  - Borderline z values (3–7) are noisy, which is why BLAST is used as the
    confirmation.
- **"Why not a multiple sequence alignment or HMM across all luciferases?"**
  - They are unrelated, so an MSA would align noise.
  - HMMs (Pfam/InterPro) were used only for domain annotation during
    curation.
- **"Why Poisson distance?"** It corrects for multiple substitutions at the
  same site, which raw p-distance underestimates.

---

## 4. Experiments & Implementation

**Environment.**
- Python 3.13, Biopython 1.86, pandas, NumPy, SciPy, Matplotlib,
  scikit-learn.
- Local BLAST+ 2.17.0.
- REST APIs for UniProt, NCBI, PROSITE and the AlphaFold DB.
- The whole pipeline re-runs from `notebooks/01_analysis.ipynb` (0 errors).
- **Implementation detail worth mentioning:** BLAST+ cannot handle the space
  in our folder name, so `blast.py` runs it in a temporary system folder.

### Experiment table (PDF section 4.2)

| # | Experiment | Algorithm and configuration |
|---|---|---|
| E1 | Properties | ProtParam: GRAVY (Kyte–Doolittle), pI, aromaticity (F+W+Y), 20 amino-acid % |
| E2 | Pairwise similarity | All 3,240 pairs. NW identity over the shorter sequence. SW score with z vs 20 shuffles. BLOSUM62, gap −10/−0.5 |
| E3 | DP worked example | Hand-coded NW, linear gap −8. Score −8, identical to Biopython |
| E4 | Dot plots | Window 10, threshold 23 (about 2.3 BLOSUM62 points per residue) |
| E5 | BLAST | blastp all-vs-all, E < 10⁻³ |
| E6 | Trees | Poisson distance, neighbour joining, within families, rooted on the most distant control |
| E7 | Motifs | All PROSITE patterns listed for the dataset (4 hit), converted to regexes |
| E8 | Trypsin digest | Regex `(?<=[KR])(?!P)`, 6–30 aa, monoisotopic mass |
| E9 | Clustering and statistics | 23 standardized features. PCA. Ward linkage cut at 10 clusters vs family (ARI). Kruskal–Wallis. Sign test |
| E10 | AlphaFold confidence | Mean pLDDT per model from the AlphaFold DB |
| **E11** | **Pre-registered convergence test** | One-sided sign test. Within-family permutation (10,000, seed 1). Holm correction. Robustness runs. Calibration |
| **E12** | **Substrate convergence** | Family centroids in standardized composition space. Exact test over all 210 sets of 4 families |
| **E13** | **Surface vs core** | AlphaFold PDBs. Cα neighbours within 10 Å. pLDDT ≥ 70. Per-protein median split. Two-sided permutation |

### The novelty experiments in detail (be ready to explain these)

#### E11: Pre-registration
- **The hint.** In the first 5 families with controls, every luciferase was
  **less hydrophobic** (lower GRAVY) and **more aromatic** than its controls.
- **The problem with the hint.** We found that pattern *after* looking at the
  data. Testing it on the same data would be circular.
- **What we did instead.**
  - We wrote the prediction and the pass/fail rule into `PLAN.md` and
    committed it to git (commit `d2978e2`) **before** downloading two new,
    independent families (photoproteins and the Oplophorus shrimp).
  - The new controls were chosen by a fixed rule, without looking at their
    properties: reviewed, same superfamily, one per phylum or order.
  - The git timestamp is the proof.

#### E11: The within-family permutation test, step by step
1. Standardize the feature (z-score) across all proteins.
2. For each family, compute (mean luciferase z − mean control z). Add these
   up across families. This is the observed statistic.
3. Shuffle the luciferase/control labels **only inside each family**, and
   recompute. Repeat 10,000 times (seed 1).
4. The p-value is the fraction of shuffles at least as extreme as the
   observed value, computed as (count + 1)/(10,000 + 1) so that it is never
   0.

**Why shuffle only inside families?**
- A family-level trait (for example, fireflies being large) moves with the
  family in every shuffle, so it cannot create a false signal.
- Only the luciferase-vs-control contrast is tested.

**Why it is stronger than the sign test.**
- It uses every protein and the size of each difference, not just the
  direction.
- With 7 families, even 7/7 in a sign test gives at best p = 0.0078. 6/7
  gives 0.0625.

#### E11: Supporting checks
- **Holm correction** for the 2 predicted properties (multiple testing).
- **Robustness runs:**
  - firefly and click beetle merged into one ACS origin, because they share
    an ancestor;
  - photoproteins excluded;
  - leave-one-family-out (7 runs);
  - the original 5 families alone.
- **Calibration.**
  - We ran the test on 500 **random** features (normal noise).
  - About 5% should give p < 0.05; we got **4%**.
  - This shows the test is not biased toward false positives.

#### E12: Substrate convergence
- **Idea.** Four unrelated families all use the same luciferin,
  **coelenterazine**: *Renilla*-type, copepod, photoprotein and Oplophorus.
  If the substrate shapes the protein, these four should be closer in
  composition than random sets of four families.
- **How.**
  - Average each family's standardized composition (luciferases only) into a
    centroid.
  - Compute the Euclidean distance between family centroids.
  - Take the mean distance among the 4 coelenterazine families.
  - Compare it with **all C(10,4) = 210** possible 4-family sets. This is an
    exact test, with no random sampling.

#### E13: Surface vs core
- **Burial score.** For each residue in each AlphaFold model, count the other
  Cα atoms within 10 Å. Many neighbours means buried.
- **Confidence filter.** Only confident residues are used (pLDDT ≥ 70).
- **Classification.** Within each protein, residues above the median count
  are "buried" (core or pocket-lining); the rest are "exposed".
- **Measures.** Aromatic % and mean hydropathy, compared luminous vs control,
  with the same within-family permutation test (two-sided, because this
  analysis was exploratory).

### Script
> "Our most important experiment is a pre-registered test. In our first five
> families with controls we noticed that every luciferase was less
> hydrophobic and more aromatic than its relatives. But we found that pattern
> by looking at the data, so testing it on the same data would be circular.
>
> So we wrote the prediction down and committed it to git before we
> downloaded two new, independent families: jellyfish photoproteins and the
> deep-sea shrimp *Oplophorus*. The commit timestamp proves the order.
>
> We then used a within-family permutation test. We shuffle the
> luciferase/control labels, but only inside each family, 10,000 times. A
> family's inherited traits move with it in every shuffle, so ancestry cannot
> create a false signal. We corrected for multiple testing with Holm, ran
> robustness checks, and calibrated the test on 500 random features: it gave
> 4% false positives at the 5% level, which is what a correct test should
> give.
>
> Two exploratory analyses followed. First, do families that use the same
> luciferin have similar compositions? Second, using AlphaFold models, is
> any difference located on the surface or in the core of the protein?"

### Likely questions
- **"Why one-sided?"** The direction was predicted in advance. A one-sided
  test is legitimate only because of the pre-registration. The burial tests
  were not predicted, so they are two-sided.
- **"Why Holm and not Bonferroni?"** Holm controls the same family-wise error
  rate but is uniformly more powerful.
- **"Why seed 1?"** Reproducibility: anyone re-running gets identical
  p-values.
- **"Why 10 Å and a median split?"**
  - These are standard, simple choices for a Cα contact-count burial proxy.
  - The median split makes "buried" relative within each protein, so protein
    size does not matter.
  - Real pocket detection (fpocket) is future work.

---

## 5. Generated Outputs & Visualizations

For each figure: what it shows, why we made it, how to read it, and what to
say. PDF figure and table numbers are in brackets. Image files are in
`results/figures/`.

### Fig 1: Analysis framework (diagram in the PDF)
- **What:** the pipeline from databases to statistics.
- **Use it** as your Methodology slide; walk through the levels from left to
  right.

### Fig 2: `similarity_by_category.png` (identity and z-score by pair type)
- **What:** two panels.
  - Global identity per pair type.
  - Smith–Waterman z-score per pair type, with a dashed line at z = 3.
- **Why:** this is the single figure that answers H1.
- **How to read it:**
  - Same-family pairs sit high on both panels.
  - Luciferase-vs-own-control pairs are intermediate.
  - Firefly vs click beetle is high, because of a shared ACS ancestor.
  - All other cross-family pairs sit at about 20% identity and z ≈ 0.
- **Say:** "The 20% looks like some similarity, but the z-score shows it is
  exactly what shuffled sequences give. It is chance."

### Fig 3a: `identity_heatmap.png` (all-vs-all global identity)
- **What:** an 81 × 81 matrix ordered by family, with white lines between
  families.
- **How to read it:**
  - Bright blocks on the diagonal mean high identity within a family.
  - Off-diagonal areas are uniformly dark.
  - The only off-diagonal warm patch is firefly × click beetle.
- **Say:** "The block structure is the whole story: similarity stays inside
  families."

### Fig 3b: `dotplots.png` (three dot plots)
- **What:** three panels.
  - Two firefly luciferases: a continuous diagonal, 479 dots.
  - Firefly luciferase vs AbLL, a non-luminous ACS relative: a broken
    diagonal, 334 dots.
  - Firefly vs bacterial LuxA: scattered noise, 6 dots.
- **Why:** an intuitive visual version of alignment (W9).
- **Say:** "A diagonal means the two sequences match along their length. A
  broken diagonal means related but diverged. Scattered dots mean nothing in
  common."

### Fig 4: `trees.png` (within-family neighbour-joining trees)
- **What:** one small tree per family. Families with controls are rooted on
  their most distant control.
- **Why:** to check that the data and distances behave sensibly, and to test
  a published finding.
- **How to read it:** the trees reproduce known groups: firefly subfamilies,
  *Vibrio* vs *Photobacterium* LuxA, and the *Armillaria* Luz cluster.
- **Key observation:** the brittle-star luciferase groups with the brittle
  star's **own non-luminous dehalogenase (DafA)**, not with *Renilla*
  luciferase. This independently reproduces Lau et al. 2025: the same enzyme
  family was turned into a luciferase twice (parallel evolution).

### Tables 3–5: Motifs, GO, peptides
- **Table 3, PROSITE hits.** Of 4 patterns, none crosses independent
  families:
  - AMP-binding: firefly, click beetle **and their controls**, so it marks
    the ACS family, not light production.
  - Bacterial luciferase signature: all LuxA, no SsuD control.
  - EF-hand: photoproteins and their EF-hand controls.
  - FABP: only the FABP controls. The Oplophorus luciferase is too divergent
    to match.
- **Table 4, GO terms.** Luciferases carry luciferin-monooxygenase terms;
  controls carry the ancestral activities (CoA ligase, dehalogenase,
  alkanesulfonate monooxygenase).
- **Table 5, tryptic peptides.** 1,976 peptides, of which only 2 occur in
  more than one family, and both are firefly/click beetle.
- **Say:** "Every independent family has its own peptide-mass fingerprint. A
  mass spectrometer could tell them apart."

### Table 6 + Fig 5: `pca_features.png` (PCA of composition)
- **What:** 62 luciferases projected onto the first two principal components
  of 23 standardized composition features, coloured by family. PC1 explains
  25% of the variance and PC2 19%.
- **Why:** to see whether proteins group by family or by function.
- **How to read it:**
  - Points of one colour cluster together.
  - The title gives ARI = 0.82: Ward clustering into 10 groups almost
    reproduces the 10 true families.
- **Say:** "Composition is a fingerprint of ancestry, not of light
  production."

### Fig 6: `feature_boxplots.png` (properties by family)
- **What:** boxes for luciferases per family, with red × marks for the
  controls, for four properties: GRAVY, pI, aromaticity and Cys%.
- **How to read it:**
  - The boxes differ a lot between families (Kruskal–Wallis p ≤ 3 × 10⁻⁷).
  - Within a family, the red × sits near the box, slightly shifted.
- **Say:** "This sets up H2: the big differences are between families, so we
  must compare each luciferase with its own controls."

### Table 7 + Fig 7: `control_differences.png` (luciferase − control per family)
- **What:** for each of the 7 families with controls, the median difference
  for each property. Red bars mean lower, blue bars mean higher.
- **Why:** this is the direct look at H2.
- **How to read it:**
  - Look for consistency of colour across families.
  - Aromaticity is higher in 6 of 7 families.
  - GRAVY is lower in 6 of 7, but Oplophorus is a big exception.

### Table 8 + Fig 8: `alphafold_plddt.png` (AlphaFold confidence)
- **What:** mean pLDDT per protein, by family and role.
  - pLDDT is AlphaFold's own 0–100 confidence: above 90 is very high, 70–90
    is confident.
- **Values (median, luminous proteins):**
  - most families about 90–97;
  - Oplophorus 85;
  - dinoflagellate 86;
  - ostracod 73;
  - copepod 56.
- **Coverage:** 76 of 81 proteins have models. The 5 NCBI-only sequences
  have none.
- **Why:** to know which structures are reliable enough for E13.
- **Say:** "Copepod luciferases are small, secreted, disulfide-rich and have
  few relatives, so AlphaFold is unsure about them. That is why E13 uses
  only residues with pLDDT ≥ 70."

### Table 10: Pre-registered replication (new families)
- A small ✔/✘ table. This is the most honest slide in the talk; show it
  proudly.

### Table 11 + Fig 9: `h2_replication.png` (per-family difference in SD units)
- **What:** two bar charts, GRAVY and aromaticity. Each bar is luminous minus
  control in standard-deviation units.
  - Blue: original 5 families (the hint).
  - Orange: the 2 new families (the pre-registered test).
- **How to read it:**
  - **GRAVY:** all bars negative except one huge orange bar, Oplophorus at
    +3.7 SD.
  - **Aromaticity:** all positive except a small negative orange bar,
    photoproteins at −0.36 SD.
- **Say:** "Each new family broke one prediction. GRAVY collapses because of
  one large opposite effect. Aromaticity survives, because the one
  exception is small."

### Fig 10: `substrate_distance.png` (family composition distances)
- **What:** a 10 × 10 heatmap of distances between family centroids. The 4
  coelenterazine families are marked * and boxed in red. Lower values
  (lighter) mean more similar.
- **How to read it:** if substrate mattered, the red box would be light.
  It is not: the mean distance inside the box is 8.2, against a median of
  6.3 for random sets. Exact p = 0.995.

### Table 12 + Fig 11: `aromatic_burial.png` (buried vs exposed)
- **What:** paired bars per family.
  - Dark: buried residues. Light: exposed residues.
  - Left panel: aromatic % difference. Right panel: hydropathy difference.
- **How to read it:**
  - The light (exposed) bars for aromatic % are positive in 6 of 7 families.
  - The dark (buried) bars scatter around zero.
  - The photoprotein shows +4.4 exposed but −5.1 buried. That explains why it
    failed the whole-protein test.

### Other outputs to mention briefly
- `results/example_alignments.txt`: printed alignments, firefly vs firefly
  and firefly vs LuxA.
- `results/dp_example.txt`: the hand-made DP table.
  - Show this if the professor asks about W8.
  - Score −8; alignment `HEAGAWGHEE / --P-AWHEAE`.
- `results/blast_summary.csv`: hits per protein. Only firefly and click
  beetle have cross-family hits.
- `results/trees/*.nwk`: the trees in Newick format.
- `notebooks/01_analysis.ipynb`: reruns everything.
- `docs/FINAL_REPORT.pdf`: the 23-page report.

---

## 6. Results & Analysis

Present this as a story in three acts:
1. No shared sequence.
2. Composition follows ancestry.
3. One cautious signal, tested properly.

### Act 1: H1, no shared sequence (supported)

**Pairwise alignment (PDF Table 2)**

| Pair type | Pairs | Median identity | Median SW z |
|---|---|---|---|
| Same family | 209 | 68% | 130 |
| Luminous vs its own control | 113 | 30% | 15 |
| Firefly vs click beetle | 32 | 49% | 137 |
| All other cross-family | 1,650 | 20% | 0.0 |

- **Interpretation.**
  - Within families: clearly homologous.
  - Luciferase vs control: still clearly related, because both come from the
    same ancestral enzyme.
  - Unrelated luciferases look exactly like shuffled sequences.
- **Weak hits.**
  - 45 of 1,650 unrelated pairs reached z > 3 (maximum 6.7).
  - Across 1,650 tests with only 20 shuffles, a few such values are
    expected by chance.
  - **BLAST supported none of them.**
- **BLAST.** 684 significant hits (E < 10⁻³). The only cross-family hits are
  firefly ↔ click beetle, with E-values so small they are reported as 0.
- **DP check.** The hand-written table gives a score of −8, matching
  Biopython.
- **Motifs.** 4 PROSITE patterns, none crossing independent families.
- **Peptides.** 1,976 peptides, of which 2 are shared, both firefly/click
  beetle.
- **Trees.**
  - They reproduce known biology.
  - The brittle-star luciferase groups with its own dehalogenase, not with
    *Renilla*. This independently confirms Lau et al. 2025.
- **Conclusion.**
  - Six independent methods agree.
  - The single exception, firefly/click beetle, is shared **ancestry** (both
    from ACS), not convergence.

### Act 2: Properties follow ancestry
- **Clustering.** Ward clustering on composition recovers the families: ARI =
  **0.82**. Most mismatches are fireflies mixing with click beetles, which
  is expected for relatives.
- **Kruskal–Wallis.** Across the 10 families, p ranges from 1.8 × 10⁻⁸
  (GRAVY) to 3.3 × 10⁻⁷ (pI). Every property differs strongly by family.
- **Meaning.** At the global level, a protein's composition is set by its
  family, not by whether it makes light. This supports H0 globally, and it
  is why matched controls are needed to look for anything subtler.

### Act 3: H2 and the novelty phase

**Step 1: the hint (5 original families).** GRAVY was lower in 5/5 and
aromaticity higher in 5/5. This was suggestive but found after looking at the
data.

**Step 2: the pre-registered replication FAILED (PDF Table 10).**

| New family | GRAVY (predicted lower) | Aromaticity (predicted higher) |
|---|---|---|
| Photoprotein | −0.32 ✔ | −0.007 ✘ |
| Oplophorus shrimp | **+0.76 ✘** | +0.032 ✔ |

Each new family contradicted one prediction. **Report this as a result, not a
failure of the project.** It is exactly what pre-registration is for: it
stopped us from publishing a false pattern.

**Step 3: main test on all 7 families (PDF Table 11).**

| Analysis | Property | Families in direction | Sign p (one-sided) | Permutation p | Holm |
|---|---|---|---|---|---|
| All 7 | GRAVY lower | 6/7 | 0.0625 | 0.55 | 0.55 |
| All 7 | **Aromaticity higher** | **6/7** | 0.0625 | **0.010** | **0.021** |
| Beetles merged | Aromaticity | 5/6 | 0.11 | 0.014 | 0.028 |
| Photoproteins excluded | Aromaticity | 6/6 | 0.016 | 0.009 | 0.019 |
| Leave-one-family-out (7 runs) | Aromaticity | 5/6 or 6/6 | – | 0.0003–0.072 | – |

- **GRAVY: not supported.**
  - 6 of 7 families point the predicted way.
  - But Oplophorus is +3.7 SD the other way, which outweighs all the others.
    The result is p = 0.55.
- **Aromaticity: supported, with caveats.**
  - p = 0.010, still significant after Holm (0.021).
  - It survives merging the beetles and removing photoproteins.
  - It weakens to p = 0.072 when LuxA is left out, so LuxA contributes the
    most.
  - Only one of the two new families agreed.
- **Cysteine %** (not predicted, two-sided): p = 0.013.
- **pI**: no pattern (p = 0.45).
- **Calibration:** 4% false positives on random features. The test is
  trustworthy.

**Step 4: substrate (E12, exploratory).**
- The 4 coelenterazine families have a mean centroid distance of **8.2**,
  against a null median of **6.3**. Exact p = **0.995**.
- They are, if anything, **more different** than random sets of families.
- **Sharing a luciferin does not make unrelated proteins compositionally
  similar.**

**Step 5: surface vs core (E13, exploratory, 76 AlphaFold models).**

| | Aromatic % (luminous − control) | Hydropathy |
|---|---|---|
| Exposed residues | higher in 6/7 families, **p = 0.0001** | p = 0.45 |
| Buried residues | no pattern, p = 0.70 | p = 0.98 |

- Both new families show the surface excess: photoprotein +4.4 points,
  Oplophorus +6.4 points.
- The photoproteins, which failed the whole-protein test, *do* have more
  aromatic residues on their surface. They lose them in the core, which
  cancels out at the whole-protein level.

### Script
> "Our results tell a story in three acts.
>
> Act one: no shared sequence. Unrelated luciferases have a median identity
> of 20% and a z-score of zero, exactly like shuffled sequences. BLAST finds
> no hits between independent families, no motif crosses families, and only
> 2 of nearly 2,000 tryptic peptides are shared, both between fireflies and
> click beetles, which share an ancestor. Six independent methods agree.
>
> Act two: composition follows ancestry. Clustering on composition alone
> recovers the families with an adjusted Rand index of 0.82. A protein's
> chemistry is mostly inherited.
>
> Act three is the novel part. Our pre-registered prediction failed. The
> shrimp luciferase is much more hydrophobic than its relatives, so 'less
> hydrophobic' does not generalise. We report that openly; this is exactly
> why we pre-registered. But aromaticity held up. Across all seven families,
> luminous proteins are more aromatic than their own relatives, with a
> permutation p of 0.010, still significant after correction, and robust to
> several checks.
>
> Two exploratory findings complete the picture. Families that share the
> same luciferin are not more similar, so the substrate does not shape
> overall composition. And in the AlphaFold models, the aromatic excess sits
> on the surface (p = 0.0001), not in the core (p = 0.70). Even the
> photoproteins, which failed the whole-protein test, show it on their
> surface."

### Likely questions
- **"The sign test gives 0.0625 but the permutation test 0.010. Which do you
  trust?"**
  - Both point the same way.
  - The sign test uses only the direction in 7 families, so it has a floor:
    6/7 can never go below 0.0625.
  - The permutation test also uses the size of each difference and every
    protein, while still keeping families as blocks.
  - It is calibrated (4% false positives), so it is the primary test, chosen
    before the data were seen.
- **"Why does `stats.csv` show sign-test p = 0.125 but `convergence_tests.csv`
  shows 0.0625?"** `analysis.py` uses a two-sided test (no direction
  assumed). `convergence.py` uses a one-sided test, because the direction was
  pre-registered.
- **"GRAVY was 6/7 too. Why is it not significant?"**
  - The permutation statistic sums standardized differences.
  - Oplophorus differs by +3.7 SD in the wrong direction, which outweighs
    six small negative ones.
  - Direction counts alone would hide this.
- **"Could aromaticity be driven by one family?"**
  - Leave-one-out p ranges from 0.0003 to 0.072.
  - Removing LuxA weakens it most, which we report.
  - That is why we call it a modest association.
- **"Why would aromatic residues be on the surface?"**
  - We do not claim a mechanism.
  - One hypothesis: Tyr and Trp are common at protein–ligand and
    protein–protein interfaces, and "exposed" in our proxy includes the
    lining of open binding clefts.
  - Testing this would need real pocket detection and experiments.
- **"Is p = 0.0001 the smallest possible value?"** Yes. With 10,000
  permutations the minimum is 1/10,001 ≈ 0.0001. No shuffle beat the
  observed value.
- **"Aren't E12/E13 data-dredging?"**
  - They are labelled exploratory and were designed after E11. That is why
    E13 is two-sided.
  - They need independent confirmation, and we say so.

---

## 7. Conclusion & Future Work

### Key findings (one line each)
1. **H1 supported.** There is no shared sequence, motif or peptide across 11
   independent origins. The only exception (firefly/click beetle) is shared
   ancestry.
2. **Composition follows ancestry** (ARI 0.82).
3. **A pre-registered test rejected the "less hydrophobic" hint.** It is a
   negative result, reported honestly.
4. **A family-controlled aromaticity association.** p = 0.010 (Holm 0.021)
   across 7 families.
5. **The aromatic excess is on the surface** (exploratory). p = 0.0001
   exposed, p = 0.70 buried.
6. **A shared substrate does not give a shared composition.** p = 0.995.

**Answer to the research question.** Independently evolved luminous proteins
converged in **function, not sequence**. Their composition is set mainly by
ancestry. One modest exception is a surface aromatic enrichment. It is an
**association, not a cause**.

### Contributions beyond the literature
- **What the literature does.** It mostly studies one family at a time, or
  compares families qualitatively. Residue-level convergence has been
  described only *within* beetles (He 2024; Zhang 2020).
- **What our search did not find** (search done on 2026-11-24):
  - a quantitative, cross-family test against each family's own non-luminous
    relatives;
  - a substrate-convergence test.

  We say "did not find", not "first".
- **What we contribute:**
  - a curated, versioned multi-origin dataset with matched controls;
  - a family-stratified, calibrated permutation framework;
  - a pre-registered replication, honestly reported;
  - a substrate test;
  - a structural localisation of the signal;
  - an independent reproduction of two published findings (brittle star vs
    *Renilla*; firefly vs click beetle).

### Limitations (say these before the professor does)
- Only 7 families have controls.
- Oplophorus has a single luminous sequence, and its FABP controls are only
  distantly related.
- Photoproteins are not classic luciferases. Results are reported with and
  without them.
- Signal peptides were kept.
- The burial measure is a proxy and cannot separate pockets from the general
  surface.
- E12 and E13 are exploratory.
- This is a course project, not peer-reviewed research.

### Future work
- Confirm the surface-aromatic result on more families with controls:
  ctenophore photoproteins, *Odontosyllis* and the tunicate luciferase.
- Use real pocket detection (for example fpocket) and compare the residues
  lining the luciferin pocket.
- Analyse mature proteins, with signal peptides removed.
- Structural comparison of the AlphaFold models across families.

### Course coverage (PDF Table 9)
The project uses W2, W3, W5–W8, W9 (dot plots), W10, W11, W12, W13 (through
Pfam/InterPro HMM domains), W14 and W15.

Not applicable (no DNA or genome data):
- W1 (origin of replication);
- W4 (genome assembly);
- W9 (sorting by reversals);
- transcriptomics;
- HIV.

### Closing script
> "To conclude: nature solved the problem of making light many times, with
> unrelated proteins, and those proteins share no sequence. Their chemistry
> is mostly inherited from their ancestors. We tested a pattern we had
> noticed by pre-registering it, and the hydrophobicity part failed, which we
> report openly. What survived is a modest, family-controlled enrichment of
> aromatic residues, located on the protein surface. This is an association,
> not a cause, and it gives a concrete hypothesis for future structural and
> experimental work. Everything is reproducible from one notebook and one
> dataset file. Thank you, and I am happy to take questions."

---

## Quick-reference numbers (memorise these)

| Item | Value |
|---|---|
| Proteins | 81 = 62 luminous + 19 controls |
| Families / origins | 10 families, 11 origins; 7 with controls |
| Protein pairs aligned | 3,240 |
| Unrelated pairs | 1,650; 20% identity; z = 0 |
| Same family | 68% identity; z = 130 |
| BLAST hits | 684; cross-family only firefly ↔ click beetle |
| PROSITE patterns | 4; none crosses families |
| Tryptic peptides | 1,976; 2 shared (beetles) |
| ARI | 0.82 |
| AlphaFold models | 76 / 81 |
| Pre-registration commit | `d2978e2` |
| Aromaticity, 7 families | 6/7; p = 0.010; Holm 0.021 |
| GRAVY, 7 families | 6/7; p = 0.55 (Oplophorus +3.7 SD) |
| Calibration | 4% false positives at α = 0.05 |
| Substrate test | 8.2 vs 6.3; p = 0.995 (210 sets) |
| Surface aromatic | p = 0.0001 exposed; 0.70 buried |

## Glossary (in case you are asked to define terms)
- **GRAVY:** grand average of hydropathy. The mean Kyte–Doolittle value over
  all residues. Positive means hydrophobic.
- **Aromaticity:** the fraction of Phe + Trp + Tyr.
- **pI:** the pH at which the protein has no net charge.
- **BLOSUM62:** a substitution matrix built from conserved blocks of
  proteins that are at most 62% identical.
- **z-score (alignment):** how many SDs the real alignment score is above the
  scores of shuffled sequences.
- **E-value (BLAST):** the number of hits this good expected by chance in the
  database.
- **ARI:** adjusted Rand index. The agreement between two groupings,
  corrected for chance (1 = identical, 0 = random).
- **Kruskal–Wallis:** a rank-based test of whether groups have the same
  distribution (a non-parametric ANOVA).
- **Permutation test:** builds the null distribution by shuffling labels.
  It makes no distributional assumptions.
- **Holm correction:** a step-down multiple-testing correction that controls
  the family-wise error rate.
- **Pre-registration:** fixing the hypothesis and the analysis before seeing
  the data.
- **pLDDT:** AlphaFold's per-residue confidence, from 0 to 100.
- **Pseudo-replication:** treating non-independent data points, such as
  related proteins, as independent.
