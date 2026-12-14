# PLOS ONE: minimal change list for bioRxiv v2

**Sources.**
- bioRxiv v2 (posted 29 November 2022): main text and supplement. Line numbers below are the main text's.
- BatchMixtureModel at ref `Paper` (commit fbc9520, 23 November 2021). The repo README says to install this version.
- PLOS ONE policy pages, read 14 December 2026. The fee page refused access, so the APC is unverified.

No item needs new analysis. The work is text corrections, compliance with journal rules, and archiving.

One item could change that: **A1**. Neither the code for the v2 simulation study nor the code for the gene expression analysis is in the public repository. If it can't be found, those two sections must be rerun, and the revision is no longer minimal.

## Items

| | Item | Blocking? |
|---|---|---|
| A1 | Find and archive the code behind v2 | Yes |
| A2 | Data availability for each dataset | Yes |
| B1–B6 | Errors in the model description, checked against the code | Yes |
| C1–C8 | Claims the paper's own results don't support | Yes |
| D | Describe MCMC and chain selection as done | Yes (PLOS asks for MCMC settings) |
| E | Format, statements, references, figures | Yes, mechanical |
| F | AI-use disclosure | Yes, policy |
| G | Typos and small inconsistencies | No |

---

## A. Code and data

### A1. Code that produced v2 (blocking; high confidence)

On `origin/main`, the BatchClassifierPaper repository's last commit is dated 21 February 2022. It holds v1's code:
- `dataGeneration.R` makes 10 datasets in six scenarios, with base-case weights (0.75, 0.25).
- Its varying-representation matrix differs from supplement eq. 32.

v2 reports 100 datasets in each of **nine** scenarios (adding Log-Poisson, High-dimensional and Hardest) and a **gene expression** analysis (section 4, E-MTAB-145). No script for either exists on any branch. The Stockholm, Seattle and pseudo-ELISA scripts are there.

PLOS requires the code that underpins the findings and recommends an archive with a DOI.

To do:
1. Find the v2 simulation and gene expression scripts and their outputs (HPC home, local drives).
2. Record the exact package version behind each section. The `Paper` ref predates v2 by a year, so v2 may have used a later BatchMixtureModel or batchmix.
3. Commit the scripts, tag a release of BatchClassifierPaper and of the package, and archive both with a DOI (e.g. a Zenodo GitHub release). BatchMixtureModel is GPL-3, which meets the open-source requirement.
4. Say in the text which package version reproduces the paper. Also say that batchmix 3.x changes defaults: starting values, batch-specific weights, the corrected-data definition, sampled λ and the scale concentration, and proposal tuning. Otherwise anyone who installs the current package gets a different model.

### A1a. Pinning: decision of 14 December 2026, and where it does not reach

Decision: pin the paper to BatchMixtureModel ref `Paper`. The branch can still move, so the pin is commit `fbc9520` (23 November 2021). Tag that commit and archive it with a DOI; both need your GitHub and Zenodo accounts.

**Where the `Paper` ref holds (moderately high confidence):**
- The section 5 analyses: Stockholm, pseudo-ELISA and Seattle.
- Their scripts load `BatchMixtureModel` and were last changed on 21 February 2022.
- Between `fbc9520` and February 2022, BatchMixtureModel's commits touch only documentation, vignettes and a chain-number field. None changes the model or the sampler.
- Caveat: this assumes v2 reused these results rather than refitting them with a later package.

**Where it probably does not hold (moderate to high confidence):**
- The v2 nine-scenario simulation (section 3) and the gene expression analysis (section 4).
- **Timeline:**
  - `BatchMixtureModel` became `batchmix` on 14 June 2022 (batchmix commit `ef34266`).
  - Generating log-transformed Poisson data arrived on 17 August 2022 (`391862f`). That is the Log-Poisson and Hardest scenarios' mechanism. The `Paper` ref cannot generate them unless the v2 scripts did it themselves.
  - Batch-specific weights, a Gamma prior on the component weights, and starting the weights and concentration from the initial labels all arrived 4–10 August 2022.
  - The defaults for the batch-parameter priors changed on 17 November 2022 (`252dff7`): `m_scale` 0.01 to 0.1, `rho` 3 to 0.5, `theta` 1 to 0.5. That is twelve days before v2 was posted.
  - Any of these may sit behind v2's sections 3 and 4.
- **What doesn't change:** the formulas behind items B1–B4 are the same at `fbc9520`, `391862f` and `252dff7`:
  - corrected data divided by √S;
  - (S − 1) ~ IG(shape `rho`, scale `theta`);
  - batch-shift precision 1/(λδ²);
  - degrees of freedom 2 + G(2, 0.1).

  So section B's corrections hold whichever 2022 version ran.

**To pin sections 3 and 4:**
- Find the batchmix commit they used. batchmix's version stayed at 1.0.1 from June 2022 to May 2023, so the version number can't tell you which commit ran.
- If the library used for v2 is still installed (laptop or HPC), `packageDescription("batchmix")$RemoteSha` gives the commit for a GitHub install.
- Otherwise the v2 scripts or their saved outputs (A1) are the only record.
- Pin that batchmix commit for sections 3 and 4, and state the hyperparameters the simulations used (λ, α, β are not given for section 3 in v2; see D).
- If neither can be found, sections 3 and 4 need rerunning with the `Paper` ref. That means their figures change and the revision is no longer minimal.

### A2. Data availability statement (blocking)

PLOS ONE requires the data behind every result, without restriction, named with a repository and DOI or accession. It also requires the values behind every figure and summary statistic. For third-party data that can't be redistributed, the statement must describe the source and how to get access.

| Data | Source | Action |
|---|---|---|
| Stockholm ELISA | `chr1swallace/seroprevalence-paper`, `adjusted-data.RData` (GitHub) | Cite, as third-party data. Check the repository's licence; if redistribution is allowed, deposit the analysed subset with the code. |
| Seattle ELISA | `RBD_screen_results.csv`. The acknowledgements thank Dingens et al. for sharing "data and batch information". | Confirm whether the **batch labels** are public. If they were shared privately, get permission to deposit, or describe the access route under the third-party rule. |
| Gene expression | ArrayExpress E-MTAB-145 | Give the accession and the preprocessing (first four PCs, scaling). |
| Simulated data and pseudo-ELISA data | Generated | Deposit seeds and scripts. Also deposit the per-dataset scores behind Figs 1, 3C and 7 and supplement Fig 11. PLOS asks for the values used to build graphs. |

PLOS does not permit "data not shown"; the phrase doesn't appear in v2 at the moment.

---

## B. Errors in the model description, checked against the `Paper` code

Each item names the code line that settles it.

### B1. Corrected data (eq. 11; supplement eq. 13 and Algorithm 5)

- **Code:** `mvnSampler.cpp:614–618` computes Y = (X − µ_k − m_b)/√S_b + µ_k.
  - Main eq. 11 is correct.
  - Supplement eq. 13 and Algorithm 5 omit the square root, so they are wrong.
- **Algorithm 5 slips:**
  - The inner loop is over n again; it should be over p.
  - Its input description calls S "the batch effect on the class standard deviations". S multiplies variances (eq. 5).
- **Caveats to add,** wherever the corrected data are interpreted (Figs 5, 6, 8; lines 276–295):
  - Dividing by √S_b restores the batch-free variances but not the covariances. These become σ_pq/√(S_p S_q), because ⊕ scales only the diagonal.
  - The corrected data depend on each item's inferred class, so the visual separation in Fig 5 (line 278) partly follows from the classification. Nygaard et al. (ref. 32) already make this point.
  - Figs 5 and 8 show a point estimate, not data.

### B2. Batch-scale prior, and which of α and β is the shape

- **Code:**
  - The batch-scale prior is (S_b)_pp − 1 ~ IG(shape `rho`, scale `theta`) (`mvnSampler.cpp:167, 307`).
  - The Stockholm script sets `rho` ∈ {3, 11, 21} and `theta` ∈ {1, 5, 10} (`swedenModelling.R:173–174`).
- **Implication:** Table 1's α = {1, 5, 10} is the IG **scale** and β = {3, 11, 21} the **shape**. The prior mean is then 1 + α/(β − 1) = 1.5 for all three pairs, which is what the Table 1 caption claims.
- **Fix:** Line 107 ("shape α, rate β") swaps the roles and names the wrong parameter; correct it.
- **Captions:**
  - Fig 4 ("shape of 3 and a scale of 1") is right.
  - Figs 5 and 8 say "α = 11, β = 5"; under Table 1's convention this should be α = 5, β = 11, matching line 274.

### B3. Batch-shift prior variance

- **Code:** the target density uses precision 1/(λδ²), so m_b,p ~ N(0, λδ²) (`mvnSampler.cpp:89, 284`), with δ² the mean of the data's marginal variances.
- **Which text is right:**
  - Supplement eq. 6 is correct.
  - Main eq. 8 writes (λδ)²; Algorithm 2 and the MVT joint density write δ². Correct all three.
- **Interpretation (lines 274–276):**
  - Under N(0, λδ²) the prior SD is √λ·δ, about 0.32δ at λ = 0.1.
  - That is a third of the data's average SD; it is not "an order of magnitude smaller than µ_k".
  - Reword this, and the λ ≤ 0.1 advice (lines 390–392).
- **Not for the paper:** the initial draw `randn()/t` has SD λδ², which doesn't match the prior. It affects only starting values. It is fixed in batchmix 3.x.

### B4. Degrees-of-freedom prior

- **Code:** η_k − 2 ~ G(shape 2, rate 0.1), with location `t_loc = 2` (`mvtSampler.h:55–57`, `mvtSampler.cpp:82`).
- **Fix:**
  - Main text line 114 says ε = 20; the supplement says 2.0. Correct line 114 to 2.
  - State the shift to 2 in both places.
- **Citation:** I believe, with fairly high confidence, that Gamma(2, 0.1) is the Juárez and Steel prior. Check it against the paper before relying on it.

### B5. Iterations in the runtime claim

- The abstract says 15,000 iterations take 11.7 s (MVN) and 14.7 s (MVT); line 208 says 25,000.
- The v1 `modelling.R` runs `R <- 15000`, with burn-in 7,500 and thinning 25.
- Confirm the v2 value (A1) and make the two agree. Machine and timing method should be stated.

### B6. Simulation design, main text against the supplement

- **Class weights:** line 142 gives 75% for the first class; supplement §4.1.1 gives π = (0.70, 0.30). Use the v2 code to decide.
- **Scenario count:** supplement §4.1 says "six different scenarios"; there are nine.
- **Empty section:** supplement §4.2 "Additional results" is empty. Add the Fig 11 text there or remove the heading.

---

## C. Claims the paper's own results don't support

None of these needs new data; each is a rewording.

1. **"Consistently matches or outperforms"** (Discussion line 331). Line 193 and supplement Fig 11 contradict it for the High-dimensional and Hardest scenarios. Limit the claim to the two-dimensional scenarios and say where batchmix does worse.
2. **"[MVT] always matched or outperformed the MVN mixture in simulations"** (line 239). Check this against Fig 1, including the high-dimensional panels, before keeping "always".
3. **Plausibility of the higher seroprevalence estimates** (lines 349–355). The argument rests on point-estimate bias in simulations of a different design. Nothing in the paper assesses the intervals.
   - Reduce the claim to "consistent with", and state the limitation. Supplement Table 1 already shows that RF, LR and LR after ComBat (the Table's "LR - BC") give similar estimates, which is fair to note.
   - **Don't cite the 2026 held-out or S4 results here.** PLOS forbids referring to results not shown. Either include them, which is not minimal, or leave them out.
4. **Agreement across chains** (lines 189 and 384–386). Fig 2 shows only the chains kept after Geweke filtering. That can't show that disagreement "is not common". Say the chains shown are the retained ones. We also know chains can all share a poor mode, which no between-chain check detects. One sentence acknowledging this is honest and costs nothing.
5. **High dimensions** (lines 395–396). "The main limitation … is computational … rather than theoretical" contradicts lines 193–195, where performance is poor and possibly due to the sampler or priors. Make the two consistent.
6. **"Significantly lower"** (line 292). No test is reported, so use "lower", or report a test.
7. **The pseudo-ELISA check** (lines 297–310, 359–361). Data simulated from the fitted model resembling the real data is a posterior-predictive-style check of fit. It does not show that the parameters are accurate, and the fit there is correctly specified by construction. Say so where it's used as support.
8. **Fig 4C caption.** It says "population 95% confidence intervals" for the MVT model. These are credible intervals from a single chain.

---

## D. MCMC settings and chain selection

PLOS ONE's statistical reporting rules ask Bayesian papers to explain prior choices and report MCMC settings. To do:

- **Simulations:**
  - State the number of chains (10 in v1's `modelling.R`; confirm for v2), iterations, burn-in and thinning.
  - Describe the selection rule: drop chains with Geweke p < 0.05, then keep the chain with the highest median complete log-likelihood.
  - Say plainly that results come from one selected chain per dataset. This is mode selection, not a pooled posterior summary.
  - Report how many chains and datasets each step dropped, if the outputs allow it.
- **Real data:**
  - State the settings: 5 chains, 50,000 iterations, burn-in 20,000, thinning 100.
  - Say that chains were selected visually from log-likelihood traces, and that one "representative chain" per hyperparameter setting produced the estimates and intervals.
  - Add a small supplementary table of which chains were kept for each setting, so the selection is reproducible. This needs only the existing outputs.
- **Simulation hyperparameters:** v2 states λ, α and β only for the ELISA analyses (Table 1). Give the values used in sections 3 and 4, and the γ and κ settings if they differ from supplement §2.
- **Starting values:** state that chains start from prior draws (supplement Algorithm 2).
- **Proposal tuning:** say that tuning was manual across pilot runs (supplement §3.1).

---

## E. PLOS ONE format and statements

- **File:** DOCX or RTF, or LaTeX submitted as PDF. Double-spaced, with page and continuous line numbers. No footnotes; at most three heading levels.
- **Structure:**
  - Title page, Abstract, Introduction, then the middle sections, which may be renamed (Model, Simulations and so on are fine).
  - Then Acknowledgments, References, and supporting-information captions.
- **Abstract:** at most 300 words, with no citations. v2's abstract is about 296 words (rough count), so recount after the B5 and C1 edits.
- **Statements:**
  - Funding, competing interests and author contributions move from the manuscript to the submission form.
  - Contributions use CRediT roles, at least one per author.
  - The corresponding author needs an ORCID iD.
  - Update affiliations and the corresponding email where they have changed.
- **References:**
  - Use Vancouver style: numbered in order of appearance, in square brackets, listing six authors then "et al.".
  - Preprints are citable if they have a DOI. Check whether these have since been published and update them: Li et al. (ref. 25), Castro Dopico et al. (ref. 8), Christian & Murrell (ref. 9), and the Gelman et al. arXiv (ref. 15).
  - Ref. 14 (Fraley & Raftery 2007) is listed as "page 27". The supplement gives volume 24, issue 2; complete the page range.
  - Ref. 16 (Geweke) needs a proper citation.
- **Figures:**
  - Each figure goes in a separate TIFF or EPS file: 300–600 dpi, 789–2250 px wide, RGB or greyscale, Arial/Times/Symbol at 8–12 pt.
  - Captions go in the text after the paragraph that first cites the figure.
  - Re-export from the existing scripts; no recomputation needed.
- **Supporting information:** name items S1 Appendix, S1 Fig, S1 Table and so on, each file under 20 MB, with captions at the end of the manuscript. The current single supplement can become S1 Appendix, with figures inside it.
- **Cover letter:** one page at most. Mention the bioRxiv preprint. Disclose related manuscripts, including any follow-up paper by then under consideration.
- **APC:** not verified, because the fee page refused access; check it in the submission system.

---

## F. AI-use disclosure (policy; you decide the wording)

PLOS ONE requires disclosure of any AI use that generates or revises submission content, or supports the research. The disclosure must:
- name the tool;
- say how it was used and which parts of the work it affected;
- say how the outputs were checked.

It goes in the Methods, the Acknowledgments or a figure legend. Code generation counts. Language editing alone does not need disclosure.

For this revision, the AI-assisted work so far is:
- this change list, including the code checks behind section B;
- any batchmix 3.x changes, if the paper cites batchmix 3.x rather than the `Paper` version.

What to disclose, and its wording, are yours.

---

## G. Typos and small inconsistencies (not blocking)

- Section 5.1 heading: "Carlos Dopico" should be "Castro Dopico".
- Main-text spellings: popoular, bactchmix, low-dimensaional, seroprevlaence, correciton.
- Supplement spellings: exmple, distirbution, uniformative, accpetance, aimming, Iteratve, proporitons.
- Supplement eq. 61, third column: (0.91, 0.90) doesn't sum to 1. Check the v2 code; probably (0.10, 0.90).
- Supplement eqs 51–53: µ_2 is listed before µ_1, and the Σ, µ and η labels may be swapped between classes. Check them against the output.
- Supplement §8: p(1 − p) with p = 1/3 gives 2/9 ≈ 0.22. The text says p was "chosen as" the observed proportion 0.332. Make the formula and the stated rationale agree.
- Fig 7 caption says "Brier score"; line 313 says "squared distance". Use one name.
- Supplement §4.1.6 writes ν = (4, 7) for what the main text calls η_k.
- "less chains" should be "fewer chains" (supplement §6).

---

## Parked for the follow-up paper

These stay on the `resubmission` branch, out of this submission:
- S4, SBC, the ADEMP rerun of S1;
- GBD and the interaction term, PSIS-LOO;
- held-out Designs A and B, the new Figures 1 and 4;
- the batchmix 3.x refit of Stockholm.

## Decisions for you

1. **Software citation.** Decided 14 December 2026: pin to BatchMixtureModel `Paper` (`fbc9520`), with one sentence on 3.x defaults. Open: the batchmix commit behind sections 3 and 4 (A1a).
2. **If A1's code can't be found:** rerun the missing sections, or drop the gene expression section. The nine-scenario simulation is central, so it can't be dropped.
3. **Seattle batch labels:** whether they can be deposited (A2).
4. **The supplementary table of retained chains** (D): include it or not.
5. **AI-use disclosure** (F): what to disclose and how to word it.
