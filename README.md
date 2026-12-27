# Hif1a and the macrophage response to LPS

Macrophages change the way they use energy when they encounter bacteria. HIF-1α, a transcription factor best known for helping cells adapt to low oxygen, also helps coordinate that metabolic shift. **What happens to the inflammatory response when macrophages lose *Hif1a*, the gene that encodes HIF-1α?**

I revisited a [public RNA sequencing experiment](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131364) in mouse bone marrow-derived macrophages. The investigators exposed cells to lipopolysaccharide (LPS), a component of the outer membrane of Gram-negative bacteria. Eighteen hours later, both control and conditional knockout cells showed a strong inflammatory response. Where they differed, the most revealing evidence came from the cultures that had never encountered LPS.

**[Read the final thesis](thesis/Hif1a-revised-thesis.pdf)** · **[Interactive slides](https://dchatterjee1597.github.io/Hif1a-macrophage-transcriptomics/)** · **[Slide PDF](docs/Hif1a-slides.pdf)** · **[Reproduction guide](WORKFLOWS.md)**

## Did the cells respond less, or did they start lower?

After stimulation, knockout macrophages expressed less *Ccrl2* and less *Cxcl5* than controls. Looking at that single time point, we might conclude that losing *Hif1a* weakened the induction of both genes. Adding the resting cultures to the picture changes the interpretation.

![Ccrl2 rose 2.9-fold in both groups from different starting levels. Cxcl5 rose about 114-fold in controls and 16-fold in knockout cells.](overview/responses.svg)

*Each panel sets the resting control level to 1×. The lines connect model estimates for each group on a logarithmic scale. The numbers show the increase from each group’s own starting level.*

For ***Ccrl2***, the lines run almost parallel. Knockout cells started with about a third as much RNA as controls. Both groups then nearly tripled their expression, carrying that initial gap through to the end of the experiment.

For ***Cxcl5***, which encodes a chemokine that attracts neutrophils, the gap opened up during stimulation. Expression rose roughly **114-fold in controls and 16-fold in knockout cells**. The precise multiples are sensitive to the low resting counts of just one to six reads per library. The difference in induction is clear.

Across 16,142 genes in the analysis, **6,544** showed a difference between groups after stimulation. Asking how much each group changed from rest identified **3,926** genes with evidence of a different response to LPS. This second comparison, the *genotype-by-treatment interaction*, is the one that distinguishes the two stories above.

## Where did the responses diverge?

One clue came from *Pdk1*, a gene involved in how cells use the products of glucose breakdown. Its RNA roughly doubled in controls and fell to about an eighth of its resting level in knockout cells. Did other genes involved in energy metabolism follow a similar pattern?

I ranked genes by the evidence and direction of the difference in their LPS responses, then looked for groups of genes with related functions clustering towards either end of the list.

![Hypoxia, glycolysis, TNF signalling and inflammatory response favour controls. Oxidative phosphorylation and MYC targets favour the knockout.](overview/pathways.svg)

*Bars to the left mark gene sets whose RNA levels tended to rise more, or fall less, in controls. Bars to the right show the reverse. Bar length measures how strongly the genes cluster in the ranking.*

Genes involved in **glycolysis and adaptation to low oxygen** stood out on the control side. Several genes contributed to both signals. Genes involved in oxidative phosphorylation clustered towards the knockout side. The inflammatory response itself was prominent in both groups, with a stronger overall shift in controls.

Taken together, the findings suggest that macrophages lacking *Hif1a* still mount a substantial response to LPS, but the balance between inflammatory and metabolic programmes changes. Measuring glucose consumption, lactate production and CXCL5 secretion in the same cultures would help establish how these RNA differences translate into cell behaviour.

## A closer look at the knockout

One result seemed puzzling. Stimulated knockout cells contained **more total *Hif1a* RNA** than controls. Which parts of the gene did those transcripts contain?

In all three stimulated knockout libraries, sequencing reads joined exon 1 directly to exon 3. No such reads appeared in the three stimulated controls. This [evidence of exon skipping](thesis/Hif1a-local-supplement.zip) helps explain how a disrupted gene can still produce abundant RNA. Establishing how much functional HIF-1α protein remains would require a protein assay.

## About the project

I first analysed these data during my 2022 MSc project. For this 2026 reanalysis, I traced a mislabelled sample, recovered six genes lost during spreadsheet editing and brought the resting and stimulated cultures into a single statistical model. The original investigators generated the sequencing data. I used Codex to help develop the workflows, check the numerical evidence and prepare the manuscript and presentation.

The [interactive slides](https://dchatterjee1597.github.io/Hif1a-macrophage-transcriptomics/) let you switch genes and inspect individual libraries. The [84-page thesis](thesis/Hif1a-revised-thesis.pdf) develops the biological interpretation and documents the analysis.

<details>
<summary><strong>Study design, statistical tests and supporting data</strong></summary>

The 12 libraries cover four groups with three libraries each. The Cre-bearing controls (WT) and conditional knockouts (KO) were each sampled at rest and after 18 hours of LPS. Animal identifiers were unavailable, so the model treats libraries as independent. Shared donors could affect the uncertainty estimates.

The [DESeq2 counts of significant genes](expected/model_summary.tsv) use a Benjamini–Hochberg adjusted P value below 0.05 for each comparison. A stricter test for absolute log₂ effects greater than one identified 191 genes differing after stimulation and 78 with different responses. The six selected [Hallmark gene sets](expected/hallmark_all_contrasts.csv) passed the 5% adjusted threshold for the interaction. The [plotting script](scripts/build_overview.py) reads the published results directly.

[Principal components](manuscript/assets/figures/PCA.png) · [Volcano plots](manuscript/assets/figures/volcano.png) · [All genes on the interaction plot](manuscript/assets/figures/interaction.png) · [Correction record](manuscript/corrections.tsv)

The [benchmark tables, S1–S4](thesis/Hif1a-supplement.zip) document the twelve-library analysis. [S5](thesis/Hif1a-local-supplement.zip) adds sensitivity tests and transcript evidence. Historical preprocessing varied across samples and the retained counts are unstranded. Control alignments were unavailable for a complete stranded recount. The [two-library pilot, S6](thesis/S6-pilot.md) illustrates how strand assignment can affect individual genes. Its counts are separate from the main analysis.

</details>

<details>
<summary><strong>Reproduce the v1.1.0 benchmark</strong></summary>

Authorised reviewers need Windows x64, Python 3.12, 7-Zip and Times New Roman. Keep extra files outside the checkout or in work. The integrity check rejects unlisted files.

Follow the [installation and workflow guide](WORKFLOWS.md). Dependencies are downloaded from upstream providers and checked against locked hashes. Run either or both commands from the repository root in Windows PowerShell.

~~~powershell
.\.venv\Scripts\python.exe -B reproduce.py frozen
.\.venv\Scripts\python.exe -B reproduce.py full
~~~

The first renders the [75-page benchmark](thesis/Hif1a-v1.1.0.pdf) source with frozen displays. The second starts with [integer counts](data/counts.tsv.gz) and [sample identities](metadata/samples.tsv), fits the factorial model, tests pathways and rebuilds the figures, tables, Word file and PDF. Each route writes to its own directory under work. The [display index](manuscript/README.md) and [machine-readable map](evidence.tsv) connect the benchmark figures and tables to the supplement. The 84-page final thesis and S5–S6 are supplied separately. Neither command regenerates them.

</details>

## Rights and attribution

[All rights reserved](LICENSE) for original work. Execution and reuse require prior written permission except as permitted by law or applicable platform terms. See [third-party resource terms](resources/gene-sets/THIRD_PARTY_NOTICES.md) and the [citation style](manuscript/harvard.csl).
