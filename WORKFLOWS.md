# Reproduction guide

The frozen and full routes reproduce the v1.1.0 benchmark. Both target the 75-page edition. Pagination can vary by renderer.

The [final thesis](thesis/Hif1a-revised-thesis.pdf) is a separate 84-page author export. The [S5 archive](thesis/Hif1a-local-supplement.zip) includes a table guide and SHA256SUMS.txt. The [S6 pilot](thesis/S6-pilot.md) accompanies the slides. These additions are archived evidence outside both rebuild routes. The presentation pairs the original volcano plots (14a, 15a, 16a) with interaction plots (14d, 15d, 16d). Both sets are in scripts/slides/figures. The final thesis contains 32 scientific panels and ten tables. The display index and evidence.tsv describe the benchmark only.

Original work is reserved. Obtain written permission before copying or executing it. Supplement readers need the complete repository for the relative links and commands below.

## Clean installation

Keep additional files outside the checkout. The integrity check rejects extra files except under work, environments, .venv, .git and Python cache directories.

Use a short local writable directory on Windows x64, CPython 3.12 with venv and pip (3.12.14 locally, 3.12.10 on the GitHub Windows runner), 7-Zip on PATH or in its standard Program Files location, and Times New Roman. Start from the repository root in PowerShell. Do not activate a pre-existing R or Python environment.

### Direct installation

Use a fresh folder for each installation. Leave ARCHIVES and WHEELS unset for direct retrieval. Run these commands for the full environment.

~~~powershell
python -B audit.py
python -B install.py
.\.venv\Scripts\python.exe -B reproduce.py frozen
.\.venv\Scripts\python.exe -B reproduce.py full
~~~

For a document-only installation use python -B install.py --render-only instead of install.py, then run only the frozen command. This omits R and the analytical libraries.

[Direct downloads](network.json) pin 85 archives by SHA-256. On transfer errors the installer retries with a delay. For CRAN it can use the same path on cran.rstudio.com, cran.stat.auckland.ac.nz or cran.ma.imperial.ac.uk. Every source must satisfy the original digest. The R installer uses the historical CRAN release directory. For the 21 Bioconductor files the installer tries the TU Dortmund mirror, bioconductor.org and then the pinned Posit URL. Dated Posit snapshots provide 52 different builds of the original package versions. The R inventory records the original build dates. Version checks apply to both sets. Keep their caches separate. A hash mismatch stops installation. Do not accept a substituted version or edit a hash to bypass a failure.

### Private recovery

The original Hif1a-offline-install.zip is local recovery media. Do not distribute it with the project. Keep it outside this tree. The following commands assume that the ZIP is beside the checkout. Only extract after checking the digest. The package contains original installers and wheels.

~~~powershell
$kit = '..\Hif1a-offline-install.zip'
if ((Get-FileHash $kit).Hash -ne 'eeb4d6993cd992f914efa75713a3d181581800147bcb858aeb8736190bab7340') { throw 'Unexpected kit' }
Expand-Archive -LiteralPath $kit -DestinationPath ..\kit
$env:ARCHIVES = (Resolve-Path ..\kit\archives).Path
$env:WHEELS = (Resolve-Path ..\kit\wheels).Path
python -B audit.py
python -B install.py --offline
.\.venv\Scripts\python.exe -B reproduce.py frozen
.\.venv\Scripts\python.exe -B reproduce.py full
~~~

The installer checks [archive digests and source URLs](archives.json) before extraction. It installs [five locked Python wheels](requirements.txt), Quarto 1.8.27, portable LibreOffice 26.2.4 and R 4.6.1 under the checkout. Windows R binaries and three source packages provide Bioconductor 3.23, DESeq2 1.52.0, fgsea 1.38.0 and mouse annotations. [The inventory](packages.tsv) includes runtime packages. The full analysis verifies 111 R package versions. Nothing requires an existing R installation.

The original [offline archive record](archives.json) documents historical sources. Those links can expire. Offline mode requires both local directories and never falls back to an archive download. Keep all third-party binaries outside Git. Only original project materials are covered by the [rights notice](LICENSE).

Each route refuses an existing output folder. Rename work/frozen or work/full to preserve an earlier run. Diagnostics remain under work. Use a fresh checkout to test the entire installation again. No Git server, university cluster, evidence folders, fitted object or investigator account is required.

## Data lineage and reproduction boundaries

1. The investigators' [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131364) supplies four groups with three libraries each. The [ENA crosswalk](metadata/source/ena_selected_runs.tsv) and [sample sheet](metadata/samples.tsv) resolve GSM, SRR, BioSample and the historical fitted-column aliases. Replicate labels do not identify matched donors.
2. Historical processing used FastQC, variable trimming, STAR and featureCounts against GRCm39. [Mapping metrics](metadata/thesis-audit/alignment_table_comparison.tsv) and [module results](metadata/thesis-audit/fastqc_module_statuses.tsv) are observations from retained logs. These stages are documented, not re-executed.
3. The verified corrected featureCounts file had SHA-256 18cf1f649733501498356330ee149165592208fe3204754f54773894797bfc0e. The export checked every value against the retained raw matrix, removed annotation columns, replaced paths with canonical identifiers and ordered libraries as WT control, KO control, KO LPS, WT LPS. [Counts](data/counts.tsv.gz) contain gene and 12 integer columns. Earlier duplicated controls and the spreadsheet missing six genes are excluded. See [filter membership](history/gene_filter_ledger.tsv).
4. Historical reconstruction used a row sum above 45 with six spreadsheet exclusions, leaving 17,364 genes versus 17,370 restored. [Sensitivity comparisons](history/sensitivity_summary.tsv), [test semantics](history/threshold_bridge.tsv), [partial strand checks](history/partial_strands.tsv) and [controlled GO results](history/controlled_GO.tsv) are frozen comparisons. The four compressed controlled families in history hold the historical 130-gene list fixed and vary annotation, universe and multiplicity. These historical results support Figure 17 and Table 6. They cannot demonstrate a uniform all-sample strand correction.

The [accession exception](metadata/identity_exception.tsv), [read lengths](metadata/processing.tsv) and [256 comparisons](history/comparison_checks.tsv) document source checks. The raw read headers and aligner logs remain outside the package. A full run writes GO membership to work/full/enrichment/modern_gene_memberships.tsv.gz. The frozen GO results contain term statistics.

## Executable stages

| Stage | Inputs and operation | Product |
|---|---|---|
| Integrity | [audit.py](audit.py) checks the [manifest](SHA256SUMS), archive contents, local links and matrix schema | Stops before analysis if an input changed |
| Frozen | Copy manuscript source, references, style, tables and images into work/frozen | Editable thesis and PDF under work/frozen/thesis |
| Import | [prepare.R](prepare.R) validates unique genes, sample order, integer counts, nonduplicated libraries and group structure. Require at least ten reads in three libraries | 40,840 filter decisions, 16,142 retained genes and a new local analysis input |
| Fit | [Factorial fit](scripts/modern_fit.R) uses [model parameters](config/modern-analysis.json), WT and control references, ratio size factors, parametric dispersions and Wald tests | work/full/profiles/modern_factorial contains normalised counts, VST, PCA, diagnostics and five contrasts times three tests |
| Contrast | KO minus WT at control and LPS, LPS minus control within each genotype, and KO response minus WT response | Ordinary and absolute-effect threshold tests have alpha 0.05. The additional historical_unthresholded sensitivity uses alpha 0.10 in this modern model. Only the ordinary estimates receive ashr shrinkage for presentation |
| Hallmark | [Hallmark analysis](scripts/hallmark.R) ranks finite ordinary Wald statistics with observed P, uses the [mouse MH release](resources/gene-sets/hallmark-source.json) and [seed 61008](config/portfolio-analysis.json) | work/full/tables contains signed ranks, 49 eligible sets per contrast, leading edges, per-contrast BH and pooled sensitivity |
| GO | [GO analysis](scripts/modern_enrichment.R) maps exact symbols through org.Mm.eg.db 3.23.0 and GO.db 3.23.1. Directional ORA uses BH-eligible mapped backgrounds, sizes 10â€“500 including zero overlaps. Ranked GSEA uses mapped signed statistics, sizes 15â€“500 and seed 61007 | work/full/enrichment contains ten ORA families, five GSEA families, ranks, membership and diagnostic summaries. Compare [frozen families](expected/go) |
| Displays | [Analytical plots](scripts/december_analysis.R), [PCA](scripts/december_pca.R), [design diagrams](scripts/december_design.R) and [driver joins](R/thesis_drivers.R) combine new estimates and historical evidence. PCA checks fresh scores before reusing label positions | work/full/manuscript/assets contains PNG and PDF figures, data tables and the driver ledger |
| Document | [Table and panel assembly](scripts/build_december.py), Quarto and [LibreOffice UNO](scripts/export_december_uno.py) refresh fields and export the thesis | work/full/thesis contains the DOCX and PDF. LibreOffice pagination can differ from Word |
| Supplement | [Packaging script](scripts/package.py) assembles the reference supplement from the explicit published file list | Run python -B scripts/package.py. It writes work/Hif1a-supplement.zip with fixed metadata. Compare against the tracked ZIP on the reference platform |

See the [figure and table index](manuscript/README.md) for the source of every display. Frozen history includes chart and gene comparisons. Numerical source tables for the regenerated displays come from the fresh fit and enrichment. Textual interpretation and literature citations remain authored material.

## Presentation

The 58-slide, 16:9 [presentation](docs/index.html) and [static master](docs/Hif1a-slides.pdf) are the two files in docs. Opening index.html directly also works. Use the slide selector, arrow keys or swipe. Hover over marks for details. The cutoff control filters existing adjusted values, with independent filtering fixed at the original alpha. Selecting another test uses a different results table.

From the repository root, run python -B scripts/build_slides.py to generate work/slides/index.html from the [presentation sources](scripts/slides/), fitted model tables and display data. Compare its SHA-256 with docs/index.html. The slide and thesis graphics use Times New Roman. The plot exporter in [display_style.R](R/display_style.R) requires R with Cairo support and the locally installed font. The builder verifies ten discovery series and six signed-rank curves. Curves use absolute Wald weights on hits and equal steps on misses. Labels use the stored enrichment results. To regenerate a visual copy of the PDF, open the generated HTML in Chrome, print to PDF at 100% with backgrounds, no margins or browser headers and the CSS page size. The print view resets the controls. The presentation PDF is a separate export from the same source. Browser versions and PDF metadata can affect its bytes.

The [orientation summary](history/strand_orientation.tsv) supplies the numerator and denominator for informative reads in six stimulated libraries. The partial recount measures changes in gene counts. Neither file covers control libraries.

## Acceptance criteria

R analysis subprocesses use the C locale so that gene symbols sort consistently across Windows regions.

### Cross-machine checks

The original Windows reference remains in expected and manuscript/assets. To require this exact local build, set `$env:STRICT_LOCAL='1'` before the full command. Remove that setting to allow the independent Windows runner profile. The frozen route uses the approved edition figures.

The [hosted fingerprints](expected/hosted-sha256.json) record the computed files from Windows Server 2022 at commits 5ea7816, 7812296 and 76119e3. They are comparison data only. The full workflow fits every model and rebuilds every plot from scratch. For each of two groups, the whole set must match either the local files or the hosted SHA-256 values. No mixtures within a group or unknown digests pass. For compressed references the digest covers decompressed bytes. The seven manuscript table includes require an exact local match.

- Numerical group. The hosted fit differed in 37 machine-readable files, including low-order floating-point differences and larger differences in shrinkage estimates. The largest observed absolute difference in a model file was 0.006885 in the WT response table. Comparisons require identical row and gene order, missingness, tested effect directions, individual 0.05 decisions, discovery counts, gene rankings, Hallmark results, GO enrichment tables and manuscript table includes. The numerical values used in downstream analysis come from that run. In [the second hosted fit](https://github.com/dchatterjee1597/Hif1a-macrophage-transcriptomics/actions/runs/51952556197), the maximum absolute difference in dispersion.tsv was below 3.37 × 10⁻⁹. The verifier requires the exact dispersion plot fingerprint corresponding to the fitted numerical profile.
- Graphics group. The 30 intermediate and 33 edition PNGs on the hosted runner differ slightly in rasterisation. The workflow requires the complete exact hash set, equal dimensions and root mean square channel differences below 0.5 on a 0-255 scale. The largest channel difference by this measure among the 33 edition PNGs in [the reference run](https://github.com/dchatterjee1597/Hif1a-macrophage-transcriptomics/actions/runs/51951101808) was 0.255 or less. The model results in that run matched the local profile exactly. The [diagnostic plots](scripts/editorial_diagnostics.R), [revised plots](scripts/editorial_figures.R) and [assembly](scripts/edition.py) produce manuscript/edition.

The [document verifier](scripts/verify_december.py) also checks joins, rounded numbers, 95% intervals, reference links, captions, sample identities and driver selections. The checks above apply to all regenerated PNGs, table sources and analytical summaries. Auxiliary vector PDF timestamps are excluded. The [edition check](scripts/check_edition.py) compares all 27 scientific graphics losslessly in both rebuilt formats, checks the repository link and compares normalised manuscript paragraphs with the Word master. Native tables and descriptions are checked separately.

The 75-page [benchmark PDF](thesis/Hif1a-v1.1.0.pdf) retains the author’s Word export through page 74. The last page includes the linked S4 paragraph. Word resampled some images, so the exported image hashes are recorded separately. The editable master remains private. Rebuilds use the supplied cover layout and logo in the DOCX and insert the original [cover page](manuscript/cover.pdf) in the rendered PDF. Page breaks and metadata may differ across office applications. The university mark belongs to its respective owner.

Warnings about the fgsea probability floor and omitted missing P values are expected. Inspect diagnostics before interpreting other warnings. A different font, locale, numerical library or graphics device can make the exact comparison fail. Investigate the first divergent file before changing an expectation. The [Windows workflow](.github/workflows/verify.yml) runs the integrity check. Manual dispatch runs independent frozen and full installations on Windows Server 2022 using upstream downloads. The full route reports each comparison stage and rejects any unrecognised difference before PDF export. Local success does not establish hosted execution.

The unmodified Harvard CSL is Patrick O'Brien's Cite Them Right 12th edition under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). The [MSigDB attribution](resources/gene-sets/THIRD_PARTY_NOTICES.md) covers the unmodified mouse GMT. The original work notice does not restrict these separately licensed resources.
