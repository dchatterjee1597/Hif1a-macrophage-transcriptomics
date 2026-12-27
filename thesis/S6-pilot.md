# Two libraries illustrate why strand choice matters

This companion note extends the presentation. The final thesis ends at S5. The twelve-library analysis still uses the original unstranded counts.

| Measurement | WT control 1 | KO LPS 1 |
|---|---:|---:|
| Reads retained after trimming | 59,609,516 | 45,063,713 |
| Mapped reads as a share of retained reads | 89.23% | 86.88% |
| Unstranded assignments | 38,906,890 | 30,713,517 |
| Forward assignments | 1,180,543 | 1,161,525 |
| Reverse assignments | 39,161,185 | 30,662,342 |
| Historical vs pilot unstranded correlation | 0.994850 | 0.994466 |
| Alignment time in minutes | 72.54 | 52.38 |

**What changed within a library?** Across 40,840 genes, historical and pilot unstranded counts agreed closely by Pearson correlation of log₂(count + 1). Changing strand assignment on the same pilot alignment could still move individual genes substantially. In KO LPS 1, *Lars2* fell from 230,864 unstranded assignments to 407 reverse assignments. The earlier reverse recount gave 389. The three modes assign reads independently, so their totals need not add up.

**What can two libraries establish?** Both ran locally on a 16 GB Windows laptop with three alignment threads and about 5.5 GiB peak working memory per alignment. Genotype and treatment both differ between these libraries. The pair cannot estimate an interaction, validate the complete analysis or establish donor pairing. No pilot count entered the twelve-library model.

## How to check the comparison

[Library totals and timing](S6-libraries.tsv) give read counts, Pearson correlations and alignment resources. [Selected gene counts](S6-genes.tsv) compare historical (legacy) and pilot assignments. U, F and R denote unstranded, forward and reverse counting. NA denotes unavailable evidence. These are raw counts.

Cutadapt 5.2 trimmed the 3′ adapter AGATCGGAAGAGC with minimum overlap 3, error rate 0.1, 3′ quality threshold 20 and minimum length 20. Subjunc 2.0.1 aligned single-end reads to a two-block GRCm39 index under its default unique-reporting policy. featureCounts counted each alignment in all three modes. Mapping percentages use retained reads as the denominator. Differences from historical STAR counts can reflect both trimming and alignment.

Both alignment files passed integrity checks. The initial reference placement check failed on chromosome Y. Of 193 test sequences, 173 had multiple exact matches on Y alone. A subsequent check restricted to the 20 unique sequences placed 18 correctly and left two unmapped. This restriction was chosen after the initial failure. Interpret repeat-rich loci cautiously.
