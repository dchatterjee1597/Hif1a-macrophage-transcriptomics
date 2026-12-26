"""Bundle only the listed scientific supplements for local review."""

from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED, ZipInfo
from thesis_run import ROOT

source = ROOT / "manuscript"
t = source / "assets/tables"
p = ROOT / "expected"
archive = ROOT / "work/Hif1a-supplement.zip"
archive.parent.mkdir(exist_ok=True)
files = {
    "S2/dispersion.tsv": source / "edition/dispersion.tsv",
    "README.md": source / "README.md",
    "S4/corrections.tsv": source / "corrections.tsv",
    "S4/references.json": source / "references.json",
}


def include(folder, base, names):
    for name in names.split():
        key = folder + "/" + name
        if key in files:
            raise ValueError(key)
        files[key] = base / name


include("S1", t, "samples.tsv sample_qc.tsv fastqc_summary.tsv alignment_summary.tsv")
include(
    "S2",
    t,
    """PCA_variance.tsv PCA_label_layout.tsv heatmap_values.tsv model_summary.tsv
    original_gene_evidence.tsv GO_sensitivity.tsv GO_display.tsv GO_lower_LPS_complete.tsv
    hallmark_focus.tsv method_sensitivity.tsv""",
)
include("S2", p, "PCA_selected_genes.tsv hallmark_all_contrasts.csv")
include(
    "S2",
    ROOT / "history",
    "threshold_bridge.tsv partial_strands.tsv strand_orientation.tsv",
)
for c in ["genotype_control", "genotype_LPS", "interaction", "LPS_WT", "LPS_KO"]:
    include("S2", p, c + "_hallmark_ranks.tsv")
    for test in ["ordinary", "effect_threshold"]:
        include("S2/model", p / "model", f"{c}__{test}.csv.gz")
include(
    "S2",
    ROOT / "resources/gene-sets",
    "hallmark-source.json THIRD_PARTY_NOTICES.md mh.all.v2026.1.Mm.symbols.gmt",
)
include(
    "S3",
    t,
    """pathway_driver_complete.tsv pathway_driver_selection.tsv pathway_overlap.tsv
    pathway_membership_complete.tsv driver_effects.tsv driver_sample_expression.tsv
    driver_ranks.tsv all_driver_normalised_counts.tsv""",
)
include(
    "S4",
    ROOT / "history",
    "gene_claim_comparison.tsv chart_summary_comparison.tsv figure_provenance.tsv",
)
include("S4", ROOT / "history", "gene_filter_ledger.tsv")

include("S1", ROOT / "metadata", "identity_exception.tsv processing.tsv")
include("S4", ROOT / "history", "comparison_checks.tsv")
files.update({"LICENSE": ROOT / "LICENSE", "WORKFLOWS.md": ROOT / "WORKFLOWS.md"})


def put(key, data):
    entry = ZipInfo(key, date_time=(2026, 12, 18, 0, 0, 0))
    entry.create_system = 3
    entry.external_attr = 0o100644 << 16
    z.writestr(entry, data, compress_type=ZIP_DEFLATED, compresslevel=9)


with ZipFile(archive, "w", ZIP_DEFLATED) as z:
    checks = []
    for key, path in sorted(files.items()):
        data = path.read_bytes()
        put(key, data)
        checks.append(sha256(data).hexdigest() + "  " + key)
    put("SHA256SUMS", "\n".join(checks) + "\n")
with ZipFile(archive) as z:
    assert z.testzip() is None and set(z.namelist()) == set(files) | {"SHA256SUMS"}
    for line in z.read("SHA256SUMS").decode().splitlines():
        digest, key = line.split("  ", 1)
        assert sha256(z.read(key)).hexdigest() == digest
    print(len(files), "supplement files verified")
