"""Draw the two README figures from the published DESeq2 and Hallmark tables."""
import csv
import gzip
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "overview"
OUT.mkdir(exist_ok=True)
INK, MUTED, WT, KO = "#142e42", "#435e71", "#006e73", "#b54418"


class Chart:
    def __init__(self, height, title):
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="900" height="{height}" viewBox="0 0 900 {height}" font-family="Arial, sans-serif">',
            f'<title>{escape(title)}</title>',
            '<rect width="100%" height="100%" fill="#f8fafc"/>',
        ]

    def label(self, x, y, text, color=INK, size=18, anchor="start", bold=False):
        weight = 700 if bold else 400
        self.parts.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" font-weight="{weight}" fill="{color}">{escape(text)}</text>')

    def line(self, x, y, end, bottom, color="#d4dfe6", width=1):
        self.parts.append(f'<line x1="{x}" y1="{y}" x2="{end}" y2="{bottom}" stroke="{color}" stroke-width="{width}"/>')

    def marker(self, x, y, color):
        if color == WT:
            self.parts.append(f'<circle cx="{x}" cy="{y}" r="7" fill="{color}"/>')
        else:
            self.parts.append(f'<rect x="{x-6}" y="{y-6}" width="12" height="12" fill="{color}"/>')

    def save(self, name):
        (OUT / name).write_text("\n".join(self.parts + ["</svg>", ""]), encoding="utf-8", newline="\n")


def responses():
    genes = ["Ccrl2", "Cxcl5"]
    effects = {}
    for key in ("genotype_control", "LPS_WT", "LPS_KO", "genotype_LPS"):
        with gzip.open(ROOT / f"expected/model/{key}__ordinary.csv.gz", "rt") as f:
            effects[key] = {r["gene"]: float(r["log2FoldChange"]) for r in csv.DictReader(f) if r["gene"] in genes}
    chart = Chart(399, "Estimated RNA levels relative to resting controls for each gene")
    chart.label(24, 35, "RNA relative to resting controls", size=22, bold=True)
    for x, group, color in [(514, "Control", WT), (670, "Hif1a knockout", KO)]:
        chart.marker(x, 29, color)
        chart.label(x+17, 35, group, color, 19, bold=True)

    def level(value):
        return round(295 - 27 * value, 2)

    for i, gene in enumerate(genes):
        x = 116 + 420*i
        chart.label(x+114, 73, gene, size=24, anchor="middle", bold=True)
        for n, tick in zip(range(-2, 9, 2), ["¼×", "1×", "4×", "16×", "64×", "256×"]):
            chart.line(x-26, level(n), x+237, level(n), "#94aabb" if n == 0 else "#d4dfe6")
            chart.label(x-36, level(n)+5, tick, MUTED, 16, "end")
        chart.label(x, 388, "Rest", MUTED, 18, "middle")
        chart.label(x+230, 388, "18 h LPS", MUTED, 18, "middle")
        baseline = effects["genotype_control"][gene]
        wt, ko = effects["LPS_WT"][gene], effects["LPS_KO"][gene]
        assert abs(baseline + ko - wt - effects["genotype_LPS"][gene]) < 1e-4
        for start, change, color in [(0, wt, WT), (baseline, ko, KO)]:
            y, end = level(start), level(start+change)
            chart.line(x, y, x+230, end, color, 4)
            chart.marker(x, y, color)
            chart.marker(x+230, end, color)
            fold = 2**change
            label = f"{fold:.1f}×" if fold < 10 else f"{fold:.0f}×"
            offset = (-33 if i else -19) if color == WT else (39 if i else 26)
            chart.label(x+(92 if color == WT else 133), round((y+end)/2+offset, 2), label, color, 19, "middle", True)
    chart.save("responses.svg")


def pathways():
    selected = {
        "HYPOXIA": "Hypoxia",
        "GLYCOLYSIS": "Glycolysis",
        "TNFA_SIGNALING_VIA_NFKB": "TNFα signalling via NF-κB",
        "INFLAMMATORY_RESPONSE": "Inflammatory response",
        "OXIDATIVE_PHOSPHORYLATION": "Oxidative phosphorylation",
        "MYC_TARGETS_V1": "MYC targets (V1)",
    }
    with (ROOT / "expected/hallmark_all_contrasts.csv").open() as f:
        results = {r["pathway"]: r for r in csv.DictReader(f) if r["contrast"] == "interaction"}
    chart = Chart(368, "Normalised enrichment scores for selected Hallmark gene sets")
    chart.label(24, 36, "Selected Hallmark gene sets", size=22, bold=True)
    chart.label(872, 36, "Normalised enrichment score", MUTED, 18, "end")
    chart.label(555, 81, "More positive in controls", WT, 18, "end", True)
    chart.label(585, 81, "More positive in knockout", KO, 18, bold=True)
    chart.line(570, 93, 570, 348, "#869cac", 2)
    for i, (key, name) in enumerate(selected.items()):
        row = results["HALLMARK_" + key]
        assert float(row["padj"]) < 0.05
        score = float(row["NES"])
        y, end = 114 + 42*i, round(570 + score*66, 2)
        color = WT if score < 0 else KO
        chart.label(24, y+6, name, size=19)
        chart.line(570, y, end, y, color, 22)
        chart.label(end + (-10 if score < 0 else 10), y+6, f"{score:+.2f}".replace("-", "−"), color, 18, "end" if score < 0 else "start", True)
    chart.save("pathways.svg")


if __name__ == "__main__":
    responses()
    pathways()
