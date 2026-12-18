"""Generate the README figures as SVG (stdlib only), in light and dark variants.

    python3 docs/figures/make_figures.py

Writes docs/figures/{abstract,decision}-{light,dark}.svg. Numbers come from
benchmark/RESULTS.md and calibration/experiments (E005, E007, E010); update them here
when those change.
"""

from pathlib import Path
from xml.sax.saxutils import escape

OUT = Path(__file__).parent

THEMES = {
    "light": {"fg": "#1f2328", "muted": "#59636e", "line": "#8c959f", "card": "#ffffff",
              "violet": "#eee8ff", "violet_e": "#8250df", "amber": "#fff4d6", "amber_e": "#bf8700",
              "green": "#e6f6ea", "green_e": "#1a7f37", "blue": "#e3f0ff", "blue_e": "#0969da",
              "coral": "#ffe9e6", "coral_e": "#cf222e", "gray": "#f3f4f6", "gray_e": "#8c959f"},
    "dark": {"fg": "#e6edf3", "muted": "#9198a1", "line": "#6e7681", "card": "#161b22",
             "violet": "#2a2145", "violet_e": "#a371f7", "amber": "#3a2e12", "amber_e": "#d29922",
             "green": "#12301c", "green_e": "#3fb950", "blue": "#0f2a4a", "blue_e": "#4493f8",
             "coral": "#3d1a1c", "coral_e": "#f85149", "gray": "#21262d", "gray_e": "#6e7681"},
}
FONT = "font-family=\"-apple-system,BlinkMacSystemFont,'Segoe UI',Helvetica,Arial,sans-serif\""


class Svg:
    def __init__(self, w: int, h: int, t: dict):
        self.w, self.h, self.t, self.parts = w, h, t, []

    def rect(self, x, y, w, h, fill, stroke, r=10, sw=1.5, dash=""):
        d = f' stroke-dasharray="{dash}"' if dash else ""
        self.parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" '
                          f'stroke="{stroke}" stroke-width="{sw}"{d}/>')

    def text(self, x, y, s, size=14, color=None, weight="normal", anchor="start", italic=False):
        st = ' font-style="italic"' if italic else ""
        self.parts.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color or self.t["fg"]}" '
                          f'font-weight="{weight}" text-anchor="{anchor}"{st} {FONT}>{escape(s)}</text>')

    def lines(self, x, y, items, size=13, gap=19, color=None, anchor="start", weight="normal"):
        for i, s in enumerate(items):
            self.text(x, y + i * gap, s, size, color, weight, anchor)

    def arrow(self, x1, y1, x2, y2, label="", color=None, label_dy=-7):
        c = color or self.t["line"]
        self.parts.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="2" '
                          f'marker-end="url(#arrow-{c.strip("#")})"/>')
        self._markers.add(c)
        if label:
            self.text((x1 + x2) / 2, (y1 + y2) / 2 + label_dy, label, 12, self.t["muted"], anchor="middle")

    _markers: set

    def render(self) -> str:
        defs = "".join(
            f'<marker id="arrow-{c.strip("#")}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" '
            f'markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{c}"/></marker>'
            for c in sorted(self._markers))
        return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" width="{self.w}" '
                f'height="{self.h}"><defs>{defs}</defs>' + "".join(self.parts) + "</svg>\n")


def card(s: Svg, x, y, w, h, role, title, body, title_size=16):
    t = s.t
    s.rect(x, y, w, h, t[role], t[role + "_e"])
    s.text(x + 16, y + 28, title, title_size, t[role + "_e"], "bold")
    s.lines(x + 16, y + 52, body)


def abstract(t: dict) -> str:
    s = Svg(1180, 560, t)
    s._markers = set()
    s.text(24, 38, "seqsniff: what is this sequencing library, really?", 22, weight="bold")
    s.text(24, 62, "A few thousand reads per run, no download: the library type, its target, and whether "
                   "the archive's label agrees.", 14, t["muted"])
    y, h = 90, 250
    card(s, 24, y, 220, h, "violet", "Input", [
        "Run, sample or study", "accessions (SRR, PRJNA, ...)", "or local .fastq(.gz) / .sra", "",
        "Archive labels from ENA:", "library_strategy, layout,", "platform, read count"])
    card(s, 284, y, 250, h, "amber", "Sample", [
        "First 3,000 reads of the run", "", "ENA: one HTTP range request", "(first 1.5 MB, no download)",
        "or NCBI fastq-dump, or a file", "", "Head ≈ middle ≈ tail (E006)"])
    card(s, 574, y, 300, h, "green", "Per-read signals", [
        "Trim adapters; drop dimers", "Amplicon-derived read if any of:",
        "  • primer in the first 70 bases", "  • common start on E. coli 16S",
        "  • SSU rRNA (embedded SILVA sketch)", "  • the run's common start 12-mer",
        "LSU rRNA reads; rRNA strand", "PhiX / synDNA spike-ins; layout"])
    card(s, 914, y, 242, h, "blue", "Report", [
        "Verdict:", "  shotgun · amplicon (+ region)", "  mixed · metatranscriptome", "  low-info", "",
        "+ the reason that decided it", "+ label check, layout check", "+ every feature (TSV/JSON)"])
    for x1, x2 in ((244, 284), (534, 574), (874, 914)):
        s.arrow(x1 + 2, y + h / 2, x2 - 4, y + h / 2)
    # Headline numbers.
    yb = 380
    s.text(24, yb, "On a benchmark of 628 runs from 30 studies, labeled from their Methods sections", 15,
           weight="bold")
    stats = [("166 / 171", "held-out runs correct", "9 studies never used for tuning"),
             ("21 / 21", "archive mislabels flagged", "e.g. 16S labeled WGS"),
             ("0.84 vs 1.00", "PARTIE vs seqsniff, 231 runs", "held-out: 63/67 vs 67/67 (E010)"),
             ("~25 / min", "runs from ENA", "0.2 s CPU per local run"),
             ("1 binary", "12 MB, static", "references built in")]
    w = 218
    for i, (big, mid, small) in enumerate(stats):
        x = 24 + i * (w + 15)
        s.rect(x, yb + 16, w, 112, t["card"], t["gray_e"])
        s.text(x + w / 2, yb + 58, big, 26, t["fg"], "bold", "middle")
        s.text(x + w / 2, yb + 86, mid, 13, t["fg"], anchor="middle")
        s.text(x + w / 2, yb + 106, small, 12, t["muted"], anchor="middle")
    return s.render()


def decision(t: dict) -> str:
    s = Svg(1000, 760, t)
    s._markers = set()
    s.text(24, 36, "The v1 decision rule: six checks in order, the first match decides", 20, weight="bold")
    s.text(24, 58, "Thresholds live in thresholds.toml, tuned on the train split (E005). amplicon_frac is "
                   "the share of informative reads that look amplicon-derived.", 13, t["muted"])
    steps = [
        ("Near-empty or adapter dimers?", "< 1,000 reads in the archive, < 100 readable, or < 50% of reads "
         "with a ≥ 30 bp insert", "low-info", "coral"),
        ("LSU (23S/28S) rRNA reads ≥ 2%?", "amplicon libraries have none; RNA libraries can be half SSU rRNA",
         "metatranscriptome", "violet"),
        ("amplicon_frac ≥ 50%?", "target from primers (ITS, 18S) or the 16S start (e.g. V4|V4-V5)",
         "amplicon", "green"),
        ("rRNA reads on one strand?", "away from the common start: ≤ 7.5% or ≥ 92.5% plus, ≥ 20 reads "
         "(stranded RNA)", "metatranscriptome", "violet"),
        ("amplicon_frac ≥ 10%?", "random read starts, with a share of amplicon reads", "mixed", "amber"),
    ]
    x0, w, h, gap = 24, 640, 70, 38
    for i, (q, detail, verdict, role) in enumerate(steps):
        y = 84 + i * (h + gap)
        s.rect(x0, y, w, h, t["card"], t["gray_e"])
        s.text(x0 + 16, y + 30, f"{i + 1}. {q}", 16, weight="bold")
        s.text(x0 + 16, y + 54, detail, 12.5, t["muted"])
        vx = 760
        s.arrow(x0 + w + 2, y + h / 2, vx - 4, y + h / 2, "yes")
        s.rect(vx, y + 14, 210, h - 28, t[role], t[role + "_e"], r=23)
        s.text(vx + 105, y + h / 2 + 6, verdict, 16, t[role + "_e"], "bold", "middle")
        if i < len(steps) - 1:
            s.arrow(x0 + 60, y + h + 1, x0 + 60, y + h + gap - 3, "no", label_dy=4)
            s.parts[-1] = s.parts[-1].replace('text-anchor="middle"', 'text-anchor="start"').replace(
                f'x="{x0 + 60}', f'x="{x0 + 70}', 1)
    y = 84 + len(steps) * (h + gap)
    s.arrow(x0 + 60, y - gap + 1, x0 + 60, y - 3, "no", label_dy=4)
    s.parts[-1] = s.parts[-1].replace('text-anchor="middle"', 'text-anchor="start"').replace(
        f'x="{x0 + 60}', f'x="{x0 + 70}', 1)
    s.rect(x0, y, w, 52, t["card"], t["gray_e"])
    s.text(x0 + 16, y + 32, "6. Otherwise: random read starts, few amplicon reads", 16, weight="bold")
    s.arrow(x0 + w + 2, y + 26, 756, y + 26)
    s.rect(760, y + 3, 210, 46, t["blue"], t["blue_e"], r=23)
    s.text(865, y + 32, "shotgun", 16, t["blue_e"], "bold", "middle")
    s.text(24, y + 92, "Alongside every verdict: label_flag (archive library_strategy disagrees), layout_flag "
                       "(PAIRED/SINGLE, platform), control_flag (PhiX, synDNA).", 13, t["muted"])
    return s.render()


if __name__ == "__main__":
    for name, fn in (("abstract", abstract), ("decision", decision)):
        for theme, t in THEMES.items():
            (OUT / f"{name}-{theme}.svg").write_text(fn(t))
            print(OUT / f"{name}-{theme}.svg")
