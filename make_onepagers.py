#!/usr/bin/env python3
"""Render the z2-gauge-mi-probe v0.1.1 one-pagers (ReportLab, US Letter), then the 300 DPI PNGs.

    python3 make_onepagers.py

Writes, in the repository root:
    z2-gauge-mi-probe-one-pager-v0.1.1.pdf / .png
    z2-gauge-mi-probe-cdps-one-pager-v0.1.1.pdf / .png

Every number on these pages comes from the committed record: ONE_PAGER.md,
summary.md, README.md and results.json. The PNG step needs pdftoppm
(poppler-utils) and stamps 300 DPI.
"""
import shutil
import subprocess
from pathlib import Path

from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib import colors

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFont(TTFont("DejaVu-Bold", "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"))

ROOT = Path(__file__).resolve().parent
W, H = letter
LM, RM = 46, W - 46

INK = colors.HexColor("#111111")
MUT = colors.HexColor("#555555")
ACC = colors.HexColor("#0b3d91")
BAD = colors.HexColor("#d7263d")
GOOD = colors.HexColor("#1b7f3b")
BAND = colors.HexColor("#fdecef")
HEADBG = colors.HexColor("#e8eef8")
LINE = colors.HexColor("#bbbbbb")


class Page:
    def __init__(self, out, title):
        self.c = canvas.Canvas(str(out), pagesize=letter)
        self.c.setTitle(title)
        self.c.setAuthor("Heywood Geblomi")
        self.y = H - 44

    def header(self, kicker, title, subtitle, byline):
        c = self.c
        y = self.y
        c.setFillColor(MUT); c.setFont("DejaVu-Bold", 8)
        c.drawString(LM, y, kicker)
        y -= 26
        c.setFillColor(INK); c.setFont("DejaVu-Bold", 22)
        c.drawString(LM, y, title)
        y -= 17
        c.setFillColor(ACC); c.setFont("DejaVu-Bold", 11.5)
        c.drawString(LM, y, subtitle)
        y -= 14
        c.setFillColor(MUT); c.setFont("DejaVu", 9)
        c.drawString(LM, y, byline)
        y -= 10
        c.setStrokeColor(INK); c.setLineWidth(1); c.line(LM, y, RM, y)
        self.y = y

    def para(self, text, size=9, leading=11.6, font="DejaVu", color=INK, indent=0):
        c = self.c
        y = self.y
        c.setFont(font, size); c.setFillColor(color)
        line = ""
        for w in text.split():
            t = (line + " " + w).strip()
            if c.stringWidth(t, font, size) > RM - LM - indent:
                c.drawString(LM + indent, y, line); y -= leading; line = w
            else:
                line = t
        if line:
            c.drawString(LM + indent, y, line); y -= leading
        self.y = y
        return y

    def head(self, text):
        c = self.c
        y = self.y - 8
        c.setFillColor(ACC); c.setFont("DejaVu-Bold", 11)
        c.drawString(LM, y, text)
        self.y = y - 14

    def table(self, cols, hdr, rows, rh=15, size=8.5, highlight=None, colorize=None):
        c = self.c
        y = self.y
        top = y + 4
        c.setFillColor(HEADBG); c.rect(LM, y - 4, RM - LM, rh, stroke=0, fill=1)
        c.setFillColor(INK); c.setFont("DejaVu-Bold", size)
        for x, h in zip(cols, hdr):
            c.drawString(x + 3, y, h)
        y -= rh
        for r in rows:
            hl = bool(highlight and highlight(r))
            if hl:
                c.setFillColor(BAND); c.rect(LM, y - 4, RM - LM, rh, stroke=0, fill=1)
            for i, (x, val) in enumerate(zip(cols, r)):
                col = colorize(r, i, val) if colorize else None
                c.setFillColor(col or INK)
                c.setFont("DejaVu-Bold" if (hl or col) else "DejaVu", size)
                c.drawString(x + 3, y, val)
            c.setStrokeColor(LINE); c.setLineWidth(0.4); c.line(LM, y - 4, RM, y - 4)
            y -= rh
        c.setStrokeColor(LINE); c.line(LM, top, RM, top)
        self.y = y

    def code(self, lines):
        c = self.c
        for ln in lines:
            c.setFillColor(INK); c.setFont("Courier", 8.5)
            c.drawString(LM, self.y, ln)
            self.y -= 11

    def footer(self, left, right):
        c = self.c
        y = self.y - 5
        c.setStrokeColor(LINE); c.line(LM, y, RM, y)
        y -= 11
        c.setFillColor(MUT); c.setFont("DejaVu", 7.5)
        c.drawString(LM, y, left)
        c.drawRightString(RM, y, right)
        self.y = y

    def save(self):
        print(self.c._filename, "bottom y =", round(self.y, 1))
        if self.y < 30:
            print("WARNING: content runs into the bottom margin")
        self.c.showPage(); self.c.save()


def stat_cards(p, items, h=64):
    c = p.c
    y = p.y
    gap = 10
    w = (RM - LM - gap * (len(items) - 1)) / len(items)
    for k, (big, l1, l2, col) in enumerate(items):
        x = LM + k * (w + gap)
        c.setFillColor(colors.HexColor("#f3f6fb")); c.rect(x, y - h, w, h, stroke=0, fill=1)
        c.setFillColor(col); c.rect(x, y - h, 4, h, stroke=0, fill=1)
        bs = 24
        while bs > 12 and c.stringWidth(big, "DejaVu-Bold", bs) > w - 26:
            bs -= 1
        c.setFont("DejaVu-Bold", bs); c.drawString(x + 14, y - 28, big)
        c.setFillColor(INK); c.setFont("DejaVu", 8.2)
        c.drawString(x + 14, y - 42, l1)
        c.drawString(x + 14, y - 53, l2)
    p.y = y - h - 12


def main_page():
    out = ROOT / "z2-gauge-mi-probe-one-pager-v0.1.1.pdf"
    p = Page(out, "z2-gauge-mi-probe v0.1.1: vacuum mutual information and the spectral gap of a Z2 gauge ladder")
    p.header(
        "CDPS EDITION  /  Z2-GAUGE-MI-PROBE  /  v0.1.1  /  EXACT DIAGONALIZATION",
        "THE VACUUM DIDN'T NEED AN AUDIENCE",
        "Mutual information as an observer-free diagnostic of a finite \u2124\u2082 gauge ladder.",
        "Heywood Geblomi  |  January 1, 2027  |  v0.1.1  |  Python 3.13.5, NumPy 2.5.5, SciPy 1.18.1",
    )
    p.y -= 16
    stat_cards(p, [
        ("\u03b3 = 0", "no external measurement:", "the gap is already there", ACC),
        ("1,970/1,970", "Wolf\u2013Verstraete\u2013Hastings\u2013Cirac", "checks hold; min ratio 1.05918", GOOD),
        ("2.49e-14", "max link-vs-dual eigenvalue", "difference at L = 4 (Gauss law)", ACC),
    ])
    p.para("This bundle computes ground-state mutual information, correlations and spectral gaps of a periodic "
           "\u2124\u2082 lattice gauge ladder with no external measurement (\u03b3 = 0). It compares the gapped, critical and "
           "ordered regimes of the ladder with a critical XX chain, using full finite Hilbert spaces: no Monte Carlo "
           "sampling and no truncation. The main ring is L = 14, J = 1; L = 8, 10, 12 and 16 are also computed.")

    p.head("What the calculation shows (L = 14, J = 1, \u03b3 = 0)")
    cols = [LM, LM + 190, LM + 270, LM + 345, LM + 415]
    rows = [
        ("\u2124\u2082, g/J = 1 (critical)", "0.112", "0", "0.068", "0.919"),
        ("\u2124\u2082, g/J = 1.5 (gapped)", "1.001", "0.405", "0.484", "1.741"),
        ("\u2124\u2082, g/J = 2 (gapped)", "2.000", "0.693", "0.788", "2.235"),
        ("\u2124\u2082, g/J = 3 (gapped)", "4.000", "1.099", "1.187", "2.870"),
        ("XX chain (gapless)", "0.451", "0", "0.128", "0.288"),
    ]
    p.table(cols, ["model", "\u0394\u2080", "\u03be\u207b\u00b9\u221e", "m_MI", "m_MI, local"], rows, size=8.2)
    p.y -= 10
    p.para("m_MI is the fitted slope of \u2212\u00bd log I(d) over d = 2\u20135 (d = 2\u20134 for local algebras). Gapped \u2124\u2082 data decay "
           "approximately exponentially. Critical \u2124\u2082 and XX data fit power laws in the chord distance far better; their "
           "exponential fits are only short-window slopes, and their finite-size gaps close as L grows. The XX chain has a "
           "global U(1) symmetry; it is not a U(1) gauge theory.", size=8.5, leading=10.8)

    p.head("The diagnostic")
    p.para("Drop the external detector. Fix two gauge-invariant algebras on separated regions and ask how much each "
           "knows about the other: I(A:B) = S(\u03c1_AB \u2016 \u03c1_A \u2297 \u03c1_B). Wolf, Verstraete, Hastings and Cirac (2008) bound "
           "every connected correlator from below through I(A:B). At \u03b3 = 0 the vacuum mutual information distinguishes "
           "the gapped and critical regimes. In the gapped regime it decays approximately as the square of the leading "
           "correlator, and its spatial decay rate approaches the inverse spatial correlation length.",
           size=8.5, leading=10.8)

    p.head("Two traps")
    p.para("1. Space is not Euclidean time. On this non-relativistic lattice, spatial decay tracks \u03be\u207b\u00b9 = log(g/J), not "
           "\u0394\u2080. The fitted rates still sit 8\u201320% above \u03be\u207b\u00b9 because of prefactors and finite size. Euclidean-time decay "
           "of the zero-momentum dual-spin correlator recovers \u0394\u2080 to at least seven significant digits for g/J \u2265 1. "
           "The two coincide only in a Lorentz-invariant continuum with unit velocity.", size=8.5, leading=10.8)
    p.para("2. Name your algebra. The dual-spin algebra includes extended Wilson loops. Strictly local plaquette algebras "
           "couple to pairs of excitations and lose mutual information faster. There is no algebra-free number to quote.",
           size=8.5, leading=10.8)

    p.head("Verification")
    p.para("./run.sh recomputes the results and exits nonzero unless all 1,970 recorded WVHC checks pass, every "
           "link-versus-dual residual is below 10\u207b\u00b9\u00b2, the analytic-spectrum and Euclidean-time checks pass, and the "
           "output agrees with reference_results.json. CI runs the same checks in Python and in Docker; both passed on "
           "the v0.1.0 commit 7a43023.", size=8.5, leading=10.8)
    p.y -= 2
    p.code(["./run.sh            # Python 3.12+, pinned requirements.txt",
            "./run.sh --docker   # build, run, verify in the container",
            "./run.sh --check-only"])

    p.head("Scope")
    p.para("A finite 1+1-dimensional discrete \u2124\u2082 lattice gauge ladder whose primary Hamiltonian has electric terms only "
           "on the rungs. It is not four-dimensional SU(3) Yang\u2013Mills and proves nothing about the Jaffe\u2013Witten existence "
           "and mass-gap problem. These calculations do not show that observation or information creates a mass gap. "
           "See the CDPS one-pager for that story.", size=8.5, leading=10.8)
    p.footer("README.md  |  ONE_PAGER.md  |  summary.md  |  github.com/HeywoodGeblomi/z2-gauge-mi-probe", "MIT License")
    p.save()
    return out


def cdps_page():
    out = ROOT / "z2-gauge-mi-probe-cdps-one-pager-v0.1.1.pdf"
    p = Page(out, "z2-gauge-mi-probe v0.1.1 CDPS: the observer-creates-the-gap hypothesis failed")
    p.header(
        "CDPS EDITION  /  Z2-GAUGE-MI-PROBE  /  v0.1.1  /  CLAIM VS DECLARATION",
        "THE HYPOTHESIS FAILED",
        "An observer creates the mass gap? No: the gap was already there at \u03b3 = 0.",
        "Heywood Geblomi  |  January 1, 2027  |  v0.1.1  |  CDPS one-pager",
    )
    p.y -= 16
    stat_cards(p, [
        ("FAILED", "observer-creates-the-gap:", "a clean negative result", BAD),
        ("4.7755", "\u0394\u2080 of the 3\u00d73 \u2124\u2082 torus,", "already present at \u03b3 = 0", ACC),
        ("~0.31 \u0394\u2080", "peak monitoring relaxation gap", "(2\u00d72 torus); it slid with \u03b3", BAD),
    ])
    p.para("The hypothesis under test: that observation, or the information an observer gains, creates the mass gap. "
           "It did not survive. The repo's own one-pager puts it plainly: \"We tried to prove an observer creates the "
           "mass gap. The vacuum told us to get out of the way.\" The value of this release is that negative result, "
           "recorded with the numbers that killed it, plus the observer-free diagnostic that replaced the question.")

    p.head("What died")
    p.para("On November 25, external monitoring of a 3\u00d73 \u2124\u2082 torus failed both locked criteria. That torus has electric "
           "terms on every link, at h = 1; its lowest excitation was a torelon, and the plaquette channel started at "
           "7.096. The Hamiltonian gap \u0394\u2080 = 4.7755 was already there at monitoring rate \u03b3 = 0. Monitoring (\u03b3 > 0) "
           "produced only a Liouvillian relaxation gap: zero at \u03b3 = 0, peaking at about 0.31 \u0394\u2080 on the 2\u00d72 torus, and "
           "decreasing under stronger monitoring. It slid with \u03b3 and never locked onto \u0394\u2080.",
           size=8.5, leading=10.8)

    p.head("Claim versus declaration")
    cols = [LM, LM + 270, LM + 440]
    rows = [
        ("Monitoring creates or sets the mass gap", "no: failed", "ONE_PAGER.md, summary.md"),
        ("The gap exists without measurement (\u03b3 = 0)", "yes: \u0394\u2080 = 4.7755 on the torus", "summary.md"),
        ("Monitoring relaxation rate locks onto \u0394\u2080", "no: it slides with \u03b3", "summary.md"),
        ("Vacuum MI distinguishes gapped from critical", "yes, at \u03b3 = 0", "summary.md"),
        ("Spatial MI decay rate equals the energy gap", "no: it tracks \u03be\u207b\u00b9", "ONE_PAGER.md"),
        ("Information causes the gap", "not shown", "README.md"),
        ("Anything about 4D SU(3) Yang\u2013Mills", "out of scope", "README.md"),
    ]
    p.table(cols, ["statement", "status", "record"], rows, size=8.2,
            colorize=lambda r, i, v: GOOD if v.startswith("yes") else (BAD if v.startswith("no") else None))

    p.head("What survived")
    p.para("A better question survived. With no external detector, the mutual information between gauge-invariant "
           "algebras of the stationary vacuum distinguishes gapped from gapless regimes. This later calculation applies "
           "no monitoring. It avoids the external-measurement problem, but it does not reverse the earlier conclusion: "
           "the gap is already present without measurement. The same dynamics produces the gap and the decay of "
           "information; the calculation establishes no causal arrow from one to the other.",
           size=8.5, leading=10.8)

    p.head("The tension, stated plainly")
    p.para("A mutual-information probe can look like evidence for an observer story, because mutual information can be "
           "read as regions \"observing\" one another. The repo refuses that step: that reading is a philosophical "
           "interpretation, not an additional prediction. Nothing here establishes a causal direction from information "
           "to the mass gap, or a threshold at which observation creates it.", size=8.5, leading=10.8)

    p.head("Honest scope")
    p.para("The November 25 torus and this ladder are different systems: the ladder is a finite 1+1-dimensional "
           "\u2124\u2082 model with electric terms only on the rungs, and the November 25 numbers are quoted from summary.md. "
           "The extracted spatial rate depends on the chosen algebra. None of this is evidence for or against the "
           "four-dimensional Yang\u2013Mills existence and mass-gap problem. A failed hypothesis, cleanly recorded, is the "
           "result.", size=8.5, leading=10.8)
    p.footer("ONE_PAGER.md  |  summary.md  |  README.md  |  github.com/HeywoodGeblomi/z2-gauge-mi-probe", "MIT License")
    p.save()
    return out


def to_png(pdf):
    if not shutil.which("pdftoppm"):
        raise SystemExit("pdftoppm (poppler-utils) is required for the 300 DPI PNG")
    stem = pdf.parent / pdf.name[:-len(".pdf")]
    subprocess.run(["pdftoppm", "-png", "-r", "300", "-singlefile", str(pdf), str(stem)], check=True)
    png = pdf.parent / (stem.name + ".png")
    try:
        from PIL import Image
        im = Image.open(png)
        im.save(png, dpi=(300, 300))
    except ImportError:
        pass
    print("wrote", png)


if __name__ == "__main__":
    for pdf in (main_page(), cdps_page()):
        to_png(pdf)
