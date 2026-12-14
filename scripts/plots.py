# Embedded Arimo font copyright 2020 The Arimo Project Authors. SIL Open Font License 1.1.


import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "outputs" / "results.xlsx"

INK, MUTE, LINE, GRID, GREY = "#1F2A37", "#5B6673", "#334052", "#E4E8EC", "#C6CCD3"
EXCLUSIVE = "#D1495B"
GROUPS = [
    ("Bacteria", "#0072B2"),
    ("Archaea", "#E69F00"),
    ("Viridiplantae", "#56B4E9"),
    ("Protists", "#CC79A7"),
    ("Fungi", "#009E73"),
    ("Animalia", "#D55E00"),
]
ORDER = [
    ("Actinomycetota", 0),
    ("Bacillota", 0),
    ("Pseudomonadota", 0),
    ("Methanobacteriota", 1),
    ("Thermoproteota", 1),
    ("Chlorophyta", 2),
    ("Streptophyta", 2),
    ("Discosea", 3),
    ("Evosea", 3),
    ("Heterolobosea", 3),
    ("Ascomycota", 4),
    ("Basidiomycota", 4),
    ("Mucoromycota", 4),
    ("Arthropoda", 5),
    ("Mollusca", 5),
    ("Nematoda", 5),
]
VIRIDIS = [
    "#FDE725",
    "#B4DE2C",
    "#6DCD59",
    "#35B779",
    "#1F9E89",
    "#26828E",
    "#31688E",
    "#3E4A89",
    "#482878",
    "#440154",
]
BELOW_SCALE = "#FFF9CF"


def hx(c):
    return tuple(int(c[i : i + 2], 16) for i in (1, 3, 5))


def mix(c, t, a):
    p, q = hx(c), hx(t)
    return "#%02X%02X%02X" % tuple(round(p[i] * (1 - a) + q[i] * a) for i in range(3))


def tint(c, a):
    return mix(c, "#FFFFFF", a)


def shade(c, a):
    return mix(c, "#0B1320", a)


def ecoli(c):
    L = shade(c, 0.28)
    F = tint(c, 0.45)
    H = tint(c, 0.72)
    fl = "".join(
        f'<path d="{d}" fill="none" stroke="{L}" stroke-width="2.5" stroke-linecap="round"></path>'
        for d in [
            "M-52 -8c-14 -10 -20 8 -32 -2s-16 4 -26 -4",
            "M-46 16c-12 8 -18 -6 -30 6s-16 0 -24 10",
            "M50 -10c14 -10 18 8 30 -4s14 4 24 -6",
            "M46 18c12 10 18 -8 30 4s14 -2 22 8",
            "M-14 -22c-6 -14 8 -16 2 -30",
            "M16 22c6 14 -8 16 -2 30",
        ]
    )
    return (
        fl
        + f'<rect x="-56" y="-24" width="112" height="48" rx="24" fill="{F}" stroke="{L}" stroke-width="3.5"></rect><rect x="-44" y="-17" width="60" height="9" rx="4.5" fill="{H}"></rect><path d="M-30 6c8 -10 14 8 24 -2s14 8 24 -2s12 6 18 0" fill="none" stroke="{L}" stroke-width="3" stroke-linecap="round"></path>'
    )


def sulfolobus(c):
    L = shade(c, 0.3)
    F = tint(c, 0.35)
    H = tint(c, 0.68)
    pts = []
    for i in range(0, 360, 4):
        a = math.radians(i)
        r = 44 + 7 * math.sin(3 * a + 0.6) + 4 * math.sin(5 * a)
        pts.append((r * math.cos(a), r * math.sin(a)))
    d = "M" + "L".join(f"{x:.1f} {y:.1f}" for x, y in pts) + "Z"
    pil = "".join(
        f'<path d="M{50 * math.cos(math.radians(a)):.1f} {50 * math.sin(math.radians(a)):.1f}q{14 * math.cos(math.radians(a + 25)):.1f} {14 * math.sin(math.radians(a + 25)):.1f} {24 * math.cos(math.radians(a)):.1f} {24 * math.sin(math.radians(a)):.1f}" fill="none" stroke="{L}" stroke-width="2.5" stroke-linecap="round"></path>'
        for a in range(10, 360, 50)
    )
    return (
        pil
        + f'<path d="{d}" fill="{F}" stroke="{L}" stroke-width="3.5" stroke-linejoin="round"></path><ellipse cx="-14" cy="-16" rx="15" ry="9" fill="{H}" transform="rotate(-30 -14 -16)"></ellipse><circle cx="8" cy="10" r="9" fill="none" stroke="{L}" stroke-width="2.5" opacity=".7"></circle>'
    )


def ginkgo(c):
    L = shade(c, 0.34)
    F = tint(c, 0.25)
    H = tint(c, 0.6)
    v = "".join(
        f'<path d="M0 34Q{a * 0.45:.0f} {-8} {a} {-48 + abs(a) * 0.42:.0f}" fill="none" stroke="{L}" stroke-width="1.8" opacity=".65"></path>'
        for a in (-52, -38, -24, -11, 11, 24, 38, 52)
    )
    return f'<path d="M0 34C-8 56 -6 76 4 92" fill="none" stroke="{L}" stroke-width="4.5" stroke-linecap="round"></path><path d="M0 36C-30 26 -70 0 -68 -26C-66 -46 -38 -58 -16 -56C-8 -55 -4 -46 0 -28C4 -46 8 -55 16 -56C38 -58 66 -46 68 -26C70 0 30 26 0 36Z" fill="{F}" stroke="{L}" stroke-width="3.5" stroke-linejoin="round"></path>{v}<path d="M-52 -30C-46 -44 -30 -48 -20 -46C-34 -42 -44 -34 -48 -20Z" fill="{H}" opacity=".8"></path>'


def amoeba(c):
    L = shade(c, 0.3)
    F = tint(c, 0.38)
    H = tint(c, 0.7)
    return f'<path d="M-58 -6C-70 -30 -44 -40 -30 -34C-22 -56 8 -60 16 -42C34 -56 62 -38 54 -16C74 -8 70 22 48 24C50 46 18 54 6 38C-10 58 -44 48 -40 26C-58 28 -68 8 -58 -6Z" fill="{F}" stroke="{L}" stroke-width="3.5" stroke-linejoin="round"></path><circle cx="6" cy="-2" r="16" fill="{tint(c, 0.15)}" stroke="{L}" stroke-width="3"></circle><circle cx="10" cy="-4" r="5" fill="{L}"></circle><circle cx="-30" cy="10" r="7" fill="{H}" stroke="{L}" stroke-width="2"></circle><circle cx="34" cy="16" r="5" fill="{H}" stroke="{L}" stroke-width="2"></circle>'


def amanita(c):
    L = shade(c, 0.32)
    F = tint(c, 0.22)
    H = tint(c, 0.82)
    St = tint(c, 0.7)
    s = ""
    s += f'<path d="M-15 -6C-13 30 -18 60 -24 82C-10 94 12 94 26 82C18 60 13 30 15 -6Z" fill="{St}" stroke="{L}" stroke-width="3.5" stroke-linejoin="round"></path>'
    s += f'<path d="M-26 84C-12 74 14 74 28 84C26 96 -24 96 -26 84Z" fill="{tint(c, 0.5)}" stroke="{L}" stroke-width="3"></path>'
    s += f'<path d="M-18 20C-8 30 8 30 18 20C20 28 -20 28 -18 20Z" fill="{H}" stroke="{L}" stroke-width="2.5"></path>'
    s += f'<path d="M-78 -4C-78 -56 -38 -78 0 -78C38 -78 78 -56 78 -4C50 6 -50 6 -78 -4Z" fill="{F}" stroke="{L}" stroke-width="3.5" stroke-linejoin="round"></path>'
    for x, y, r in [
        (-44, -36, 8),
        (-14, -58, 9),
        (20, -52, 7),
        (48, -30, 8),
        (-22, -22, 7),
        (14, -18, 9),
        (-58, -14, 5),
        (60, -10, 5),
    ]:
        s += f'<ellipse cx="{x}" cy="{y}" rx="{r}" ry="{r * 0.75:.1f}" fill="{H}" stroke="{L}" stroke-width="2"></ellipse>'
    return s


def collembola(c):
    L = shade(c, 0.32)
    F = tint(c, 0.3)
    H = tint(c, 0.66)
    s = ""
    for d in ["M-38 8c-6 12 -14 16 -22 18", "M-20 12c-2 12 -8 18 -14 22", "M-2 14c2 12 0 18 -4 24"]:
        s += f'<path d="{d}" fill="none" stroke="{L}" stroke-width="3.5" stroke-linecap="round"></path>'
    s += f'<path d="M-66 -14c-14 -14 -26 -18 -40 -16M-64 -18c-8 -16 -18 -22 -30 -24" fill="none" stroke="{L}" stroke-width="3" stroke-linecap="round"></path>'
    s += f'<path d="M58 8C74 14 86 26 96 22M56 14C70 22 80 34 88 34" fill="none" stroke="{L}" stroke-width="3" stroke-linecap="round"></path>'
    s += f'<path d="M-84 -2C-84 -20 -66 -26 -52 -22C-20 -30 30 -28 58 -10C70 -2 68 12 56 16C20 22 -30 22 -54 16C-70 18 -84 12 -84 -2Z" fill="{F}" stroke="{L}" stroke-width="3.5" stroke-linejoin="round"></path>'
    for x in (-50, -30, -10, 10, 30, 46):
        s += f'<path d="M{x} -25C{x + 5} -8 {x + 5} 8 {x} 19" fill="none" stroke="{L}" stroke-width="2" opacity=".6"></path>'
    s += f'<circle cx="-68" cy="-8" r="4.5" fill="{L}"></circle><path d="M-40 -18C-10 -24 20 -22 42 -12" fill="none" stroke="{H}" stroke-width="5" stroke-linecap="round"></path>'
    return s


class Canvas:
    def __init__(self, width, height):
        self.w, self.h, self.out, self.defs = width, height, [], []
        self.add(f'<rect width="{width}" height="{height}" fill="#FFFFFF"></rect>')

    def add(self, s):
        self.out.append(s)

    def text(self, x, y, s, size=22, fill=INK, weight=400, anchor="start", extra=""):
        self.add(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
            f'text-anchor="{anchor}" {extra}>{s}</text>'
        )

    def rect(self, x, y, w, h, fill, rx=0, extra=""):
        self.add(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" fill="{fill}" {extra}></rect>'
        )

    def line(self, d, stroke=LINE, width=2.5, extra=""):
        self.add(f'<path d="{d}" fill="none" stroke="{stroke}" stroke-width="{width}" {extra}></path>')

    def icon(self, x, y, scale, body):
        self.add(f'<g transform="translate({x:.1f} {y:.1f}) scale({scale})">{body}</g>')

    def panel(self, x, y, letter, title):
        self.add(f'<text x="{x}" y="{y}" font-size="36" font-weight="700" fill="{INK}">{letter}</text>')
        self.text(x + 46, y, title, 26, INK, 700)

    def svg(self, label):
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" width="{self.w}" height="{self.h}" '
            f'font-family="Arimo, Arial, Helvetica, sans-serif" role="img" aria-label="{label}">'
            f"<defs>{''.join(self.defs)}</defs>{''.join(self.out)}</svg>"
        )


def sharing_colour(v, lo=0.15):
    """Reversed viridis from lo to 100 % (Fig 2a: lo = 0), fading to pale yellow below lo."""
    if v < lo:
        return mix(BELOW_SCALE, VIRIDIS[0], v / lo)
    t = min(1, (v - lo) / (1 - lo)) * (len(VIRIDIS) - 1)
    i = min(int(t), len(VIRIDIS) - 2)
    return mix(VIRIDIS[i], VIRIDIS[i + 1], t - i)


def number(item, key):
    """A value from the numbers sheet of results.xlsx, the one place quoted numbers come from."""
    n = pd.read_excel(RESULTS, sheet_name="numbers")
    return float(n.loc[(n.item_id == item) & (n.key == key), "value"].iloc[0])


GROUP_OF = {p: GROUPS[g][0] for p, g in ORDER}
COLOUR_OF = {p: GROUPS[g][1] for p, g in ORDER}
ICONS = {
    "Bacteria": (ecoli, 0.4),
    "Archaea": (sulfolobus, 0.42),
    "Viridiplantae": (ginkgo, 0.36),
    "Protists": (amoeba, 0.44),
    "Fungi": (amanita, 0.36),
    "Animalia": (collembola, 0.4),
}


def fmt(n):
    return f"{int(round(n)):,}"


def viridis_bar(C, x, y, w, lo, hi, ticks, gid, scale_lo=0.15):
    """Horizontal colour key for sharing_colour, from lo to hi (fractions)."""
    stops = "".join(
        f'<stop offset="{k / 20:.2f}" stop-color="{sharing_colour(lo + (hi - lo) * k / 20, scale_lo)}"></stop>'
        for k in range(21)
    )
    C.defs.append(f'<linearGradient id="{gid}" x1="0" y1="0" x2="1" y2="0">{stops}</linearGradient>')
    C.rect(x, y, w, 22, f"url(#{gid})", 4)
    for t in ticks:
        xx = x + (t / 100 - lo) / (hi - lo) * w
        C.line(f"M{xx:.1f} {y + 22}v7")
        C.text(xx, y + 52, t, 21, INK, 400, "middle")


def sharing_and_enrichment():
    """Fig 2: pairwise sharing, signal share of enriched features, and enriched features per phylum."""
    pairs = pd.read_excel(RESULTS, sheet_name="share-heatmap-pos")
    share = {}
    for r in pairs.itertuples():
        share[(r.phylum_1, r.phylum_2)] = share[(r.phylum_2, r.phylum_1)] = 100 * r.frac_of_smaller
    excl = pd.read_excel(RESULTS, sheet_name="share-exclusivity-by-filter")
    tiers = pd.read_excel(RESULTS, sheet_name="share-biomarker-tiers-pos").set_index("phylum")
    phyla = [p for p, _ in ORDER]
    hi = max(share, key=share.get)
    lo = min(share, key=share.get)
    cross = ("Thermoproteota", "Streptophyta")
    assert round(share[hi], 1) == number("share-heatmap-pos", "max_pair_pct")
    assert round(share[lo], 1) == number("share-heatmap-pos", "min_pair_pct")
    assert round(share[cross], 1) == number("share-heatmap-pos", "Thermoproteota_in_Streptophyta_pct")
    assert len(excl) == number("share-exclusivity-by-filter", "n_features")
    assert int(excl.exclusive.sum()) == number("share-exclusivity-by-filter", "n_exclusive")
    assert int(tiers.Total.sum()) == number("share-biomarker-tiers-pos", "total")

    C = Canvas(1800, 1170)

    C.panel(30, 56, "a", "Lipids shared between phyla")
    x0, y0, pitch, cell = 40, 110, 52, 47
    for i, p in enumerate(phyla):
        y = y0 + i * pitch
        for j in range(i):
            q = phyla[j]
            v = share[(p, q)]
            C.rect(x0 + j * pitch, y, cell, cell, sharing_colour(v / 100, 0), 6)
            if {p, q} in ({*hi}, {*lo}, {*cross}):
                C.text(
                    x0 + j * pitch + cell / 2,
                    y + cell / 2 + 9,
                    f"{v:.0f}",
                    25,
                    "#FFFFFF" if v > 55 else INK,
                    700,
                    "middle",
                )
        cx = x0 + i * pitch
        C.rect(cx + 5, y + 5, cell - 10, cell - 10, COLOUR_OF[p], 6)
        C.text(cx + cell + 8, y + cell / 2 + 8, p, 23)
    C.text(560, 136, "Shared features", 22, INK, 700)
    C.text(560, 164, "% of the phylum with fewer features", 21, MUTE)
    viridis_bar(C, 560, 182, 320, 0, 1.0, (0, 20, 40, 60, 80, 100), "vir2a", 0)

    C.panel(1000, 56, "c", "Enriched features are rarely exclusive")
    b0, b1, btop, bbot = 1110, 1740, 140, 400
    edges = list(range(25, 101, 5))
    shared = excl[~excl.exclusive.astype(bool)].signal_share * 100
    counts = [int(((shared >= a) & ((shared < a + 5) | (a == 95))).sum()) for a in edges[:-1]]
    assert sum(counts) == len(shared), "every non-exclusive feature falls in a bin"
    n_ex = int(excl.exclusive.sum())
    step = 1000 if max(counts) > 2000 else 400
    ymax = step * math.ceil(max(counts + [n_ex]) / step)
    bx = lambda v: b0 + (v - 25) / 80 * (b1 - b0)
    by = lambda n: bbot - n / ymax * (bbot - btop)
    for t in range(0, ymax + 1, step):
        if t:
            C.line(f"M{b0} {by(t):.1f}H{b1}", GRID, 1.5)
        C.text(b0 - 12, by(t) + 8, fmt(t), 21, INK, 400, "end")
    for a, n in zip(edges[:-1], counts):
        C.rect(bx(a) + 2, by(n), bx(a + 5) - bx(a) - 4, bbot - by(n), "#2F5F8A")
    C.rect(bx(100) + 2, by(n_ex), bx(105) - bx(100) - 4, bbot - by(n_ex), EXCLUSIVE)
    med = 100 * excl.signal_share.median()
    C.line(f"M{bx(med):.1f} {btop - 20}V{bbot}", INK, 2.5, 'stroke-dasharray="6 5"')
    C.text(bx(med) - 10, btop - 4, f"Median {med:.0f}%", 22, INK, 700, "end")
    C.line(f"M{bx(102.5):.1f} {btop - 4}V{by(n_ex) - 6}", EXCLUSIVE, 2.5)
    C.text(bx(102.5), btop - 52, "Exclusive", 22, EXCLUSIVE, 700, "middle")
    C.text(bx(102.5), btop - 26, f"{n_ex} of {fmt(len(excl))}", 22, EXCLUSIVE, 700, "middle")
    C.line(f"M{b0} {bbot}H{bx(105):.1f}")
    for t in (30, 40, 50, 60, 70, 80, 90, 100):
        C.line(f"M{bx(t + 2.5 if t == 100 else t):.1f} {bbot}v7")
        C.text(
            bx(t + 2.5 if t == 100 else t),
            bbot + 32,
            t,
            21,
            EXCLUSIVE if t == 100 else INK,
            700 if t == 100 else 400,
            "middle",
        )
    C.text((b0 + b1) / 2, bbot + 66, "Share of signal in the enriched phylum (%)", 22, MUTE, 400, "middle")
    C.text(
        b0 - 78,
        (btop + bbot) / 2,
        "Enriched features",
        22,
        MUTE,
        400,
        "middle",
        f'transform="rotate(-90 {b0 - 78} {(btop + bbot) / 2})"',
    )

    C.panel(1000, 505, "b", "Features enriched in each phylum")
    c0, cw = 1340, 340
    cmax = max(1100, int(tiers.Total.max()))
    cx = lambda n: c0 + min(n, cmax) / cmax * cw
    y, ystart = 545, 545
    for gi, (g, colour) in enumerate(GROUPS):
        members = [p for p, k in ORDER if k == gi]
        fn, sc = ICONS[g]
        C.icon(1060, y + len(members) * 16 - 2, sc * 0.8, fn(colour))
        for p in members:
            tot, ann = int(tiers.loc[p, "Total"]), int(tiers.loc[p, "Annotated (any tier)"])
            C.text(c0 - 12, y + 23, p, 22, INK, 400, "end")
            C.rect(c0, y + 5, cx(tot) - c0, 24, tint(colour, 0.6))
            C.rect(c0, y + 5, (cx(tot) - c0) * ann / tot, 24, colour)
            if tot > cmax:
                C.line(f"M{cx(tot) - 30:.1f} {y + 33}l10 -32M{cx(tot) - 20:.1f} {y + 33}l10 -32", "#FFFFFF", 4)
            C.text(cx(tot) + 10, y + 25, fmt(tot), 21)
            y += 32
        y += 12
    C.line(f"M{c0} {ystart}V{y - 8}")
    C.rect(c0, y + 10, 26, 22, "#4A5563", 4)
    C.text(c0 + 36, y + 28, "Annotated", 21)
    C.rect(c0 + 190, y + 10, 26, 22, "#C9CED6", 4)
    C.text(c0 + 226, y + 28, "Not annotated", 21)
    return (
        C.svg(
            "Pairwise sharing of lipid features, signal share of enriched features, and enriched features per phylum."
        ),
        C.w,
        C.h,
    )


def lipid_chemistry():

    import base64, html
    from collections import defaultdict

    sheets = {}

    def rd(name):
        if name not in sheets:
            d = pd.read_excel(RESULTS, sheet_name=name)
            sheets[name] = [
                {
                    k: (
                        ""
                        if pd.isna(v)
                        else str(int(v))
                        if isinstance(v, float) and float(v).is_integer() and k in INTCOLS
                        else str(v)
                    )
                    for k, v in r.items()
                }
                for r in d.to_dict("records")
            ]
        return sheets[name]

    INTCOLS = {"n", "annotated", "rank", "units", "confirmed", "units_confirmed"}
    COL = dict(
        Bacteria="#0072B2",
        Archaea="#E69F00",
        Viridiplantae="#56B4E9",
        Protists="#CC79A7",
        Fungi="#009E73",
        Animalia="#D55E00",
    )
    TINT = dict(
        Bacteria="#EAF2F9",
        Viridiplantae="#EFF8FE",
        Protists="#FBF3F7",
        Fungi="#EAF6F2",
        Animalia="#FDF2EA",
        Archaea="#FDF6E6",
    )
    BAND = dict(
        Bacteria="#CBE0EF", Viridiplantae="#D9EEFB", Protists="#F3DFEA", Fungi="#C9E9DF", Animalia="#F9DCC6"
    )
    NAME = dict(
        Bacteria="Bacteria",
        Archaea="Archaea",
        Viridiplantae="Viridiplantae",
        Protists="Protists",
        Fungi="Fungi",
        Animalia="Animalia",
    )
    GR = {
        "Actinomycetota": "Bacteria",
        "Bacillota": "Bacteria",
        "Pseudomonadota": "Bacteria",
        "Methanobacteriota": "Archaea",
        "Thermoproteota": "Archaea",
        "Chlorophyta": "Viridiplantae",
        "Streptophyta": "Viridiplantae",
        "Discosea": "Protists",
        "Evosea": "Protists",
        "Heterolobosea": "Protists",
        "Ascomycota": "Fungi",
        "Basidiomycota": "Fungi",
        "Mucoromycota": "Fungi",
        "Arthropoda": "Animalia",
        "Mollusca": "Animalia",
        "Nematoda": "Animalia",
    }
    ORDER = list(GR)
    INK, MUTE, LINE, CARD = "#1B2A3A", "#5F6B78", "#D5DBE1", "#F4F6F8"
    MONO, SAT, BOTH = "#3F4788", "#6CCE59", "#26828E"
    o = []

    def T(x, y, s, size=14, fill=INK, anchor="start", w=400, rot=None, style=""):
        t = f' transform="rotate({rot} {x} {y})"' if rot else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{anchor}" font-weight="{w}"{t} style="{style}">{s if "<tspan" in s else html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, fill, r=4, extra=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{h:.1f}" rx="{min(r, max(w, 0) / 2):.1f}" fill="{fill}" {extra}/>'
        )

    def circ(x, y, r, fill, extra=""):
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.2f}" fill="{fill}" {extra}/>')

    def line(x1, y1, x2, y2, c=LINE, w=1, extra=""):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" {extra}/>'
        )

    ICON = {}
    for g in COL:
        b = (ROOT / "assets" / f"group_{g}.png").read_bytes()
        ICON[g] = (base64.b64encode(b).decode(), int.from_bytes(b[16:20], "big"), int.from_bytes(b[20:24], "big"))

    def icon(g, cx, cy, box):
        d, w, h = ICON[g]
        k = min(box / w, box * 0.82 / h)
        o.append(
            f'<image x="{cx - w * k / 2:.1f}" y="{cy - h * k / 2:.1f}" width="{w * k:.1f}" height="{h * k:.1f}" href="data:image/png;base64,{d}"/>'
        )

    def head(x, y, tag, title, sub=""):
        T(x, y, tag, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        if sub:
            T(x + 30, y + 19, sub, 13, MUTE)

    def chain(x, y, n, db, c, step=5.2, amp=3.4, w=2.4):
        """Zigzag acyl chain with n carbons; double bonds as a second line. Schematic: positions are not known."""
        P = [(x + i * step, y + (amp if i % 2 else -amp)) for i in range(n)]
        o.append(
            f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in P)}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" stroke-linecap="round"/>'
        )
        at = {1: [8], 2: [8, 11], 3: [8, 11, 14], 4: [4, 7, 10, 13]}.get(db, [])
        for i in at:
            (a, b), (d, e) = P[i], P[i + 1]
            q = math.hypot(d - a, e - b)
            u, v = -(e - b) / q * w * 1.75, (d - a) / q * w * 1.75
            line(a + u, b + v, d + u, e + v, c, w * 0.85, 'stroke-linecap="round"')
        return P[-1][0]

    def pict(kind, x, y):
        """Small line drawings of lipid types in the manner of the reference."""
        s = f'fill="none" stroke="{INK}" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"'
        z = lambda a, b, n=4: (
            f'<polyline points="{" ".join(f"{a + (2.6 if i % 2 else 0):.1f},{b + i * 3.6:.1f}" for i in range(n))}" {s}/>'
        )
        hexa = lambda a, b, r: (
            f'<polygon points="{" ".join(f"{a + r * math.sin(i * math.pi / 3):.1f},{b - r * math.cos(i * math.pi / 3):.1f}" for i in range(6))}" {s}/>'
        )
        if kind == "sugar":
            o.append(hexa(x, y - 8, 5.2) + z(x - 4.5, y - 1, 5) + z(x + 2, y - 1, 5))
        elif kind == "ring":
            o.append(hexa(x - 5, y - 4, 5.6) + hexa(x + 4.7, y - 4, 5.6) + hexa(x, y + 4.4, 5.6))
        elif kind == "tg":
            o.append(
                f'<line x1="{x - 9}" y1="{y - 9}" x2="{x + 9}" y2="{y - 9}" {s}/>'
                + z(x - 8, y - 6, 5)
                + z(x - 1, y - 6, 5)
                + z(x + 6, y - 6, 5)
            )
        elif kind == "fa":
            o.append(
                f'<circle cx="{x}" cy="{y - 8}" r="3.6" fill="#B9C3CD" stroke="{INK}" stroke-width="1.5"/>'
                + z(x - 1, y - 4, 6)
            )
        elif kind == "arch":
            o.append(f'<circle cx="{x}" cy="{y - 9}" r="4.2" fill="#B9C3CD" stroke="{INK}" stroke-width="1.5"/>')
            for d in (-4.5, 3):
                o.append(z(x + d, y - 4, 5))
                [
                    o.append(
                        f'<line x1="{x + d + (2.6 if d > 0 else 0)}" y1="{y + v}" x2="{x + d + (6 if d > 0 else -3.4)}" y2="{y + v + 1.6}" {s}/>'
                    )
                    for v in (0, 7)
                ]
        else:
            o.append(
                f'<circle cx="{x}" cy="{y - 8}" r="4.4" fill="{"white" if kind == "sph" else "#B9C3CD"}" stroke="{INK}" stroke-width="1.5"/>'
                + z(x - 4.5, y - 3, 5)
                + z(x + 2, y - 3, 5)
            )

    G = rd("chem3-lipid-groups")
    val = {(r["phylum"], r["group_row"]): float(r["pct"]) for r in G}
    ann = {r["phylum"]: r["annotated"] for r in G}
    BL = [
        ("arch", ["Archaeal lipids"]),
        ("sugar", ["Galactolipids", "Sulfolipids", "Betaine lipids"]),
        ("ring", ["Terpenoids", "Sterols", "Quinones"]),
        ("sph", ["Sphingolipids"]),
        ("tg", ["TG", "DG, MG", "Wax esters"]),
        ("fa", ["Free fatty acids", "OAHFA"]),
        ("pl", ["PC, SM and related", "PE", "PG, CL", "PI, PS, PA", "Unresolved phospholipids"]),
    ]
    X0, DX = 276, 56.6
    xs = {p: X0 + i * DX for i, p in enumerate(ORDER)}
    head(20, 32, "a", "Each phylum has its own mix of lipid groups")
    for p in ORDER:
        T(xs[p] - 4, 106, p, 14, rot=-38)
        T(xs[p], 125, f"{int(ann[p]):,}", 13, MUTE, "middle")
    T(240, 125, "Annotated features", 13, MUTE, "end")
    y, RH = 133, 19.4
    rad = lambda v: max(1.72 * math.sqrt(v), 1.8)
    for i, (k, rows) in enumerate(BL):
        h = RH * len(rows) + (12 if len(rows) == 1 else 7)
        if i % 2 == 0:
            rect(16, y, 1168, h, CARD, 7)
        pict(k, 40, y + h / 2)
        for j, r in enumerate(rows):
            yy = y + (6 if len(rows) == 1 else 3.5) + RH * (j + 0.5)
            T(240, yy + 4.8, r, 14, anchor="end")
            for p in ORDER:
                v = val.get((p, r), 0)
                if v <= 0:
                    continue
                if (p, r) == ("Nematoda", "Archaeal lipids"):
                    continue
                circ(xs[p], yy, rad(v), COL[GR[p]])
                if v >= 30:
                    T(xs[p], yy + 4.5, f"{v:.0f}", 12.5, "white", "middle", 700)
        y += h + 1
    y += 5
    for g in COL:
        m = [xs[p] for p in ORDER if GR[p] == g]
        rect(m[0] - 25, y, m[-1] - m[0] + 50, 5, COL[g], 2.5)
        sh = 1 if g == "Viridiplantae" else 0
        icon(g, sum(m) / len(m) - 30 - sh, y + 28, 40 if g == "Viridiplantae" else 46)
        T(
            sum(m) / len(m) - 2 - sh,
            y + 33,
            NAME[g],
            13.5,
            COL[g] if g not in ("Archaea", "Viridiplantae") else INK,
            w=700,
        )
    T(20, y + 20, "Share of", 13)
    T(20, y + 35, "annotated", 13)
    for v, x in ((1, 98), (10, 124), (25, 157), (50, 196)):
        circ(x, y + 17, rad(v), "#8793A0")
        T(x, y + 47, f"{v}%", 12.5, anchor="middle")
    y += 78

    head(20, y, "b", "Chain length and double bonds set phyla apart")
    T(452, y, "Fatty acid chains of membrane lipids", 13, MUTE)
    y += 13
    C = defaultdict(dict)
    for r in rd("chem3-chain-profiles"):
        if (r["weight"], r["fill"], r["prey_type"]) == ("signal", "own", "without") and r[
            "phylum"
        ] != "Heterolobosea":
            C[r["phylum"]][tuple(map(int, r["chain"].split(":")))] = float(r["pct"])
    U = defaultdict(int)
    for r in rd("chem3-bacterial-type-units"):
        U[r["phylum"]] += 1
    phyla = [p for p in ORDER if p in C]
    chains = sorted({q for p in phyla for q, v in C[p].items() if v >= 4})
    left, top = 215, y + 52
    width = 950 / len(chains)
    for j, (carbons, db) in enumerate(chains):
        T(left + (j + 0.5) * width, top - 6, f"{carbons}:{db}", 14, INK, "start", rot=-60)
    for i, p in enumerate(phyla):
        yy = top + i * 24
        T(left - 20, yy + 17, f"{p} ({U[p]})", 15, INK, "end")
        rect(left - 14, yy, 9, 22, COL[GR[p]], 2)
        peak = max(C[p], key=C[p].get)
        for j, q in enumerate(chains):
            x = left + j * width
            v = C[p].get(q, 0)
            fill = sharing_colour(min(1, v / 60), 0) if v >= 1 else "#eff2f5"
            rect(x, yy, width - 2, 22, fill, 2, f'stroke="{INK}" stroke-width="2"' if q == peak else "")
            if v >= 10:
                T(x + width / 2, yy + 17, f"{v:.0f}", 15, "white" if v >= 30 else INK, "middle", 700)
    y = top + len(phyla) * 24 + 18
    for j in range(60):
        rect(left + 5 * j, y, 5.1, 10, sharing_colour((j + 1) / 60, 0), 0)
    for v in (1, 20, 40, 60):
        T(left + 5 * v, y + 26, str(v), 13, INK, "middle")
    T(left + 330, y + 10, "Chain signal (%)    Grey <1%    Outline: most abundant chain", 14, MUTE)
    y += 68

    head(
        20, y, "c", "Some protists and nematodes carry bacterial-type lipids", "Share of membrane lipid signal (%)"
    )
    S = defaultdict(list)
    for r in rd("chem3-bacterial-type-split"):
        S[r["phylum"]].append(
            (r["unit"], float(r["c17_c19_monoene"]), float(r["both"]), float(r["odd_saturated"]))
        )
    ref = [u for u in S["Pseudomonadota"] if u[0].startswith("LHKa") or "ECOLI" in u[0]]
    fn = [u for p in GR if GR[p] == "Fungi" for u in S[p]]
    pl = [u for p in GR if GR[p] == "Viridiplantae" for u in S[p]]
    yy = y + 50
    chain(24, yy, 17, 1, MONO, 6, 4, 2.8)
    T(132, yy + 5, "17:1, 19:1", 14, MONO, w=700)
    chain(228, yy, 15, 0, "#4DAE3C", 6, 4, 2.8)
    T(324, yy + 5, "15:0, 17:0, 19:0", 14, "#2F7F22", w=700)
    rect(462, yy - 7, 14, 14, BOTH, 3)
    T(482, yy + 5, "One of each", 14, BOTH, w=700)
    ROWS = [
        ("Bacteria", '<tspan font-style="italic">E. coli, Klebsiella</tspan>', ref),
        ("Bacteria", "Bacillota", S["Bacillota"]),
        ("Bacteria", "Actinomycetota", S["Actinomycetota"]),
        None,
        ("Protists", "Heterolobosea", S["Heterolobosea"]),
        ("Protists", "Evosea", S["Evosea"]),
        ("Protists", "Discosea", S["Discosea"]),
        None,
        ("Animalia", "Nematoda", S["Nematoda"]),
        ("Animalia", "Arthropoda", S["Arthropoda"]),
        ("Animalia", "Mollusca", S["Mollusca"]),
        None,
        ("Fungi", "Ascomycota", S["Ascomycota"]),
        ("Fungi", "Other fungi", S["Basidiomycota"] + S["Mucoromycota"]),
        None,
        ("Viridiplantae", "Viridiplantae", pl),
    ]
    bx, bw = 238, 326
    yy = y + 74
    blk = {}
    y0 = yy
    for r in ROWS:
        if r is None:
            yy += 7
            continue
        g, lab, u = r
        n = len(u)
        m = [sum(a[i] for a in u) / n for i in (1, 2, 3)]
        tot = [sum(a[1:]) for a in u]
        blk.setdefault(g, [yy, yy])
        blk[g][1] = yy + 20
        T(bx - 10, yy + 15, lab + f'<tspan font-style="normal" fill="{MUTE}"> ({n})</tspan>', 14, anchor="end")
        rect(bx, yy + 1.5, bw, 17, "#EEF1F4", 3)
        xx = bx
        for v, c in zip(m, (MONO, BOTH, SAT)):
            w = bw * v / 100
            if w > 0.6:
                rect(xx, yy + 1.5, w - 0.8, 17, c, 2.5)
            xx += w
        q = sum(m)
        lo, hi = bx + bw * min(tot) / 100, bx + bw * max(tot) / 100
        if n > 1 and hi - lo > 4:
            line(lo, yy + 10, hi, yy + 10, INK, 1.3)
            line(lo, yy + 6.5, lo, yy + 13.5, INK, 1.3)
            line(hi, yy + 6.5, hi, yy + 13.5, INK, 1.3)
        T(
            bx + bw + 10 if q > 60.6 else max(hi, xx) + 7,
            yy + 15,
            f"{q:.0f}%" if q >= 1 else "<1%",
            13.5,
            INK,
            w=700,
        )
        yy += 21
    for v in (0, 25, 50, 75, 100):
        T(bx + bw * v / 100, yy + 16, f"{v}", 12.5, MUTE, "middle")
    for g, (a, b) in blk.items():
        rect(20, a + 1, 4.5, b - a - 1, COL[g], 2)
        icon(g, 52, (a + b) / 2, 25 if g == "Viridiplantae" else 40)
    yd2 = yy + 18

    ox = 622
    head(ox, y, "d", "One mass, different molecules", "Main pair of fatty acid chains in each organism group")
    E = defaultdict(list)
    for r in rd("chem3-shared-examples"):
        if int(r["rank"]) <= 2 and int(r["units"]) >= 2:
            E[int(r["rank"])].append(r)
    total = int(number("chem3-shared-examples", "membrane features compared between groups"))
    different = int(number("chem3-shared-examples", "with a different main chain pair"))
    frac = different / total
    T(ox + 12, y + 66, f"Shared membrane features (n = {total})", 15, INK, w=700)
    for start, ratio, label, colour in [(0, frac, "Different", INK), (frac, 1 - frac, "Same", "#526981")]:
        rect(ox + 12 + start * 532, y + 80, ratio * 532 - 2, 36, colour, 3)
        T(
            ox + 12 + (start + ratio / 2) * 532,
            y + 104,
            f"{label} pair   {ratio:.0%} ({round(ratio * total)})",
            15,
            "white",
            "middle",
            700,
        )
    cw = 276
    for i in range(2):
        L = E[i + 1]
        best = {}
        for r in L:
            if r["g"] not in best or float(r["mean_share"]) > float(best[r["g"]]["mean_share"]):
                best[r["g"]] = r
        P = defaultdict(list)
        for g, r in best.items():
            P[r["pair"]].append((g, float(r["signal_share"])))
        t = next(iter(best.values()))
        x, yy, hh = ox + i * (cw + 10), y + 135, yd2 - y - 135
        rect(x, yy, cw, hh, CARD, 8)
        T(x + 13, yy + 21, t["lipid"], 15, w=700)
        T(x + cw - 12, yy + 21, f"m/z {float(t['mz']):.3f}", 12.5, MUTE, "end")
        prs = sorted(P, key=lambda q: -len(P[q]))
        n = len(prs)
        rh = (hh - 30) / max(n, 2)
        for j, q in enumerate(prs):
            a, b = [tuple(map(int, c.split(":"))) for c in q.split("_")]
            cy = yy + 28 + rh * (j + 0.5)
            if j:
                line(x + 13, yy + 30 + rh * j, x + cw - 13, yy + 30 + rh * j, "white", 2)
            k = INK
            circ(x + 21, cy - 5, 6, "#B9C3CD", f'stroke="{INK}" stroke-width="1.4"')
            line(x + 26, cy - 8, x + 32, cy - 13, INK, 1.4)
            line(x + 26, cy - 2, x + 32, cy, INK, 1.4)
            chain(x + 32, cy - 12, a[0], a[1], k, 4.5, 2.6, 2)
            chain(x + 32, cy + 2, b[0], b[1], k, 4.5, 2.6, 2)
            T(x + 32, cy + 24, f"{a[0]}:{a[1]} / {b[0]}:{b[1]}", 13, k, w=700)
            gs = sorted(P[q], key=lambda v: list(COL).index(v[0]))
            m = len(gs)
            sp = 37
            st = x + cw - 24 - sp * (m - 1)
            for v, (g, s) in enumerate(gs):
                icon(g, st + v * sp, cy - 6, 33)
                T(st + v * sp, cy + 23, f"{s:.0f}%", 12.5, INK, "middle")
    H = math.ceil(yd2 + 14)
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 {H}" width="1200" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="1200" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, 1200, H


def evolution():

    import base64, html

    SHEET = {
        "R1_matrix_positive.csv": "evo4-braycurtis-pos",
        "pairs.csv": "evo4-pairs",
        "mantel.csv": "evo4-mantel",
    }

    def rd(f):
        d = pd.read_excel(RESULTS, sheet_name=SHEET[f])
        if f == "R1_matrix_positive.csv":
            d = d.drop(columns=d.columns[0])
        return [{k: str(v) for k, v in r.items()} for r in d.to_dict("records")]

    INK, MUTE, CARD, GRID, OTHER, STEM = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9", "#B4BEC8", "#98A4B0"
    W = 1200
    o = []
    COL = dict(
        Bacteria="#0072B2",
        Archaea="#E69F00",
        Viridiplantae="#56B4E9",
        Protists="#CC79A7",
        Fungi="#009E73",
        Animalia="#D55E00",
    )
    TINT = dict(
        Bacteria="#EAF2F9",
        Viridiplantae="#EFF8FE",
        Protists="#FBF3F7",
        Fungi="#EAF6F2",
        Animalia="#FDF2EA",
        Archaea="#FDF6E6",
    )

    def T(x, y, s, size=14, fill=INK, a="start", w=400, halo=""):
        r = f' stroke="{halo}" stroke-width="5" stroke-linejoin="round" paint-order="stroke"' if halo else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}"{r}>{html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.2f}" y="{y:.1f}" width="{w:.2f}" height="{h:.1f}" rx="{min(r, w / 2, h / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2, e=""):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" {e}/>'
        )

    def circ(x, y, r, f, e=""):
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{f}" {e}/>')

    def path(d, c, w, e=""):
        o.append(
            f'<path d="{d}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" stroke-linecap="round" {e}/>'
        )

    ICON = {}
    for g in COL:
        b_ = (ROOT / "assets" / f"group_{g}.png").read_bytes()
        ICON[g] = (
            base64.b64encode(b_).decode(),
            int.from_bytes(b_[16:20], "big"),
            int.from_bytes(b_[20:24], "big"),
        )

    def icon(g, cx, cy, box):
        d_, w, h = ICON[g]
        k = min(box / w, box * 0.82 / h)
        o.append(
            f'<image x="{cx - w * k / 2:.1f}" y="{cy - h * k / 2:.1f}" width="{w * k:.1f}" height="{h * k:.1f}" href="data:image/png;base64,{d_}"/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        T(x + 30, y + 20, sub, 13.5, MUTE)

    LEFT = (
        ("Viridiplantae", ("Chlorophyta", "Streptophyta")),
        ("Fungi", ("Mucoromycota", "Ascomycota", "Basidiomycota")),
        ("Animalia", ("Arthropoda", "Mollusca", "Nematoda")),
        ("Protists", ("Discosea", "Evosea", "Heterolobosea")),
        ("Archaea", ("Methanobacteriota", "Thermoproteota")),
        ("Bacteria", ("Pseudomonadota", "Actinomycetota", "Bacillota")),
    )
    GRP = {p: g for g, ps in LEFT for p in ps}
    head(
        20,
        34,
        "a",
        "Lipid clusters recover familiar groups",
        "Fungi, Archaea and Bacteria each form one cluster, and all eukaryotes are separate from prokaryotes",
    )
    RH, Y0 = 35, 112
    yl, gy = {}, {}
    y = Y0
    T(74, 92, "Organism groups (schematic)", 14.5, w=700)
    T(424, 92, "Lipidome clustering, positive mode", 14.5, w=700)
    for g, ps in LEFT:
        h = len(ps) * RH + 4
        rect(74, y, 262, h, TINT[g], 9)
        gy[g] = y + h / 2
        big = len(ps) > 2
        icon(g, 122, gy[g] - 9, 42 if big else 34)
        T(122, gy[g] + (28 if big else 24), g, 13, a="middle", w=700)
        for i, p in enumerate(ps):
            yl[p] = y + 2 + RH * (i + 0.5)
            T(326, yl[p] + 5, p, 14, a="end")
        y += h + 7
    yend = y - 7
    eu = [gy[g] for g in ("Viridiplantae", "Animalia", "Fungi", "Protists")]
    me = (eu[0] + eu[-1]) / 2
    ma = (me + gy["Archaea"]) / 2
    for v in eu:
        line(56, v, 74, v, STEM, 2.6)
    path(
        f"M56 {eu[0]:.1f}V{eu[-1]:.1f}M38 {me:.1f}H56M74 {gy['Archaea']:.1f}H38V{me:.1f}M22 {ma:.1f}H38M74 {gy['Bacteria']:.1f}H22V{ma:.1f}",
        STEM,
        2.6,
    )
    M = rd("R1_matrix_positive.csv")
    N = list(M[0])
    D = {(a, b): float(M[i][b]) for i, a in enumerate(N) for b in N}
    nodes = [((p,), 0.0, None) for p in N]
    dist = lambda a, b: sum(D[p, q] for p in a[0] for q in b[0]) / (len(a[0]) * len(b[0]))
    while len(nodes) > 1:
        h, i, j = min((dist(nodes[i], nodes[j]), i, j) for i in range(len(nodes)) for j in range(i))
        a, b = nodes[i], nodes[j]
        nodes = [v for k, v in enumerate(nodes) if k not in (i, j)] + [(a[0] + b[0], h, (a, b))]
    RANK = {p: i for i, p in enumerate(yl)}
    bary = lambda v: min(RANK[p] for p in v[0]) if len(v[0]) > 5 else sum(RANK[p] for p in v[0]) / len(v[0])
    leaves = lambda v: list(v[0]) if v[2] is None else sum((leaves(c) for c in sorted(v[2], key=bary)), [])
    tips = leaves(nodes[0])
    STEP = (yend - Y0) / 16
    yr = {p: Y0 + STEP * (i + 0.5) for i, p in enumerate(tips)}
    TX, TW = 560, 160
    XT = lambda h: TX + TW * max(h - 0.5, 0) / 0.5
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1):
        line(XT(v), Y0, XT(v), yend + 4, "#E7EBEF")
        T(XT(v), yend + 21, f"{v:.1f}", 12.5, MUTE, "middle")
    T(TX + TW / 2, yend + 41, "Bray–Curtis distance", 13.5, MUTE, "middle")
    for p in yl:
        path(
            f"M342 {yl[p]:.1f}C382 {yl[p]:.1f} 378 {yr[p]:.1f} 418 {yr[p]:.1f}", COL[GRP[p]], 2.2, 'opacity=".75"'
        )
        T(TX - 9, yr[p] + 5, p, 14, a="end")

    def tree(v):
        g = {GRP[p] for p in v[0]}
        c = COL[g.pop()] if len(g) == 1 else STEM
        if v[2] is None:
            return yr[v[0][0]], c
        k = [(*tree(u), u[1]) for u in v[2]]
        for yy, cc, h in k:
            line(XT(h), yy, XT(v[1]), yy, cc, 3, 'stroke-linecap="round"')
        line(XT(v[1]), k[0][0], XT(v[1]), k[1][0], c, 3, 'stroke-linecap="round"')
        return (k[0][0] + k[1][0]) / 2, c

    tree(nodes[0])

    P = rd("pairs.csv")
    MT = {r["mode"]: r for r in rd("mantel.csv")}
    bx = 760
    head(
        bx,
        34,
        "b",
        "Lipidomes diverge with evolutionary distance",
        "Each point is a pair of phyla, 120 per ionisation mode",
    )
    Tp, Bt = 122, 318
    PW = 168
    [circ(bx + 38 + 13 * i, 76, 5.2, COL[g]) for i, g in enumerate(("Fungi", "Animalia", "Bacteria"))]
    T(bx + 76, 81, "Same organism group", 13.5)
    circ(bx + 238, 76, 4.4, OTHER)
    T(bx + 249, 81, "Different groups", 13.5)
    YB = lambda v: Bt - (Bt - Tp) * (v - 0.5) / 0.5
    for k, mode in enumerate(("Positive", "Negative")):
        x0 = bx + 46 + k * (PW + 30)
        XB = lambda v: x0 + PW * v / 4.3
        rect(x0 - 8, 94, PW + 16, Bt - 94 + 8, CARD, 9)
        T(x0, 111, f"{mode} mode", 13.5, w=700)
        T(x0 + PW, 111, f"r = {float(MT[mode]['mantel_r']):.2f}", 13.5, a="end", w=700)
        for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1):
            line(x0, YB(v), x0 + PW, YB(v))
            if not k:
                T(x0 - 13, YB(v) + 4.5, f"{v:.1f}", 12.5, MUTE, "end")
        for v in range(5):
            T(XB(v), Bt + 24, str(v), 12.5, MUTE, "middle")
        q = [(float(r["ssu_distance"]), float(r["braycurtis"]), r) for r in P if r["mode"] == mode]
        n = len(q)
        mx, my = sum(a for a, _, _ in q) / n, sum(b for _, b, _ in q) / n
        s = sum((a - mx) * (b - my) for a, b, _ in q) / sum((a - mx) ** 2 for a, _, _ in q)
        for a, b, r in q:
            if r["same_group"] == "0":
                circ(XB(a), YB(b), 3.6, OTHER, f'stroke="{CARD}" stroke-width=".7"')
        lo = min(a for a, _, _ in q)
        hi = min(max(a for a, _, _ in q), mx + (1 - my) / s)
        line(XB(lo), YB(my + s * (lo - mx)), XB(hi), YB(my + s * (hi - mx)), INK, 2.4, 'stroke-linecap="round"')
        for a, b, r in q:
            if r["same_group"] == "1":
                circ(XB(a), YB(b), 5.2, COL[r["group_1"]], 'stroke="white" stroke-width="1.2"')
    T(bx + 46 + PW + 15, Bt + 45, "SSU rRNA evolutionary distance", 13.5, MUTE, "middle")
    o.append(
        f'<text transform="translate({bx + 5} {(Tp + Bt) / 2}) rotate(-90)" font-size="13.5" fill="{MUTE}" text-anchor="middle">Bray–Curtis distance</text>'
    )

    yc = 406
    q = [(1 - float(r["braycurtis"]), r) for r in P if r["mode"] == "Positive"]
    S = {k: sorted(((v, r) for v, r in q if r["same_group"] == k), key=lambda t: t[0]) for k in "10"}
    mean = {k: sum(v for v, _ in S[k]) / len(S[k]) for k in S}
    head(
        bx,
        yc,
        "c",
        "Similarity is higher within organism groups",
        "Positive mode; 0 = nothing in common, 1 = identical",
    )
    CX, CW = bx + 110, 292
    XC = lambda v: CX + CW * v / 0.4
    tops = {"1": (yc + 38, 84), "0": (yc + 129, yend - yc - 129)}
    for k, lab in (("1", "Same group"), ("0", "Different")):
        t, h = tops[k]
        rect(bx, t, 420, h, CARD, 9)
        m = t + h / 2 + (9 if k == "1" else 0)
        T(bx + 12, m, lab, 14, w=700)
        T(bx + 12, m + 18, f"{len(S[k])} pairs", 13, MUTE)
        for v in (0, 0.1, 0.2, 0.3, 0.4):
            line(XC(v), t + 28, XC(v), t + h - 8)
        R = 5.2 if k == "1" else 2.6
        done = []
        for v, r in S[k]:
            x = XC(v)
            c = [0] + [s * i * 0.6 for i in range(1, 400) for s in (1, -1)]
            yy = next(d for d in c if all((x - a) ** 2 + (d - b) ** 2 >= (2 * R + 0.4) ** 2 for a, b in done))
            done.append((x, yy))
            circ(
                x,
                m + yy,
                R,
                COL[r["group_1"]] if k == "1" else OTHER,
                'stroke="white" stroke-width="1"' if k == "1" else "",
            )
        line(XC(mean[k]), t + 8, XC(mean[k]), t + h - 8, INK, 2.4)
        T(XC(mean[k]) + 7, t + 20, f"Mean {mean[k]:.2f}", 13.5, w=700)
    v, r = S["0"][-1]
    T(
        XC(v),
        tops["0"][0] + tops["0"][1] / 2 - 12,
        f"{r['phylum_1']}–{r['phylum_2']}",
        13,
        MUTE,
        "middle",
        halo=CARD,
    )
    for v in (0, 0.1, 0.2, 0.3, 0.4):
        T(XC(v), yend + 21, f"{v:.1f}", 12.5, MUTE, "middle")
    T(CX + CW / 2, yend + 41, "Lipidome similarity (1 − Bray–Curtis)", 13.5, MUTE, "middle")
    H = round(yend + 58)
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, W, H


def shared_patterns():

    import base64, html, math

    SHEET = {
        "shared_heatmap.csv": "fp5-shared-heatmap",
        "n50.csv": "fp5-n50",
        "phyla.csv": "fp5-n50",
        "removal.csv": "fp5-removal",
        "subsampling.csv": "fp5-subsampling",
    }

    def rd(f):
        d = pd.read_excel(RESULTS, sheet_name=SHEET[f])
        return [{k: ("" if pd.isna(v) else str(v)) for k, v in r.items()} for r in d.to_dict("records")]

    INK, MUTE, CARD, GRID, RND = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9", "#C3CBD3"
    W = 1200
    o = []
    COL = dict(
        Bacteria="#0072B2",
        Archaea="#E69F00",
        Viridiplantae="#56B4E9",
        Protists="#CC79A7",
        Fungi="#009E73",
        Animalia="#D55E00",
    )
    TINT = dict(
        Bacteria="#EAF2F9",
        Viridiplantae="#EFF8FE",
        Protists="#FBF3F7",
        Fungi="#EAF6F2",
        Animalia="#FDF2EA",
        Archaea="#FDF6E6",
    )
    VIR = [
        "#440154",
        "#482878",
        "#3E4989",
        "#31688E",
        "#26828E",
        "#1F9E89",
        "#35B779",
        "#6DCD59",
        "#B4DE2C",
        "#FDE725",
    ]

    def vir(t):
        p = (1 - min(max(t, 0), 1)) * 9
        i = min(int(p), 8)
        a, b = ([int(VIR[j][k : k + 2], 16) for k in (1, 3, 5)] for j in (i, i + 1))
        return "#" + "".join(f"{round(u + (v - u) * (p - i)):02X}" for u, v in zip(a, b))

    def T(x, y, s, size=14, fill=INK, a="start", w=400, halo=""):
        r = f' stroke="{halo}" stroke-width="5" stroke-linejoin="round" paint-order="stroke"' if halo else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}"{r}>{html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.2f}" y="{y:.1f}" width="{w:.2f}" height="{h:.1f}" rx="{min(r, w / 2, h / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2, e=""):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" {e}/>'
        )

    def circ(x, y, r, f, e=""):
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{f}" {e}/>')

    def path(P, c, w):
        o.append(
            f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in P)}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" stroke-linecap="round"/>'
        )

    ICON = {}
    for g in COL:
        b_ = (ROOT / "assets" / f"group_{g}.png").read_bytes()
        ICON[g] = (
            base64.b64encode(b_).decode(),
            int.from_bytes(b_[16:20], "big"),
            int.from_bytes(b_[20:24], "big"),
        )

    def icon(g, cx, cy, box):
        d_, w, h = ICON[g]
        k = min(box / w, box * 0.82 / h)
        o.append(
            f'<image x="{cx - w * k / 2:.1f}" y="{cy - h * k / 2:.1f}" width="{w * k:.1f}" height="{h * k:.1f}" href="data:image/png;base64,{d_}"/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        T(x + 30, y + 20, sub, 13.5, MUTE)

    HM = rd("shared_heatmap.csv")
    V = {(r["phylum"], int(r["column"])): r for r in HM}
    TOPG = {int(r["column"]): r["top_group"] for r in HM}
    n = len(TOPG)
    N50 = {r["phylum"]: r for r in rd("n50.csv")}
    PH = sorted(rd("phyla.csv"), key=lambda r: int(r["order"]))
    REM = {r["set"]: r for r in rd("removal.csv")}
    head(
        20,
        34,
        "a",
        "Phyla hold different amounts of the same shared lipids",
        f"{n} most variable of {REM['shared_12']['n_lipids']} features found in at least 12 phyla, enriched features removed",
    )
    bx = 796
    head(
        bx,
        34,
        "b",
        "Half of a fingerprint spans many features",
        f"Features making up 50%; largest single feature, {max(float(r['max_single_pct']) for r in N50.values()):.0f}%",
    )
    X0, X1, RH = 254, 776, 23
    cw = (X1 - X0) / n
    y = 84
    BW = 300
    BX = bx + 30
    for c in range(1, n + 1):
        rect(X0 + (c - 1) * cw, 69, cw - 1, 8, COL[TOPG[c]], 1.5)
    for g in COL:
        rows = [r["phylum"] for r in PH if r["group"] == g]
        h = len(rows) * RH + 8
        rect(20, y, 1160, h, TINT[g], 9)
        icon(g, 66, y + h / 2 - (9 if len(rows) > 2 else 8), 36 if len(rows) > 2 else 28)
        T(66, y + h / 2 + (24 if len(rows) > 2 else 20), g, 13, a="middle", w=700)
        for i, p in enumerate(rows):
            yy = y + 4 + i * RH
            T(X0 - 10, yy + RH / 2 + 5, p, 14, a="end")
            for c in range(1, n + 1):
                r = V[(p, c)]
                rect(
                    X0 + (c - 1) * cw,
                    yy + 1,
                    cw - 0.6,
                    RH - 2,
                    vir((math.log10(max(float(r["scaled"]), 1e-4)) + 4) / 4) if r["detected"] == "1" else "white",
                    1,
                )
            v = int(N50[p]["n50"])
            rect(BX, yy + 4, v * BW / 240, RH - 8, COL[g], 3)
            T(BX + v * BW / 240 + 7, yy + RH / 2 + 5, str(v), 14, w=700)
        y += h + 5
    y += 12
    for i in range(120):
        rect(X0 + i * 1.6, y, 1.8, 13, vir(i / 119), 0)
    for t, l in ((0, "0.01"), (0.25, "0.1"), (0.5, "1"), (0.75, "10"), (1, "100")):
        T(X0 + t * 192, y + 29, l, 12.5, MUTE, "middle")
    T(X0 + 210, y + 11.5, "% of the highest phylum mean", 13.5)
    rect(X0 + 418, y, 15, 13, "white", 2, 'stroke="#C3CBD3" stroke-width="1.2"')
    T(X0 + 440, y + 11.5, "Not detected", 13.5)

    yc = y + 76
    head(
        20,
        yc,
        "c",
        "Phylum signal remains without enriched features",
        "Four feature sets, from all features to those found in most phyla",
    )
    circ(56, yc + 42, 6.5, INK)
    T(69, yc + 47, "Abundance", 13.5)
    circ(168, yc + 42, 5.8, "white", f'stroke="{INK}" stroke-width="2"')
    T(181, yc + 47, "Detection only", 13.5)
    rect(300, yc + 36, 34, 12, RND, 6)
    T(342, yc + 47, "Ten random sets of equal size (range)", 13.5)
    A0, AW, B0, BW2 = 268, 206, 520, 206
    XA = lambda v: A0 + AW * (v + 0.05) / 1.05
    XB = lambda v: B0 + BW2 * v / 100
    y0 = yc + 92
    RC = 62
    LAB = (
        ("full", "All features", ""),
        ("no_atlas", "Enriched features removed", ""),
        ("shared_8", "… and in ≥8 phyla", ""),
        ("shared_12", "… and in ≥12 phyla", ""),
    )
    ye = y0 + 4 * RC
    T(A0 + AW / 2, y0 - 12, "Link to evolutionary distance", 14.5, a="middle", w=700)
    T(B0 + BW2 / 2, y0 - 12, "Assigned to the correct phylum", 14.5, a="middle", w=700)
    for i in range(4):
        rect(20, y0 + i * RC, 756, RC - 6, CARD, 9)
    for v in (0, 0.2, 0.4, 0.6, 0.8, 1):
        line(XA(v), y0, XA(v), ye - 6)
        T(XA(v), ye + 12, f"{v:.1f}", 12.5, MUTE, "middle")
    for v in (0, 20, 40, 60, 80, 100):
        line(XB(v), y0, XB(v), ye - 6)
        T(XB(v), ye + 12, str(v), 12.5, MUTE, "middle")
    line(XB(6.25), y0, XB(6.25), ye - 6, MUTE, 1.5, 'stroke-dasharray="3 4"')
    T(XB(6.25) + 6, y0 + 4 * RC - 13, "Chance", 12.5, MUTE)
    T(A0 + AW / 2, ye + 31, "Mantel r", 13.5, MUTE, "middle")
    T(B0 + BW2 / 2, ye + 31, "Reference organisms (%)", 13.5, MUTE, "middle")
    for i, (k, lab, _) in enumerate(LAB):
        r = REM[k]
        t = y0 + i * RC
        m = int(r["n_lipids"])
        T(34, t + 24, lab, 14.5, w=700 if i == 0 else 400)
        rect(34, t + 34, max(170 * m / 44640, 2), 9, "#8996A3", 3)
        T(34 + max(170 * m / 44640, 2) + 8, t + 43, f"{m:,}", 13, MUTE)
        u, d = t + 18, t + 39
        for X, a, b, lo, hi, f in (
            (XA, "mantel_abundance", "mantel_detection", "random_mantel_min", "random_mantel_max", ".2f"),
            (XB, "loo_abundance_pct", "loo_detection_pct", "random_loo_min", "random_loo_max", ".0f"),
        ):
            if r[lo]:
                rect(X(float(r[lo])), u - 6, X(float(r[hi])) - X(float(r[lo])), 12, RND, 6)
            va, vb = float(r[a]), float(r[b])
            right = max(va, float(r[hi] or va))
            circ(X(va), u, 6.5, INK)
            T(X(right) + 12, u + 5, f"{va:{f}}", 14, INK, w=700, halo=CARD)
            circ(X(vb), d, 5.8, "white", f'stroke="{INK}" stroke-width="2"')
            T(X(vb) + 12, d + 5, f"{vb:{f}}", 13, MUTE, halo=CARD)

    dx = 796
    head(
        dx,
        yc,
        "d",
        "Small random subsets recover the pattern",
        "Correlation with the distances from all features (r)",
    )
    line(dx + 30, yc + 42, dx + 56, yc + 42, INK, 3.4)
    T(dx + 63, yc + 47, "Positive mode", 13.5)
    line(dx + 170, yc + 42, dx + 196, yc + 42, "#8996A3", 3.4)
    T(dx + 203, yc + 47, "Negative mode", 13.5)
    rect(dx, yc + 66, 384, ye + 40 - yc - 66, CARD, 9)
    L, R_, Tp, Bt = dx + 46, dx + 364, yc + 88, ye - 6
    XD = lambda v: L + (R_ - L) * math.log10(v) / 2
    YD = lambda v: Bt - (Bt - Tp) * (v - 0.5) / 0.5
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1):
        line(L, YD(v), R_, YD(v))
        T(L - 8, YD(v) + 4.5, f"{v:.1f}", 12.5, MUTE, "end")
    S = rd("subsampling.csv")
    for mode, c in (("Negative", "#8996A3"), ("Positive", INK)):
        v = [
            (100 * float(r["fraction"]), float(r["mean_r"]), float(r["p5_r"]), float(r["p95_r"]))
            for r in S
            if r["mode"] == mode
        ]
        o.append(
            f'<polygon points="{" ".join(f"{XD(a):.1f},{YD(h):.1f}" for a, _, _, h in v)} {" ".join(f"{XD(a):.1f},{YD(l):.1f}" for a, _, l, _ in reversed(v))}" fill="{c}" opacity=".13"/>'
        )
        path([(XD(a), YD(m)) for a, m, _, _ in v], c, 3.2)
        for a, m, _, _ in v[:6]:
            circ(XD(a), YD(m), 4.6, c, f'stroke="{CARD}" stroke-width="1.4"')
    q = next(r for r in S if r["mode"] == "Positive" and float(r["fraction"]) == 0.05)
    line(XD(5), YD(float(q["mean_r"])) + 7, XD(8), YD(0.685), INK, 1.4)
    T(XD(8) + 6, YD(0.67), f"5% ({int(q['n_lipids']):,} features)", 14, w=700, halo=CARD)
    T(XD(8) + 6, YD(0.67) + 18, f"r = {float(q['mean_r']):.2f}, positive mode", 13.5, MUTE, halo=CARD)
    for v in (1, 2, 5, 10, 20, 50, 100):
        T(XD(v), ye + 12, str(v), 12.5, MUTE, "middle")
    T((L + R_) / 2, ye + 31, "Random features kept (%)", 13.5, MUTE, "middle")
    H = round(ye + 50)
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, W, H


def public_recurrence():

    import base64, html, math

    SHEET = {
        "a_group_reach.csv": "pub6-reach",
        "b_own_sample_type.csv": "pub6-own-type",
        "c_proposed_panel.csv": "pub6-class",
    }

    def rd(f):
        d = pd.read_excel(RESULTS, sheet_name=SHEET[f])
        return [{k: ("" if pd.isna(v) else str(v)) for k, v in r.items()} for r in d.to_dict("records")]

    R = rd("c_proposed_panel.csv")
    D = {(r["lipid_class"], r["sample_type"]): r for r in R}
    INK, MUTE, CARD = "#1B2A3A", "#5F6B78", "#F4F6F8"
    o = []

    def T(x, y, s, size=14, fill=INK, a="start", w=400):
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}">{s if "<tspan" in s else html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{min(r, w / 2):.1f}" fill="{f}" {e}/>'
        )

    def mix(c, t):
        v = [int(c[i : i + 2], 16) for i in (1, 3, 5)]
        return "#" + "".join(f"{round(255 + (z - 255) * t):02X}" for z in v)

    def pict(kind, x, y):
        s = f'fill="none" stroke="{INK}" stroke-width="1.7" stroke-linecap="round" stroke-linejoin="round"'
        z = lambda a, b, n=5: (
            f'<polyline points="{" ".join(f"{a + (3 if i % 2 else 0):.1f},{b + i * 4.2:.1f}" for i in range(n))}" {s}/>'
        )
        h = f'<circle cx="{x}" cy="{y - 10}" r="5" fill="#B9C3CD" stroke="{INK}" stroke-width="1.6"/>'
        if kind == "membrane":
            o.append(h + z(x - 5.5, y - 4) + z(x + 2.5, y - 4))
        elif kind == "storage":
            o.append(
                f'<line x1="{x - 11}" y1="{y - 11}" x2="{x + 11}" y2="{y - 11}" {s}/>'
                + z(x - 10, y - 8)
                + z(x - 1.5, y - 8)
                + z(x + 7, y - 8)
            )
        elif kind == "sphingo":
            o.append(h.replace("#B9C3CD", "white") + z(x - 5.5, y - 4) + z(x + 2.5, y - 4))
        else:
            o.append(h + z(x - 1.5, y - 4))

    SOIL, CUL, LIT, WAT = "#8A5526", "#7A5CA8", "#3E8A3A", "#1F77B4"
    COLS = [
        ("bulk_soil", "Bulk", "soil", SOIL),
        ("soil_extract_DOM", "Soil", "DOM", SOIL),
        None,
        ("soil_culture", "Soil", "incub.", CUL),
        None,
        ("plant_litter", "Plant", "litter", LIT),
        None,
        ("sediment", "Sedi-", "ment", WAT),
        ("seawater", "Sea-", "water", WAT),
        ("other_water", "Fresh-", "water", WAT),
    ]
    BL = [
        ("membrane", "Membrane lipids", "", ["PC", "PE", "PG", "PI", "PS", "PA", "MGDG", "DGDG"]),
        ("storage", "Storage lipids", "", ["DG", "TG"]),
        ("sphingo", "Sphingolipids", "", ["Cer"]),
        ("lyso", "Breakdown products", "", ["Lyso-PL"]),
    ]
    W = 1200
    COL = dict(
        Bacteria="#0072B2",
        Archaea="#E69F00",
        Viridiplantae="#56B4E9",
        Protists="#CC79A7",
        Fungi="#009E73",
        Animalia="#D55E00",
    )
    NAME = {}
    ICON = {}
    for g in COL:
        b_ = (ROOT / "assets" / f"group_{g}.png").read_bytes()
        ICON[g] = (
            base64.b64encode(b_).decode(),
            int.from_bytes(b_[16:20], "big"),
            int.from_bytes(b_[20:24], "big"),
        )

    def icon(g, cx, cy, box):
        d_, w, h = ICON[g]
        k = min(box / w, box * 0.82 / h)
        o.append(
            f'<image x="{cx - w * k / 2:.1f}" y="{cy - h * k / 2:.1f}" width="{w * k:.1f}" height="{h * k:.1f}" href="data:image/png;base64,{d_}"/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        T(x + 30, y + 20, sub, 13.5, MUTE)

    A = {r["kingdom"]: r for r in rd("a_group_reach.csv")}
    head(20, 34, "a", "Four in ten enriched features recur in public data", "Enriched features found (%)")
    rect(50, 66, 15, 12, "#C3CBD3", 3)
    T(71, 77, "Any public", 13.5)
    rect(160, 66, 15, 12, "#5B6874", 3)
    T(181, 77, "Environmental samples", 13.5)
    X0, XW, y = 238, 316, 90
    for g in ("Bacteria", "Archaea", "Fungi", "Viridiplantae", "Protists", "Animalia"):
        p, e, n = float(A[g]["public"]), float(A[g]["environmental"]), int(A[g]["n"])
        icon(g, 42, y + 17, 42)
        T(X0 - 12, y + 22, f'{NAME.get(g, g)} <tspan fill="{MUTE}" font-size="13">({n:,})</tspan>', 15, a="end")
        k = XW / 100
        rect(X0, y + 4, XW, 26, "#F1F4F6", 4)
        rect(X0, y + 4, p * k, 26, mix(COL[g], 0.38), 4)
        rect(X0, y + 4, e * k, 26, COL[g], 4)
        T(X0 + p * k - 8, y + 22, f"{p:.0f}", 14, INK, "end", 700)
        T(X0 + e * k + 6, y + 22, f"{e:.0f}", 14, INK, "start", 700)
        y += 38

    B = {(r["sample_type"], r["group"]): float(r["pct"]) for r in rd("b_own_sample_type.csv")}
    bx = 600
    head(
        bx,
        34,
        "b",
        "Enriched features recur most in their own group’s samples",
        "Matched features in this sample type (%)",
    )
    G4 = ["Bacteria", "Fungi", "Viridiplantae", "Animalia"]
    cw, gap, top, bh = 138, 9, 70, 150
    for i, (st, lab, own) in enumerate(
        (
            ("Bacterial", "Bacterial", "Bacteria"),
            ("Fungal", "Fungal", "Fungi"),
            ("Plant", "Plant", "Viridiplantae"),
            ("Animal/Clinical", "Animal/clinical", "Animalia"),
        )
    ):
        x = bx + i * (cw + gap)
        rect(x, top, cw, 246, CARD, 9)
        T(x + cw / 2, top + 22, lab, 14.5, a="middle", w=700)
        T(x + cw / 2, top + 38, "samples", 13, MUTE, "middle")
        base = top + 212
        for j, g in enumerate(G4):
            v = B[(st, g)]
            h = bh * v / 100
            cx = x + 22 + j * 31.3
            rect(cx - 12, base - h, 24, h, COL[g] if g == own else "#C9D1D8", 4)
            T(cx, base - h - 5, f"{v:.0f}", 13.5, INK if g == own else MUTE, "middle", 700 if g == own else 400)
            icon(g, cx, base + 17, 27)

    yc = 362
    head(
        20,
        yc,
        "c",
        "Public soil data lack intact membrane lipids",
        "Enriched features of each class found in each public sample type (%)",
    )
    BX, BW, TX, TW, TH = 336, 206, 566, 76, 27
    xs = []
    x = TX
    for c in COLS:
        if c is None:
            x += 13
            continue
        xs.append((x, c))
        x += TW + 4
    y = yc + 50
    for lab, col in (("Soil", SOIL), ("", CUL), ("Plant", LIT), ("Water and sediment", WAT)):
        g = [a for a, c in xs if c[3] == col]
        m = (g[0] + g[-1] + TW) / 2
        T(m, y, lab, 14.5, col, "middle", 700)
        rect(g[0], y + 7, g[-1] + TW - g[0], 4, col, 2)
    T(BX, y, "Any public", 14.5, w=700)
    rect(BX, y + 7, BW, 4, "#6B7885", 2)
    for a, c in xs:
        T(a + TW / 2, y + 28, c[1], 13, a="middle")
        T(a + TW / 2, y + 43, c[2], 13, a="middle")
    y += 54
    for k, name, sub, rows in BL:
        h = len(rows) * (TH + 4) + 12
        h = max(h, 47)
        rect(14, y, W - 28, h, CARD, 9)
        cy = y + h / 2
        pict(k, 42, cy)
        T(66, cy - 1 if sub else cy + 5, name, 15, w=700)
        if sub:
            T(66, cy + 16, sub, 13, MUTE)
        y0 = y + (h - len(rows) * (TH + 4) + 4) / 2
        for i, r in enumerate(rows):
            yy = y0 + i * (TH + 4)
            d = D[(r, "any_public")]
            p = float(d["pct"])
            T(
                BX - 12,
                yy + 20,
                f'{r} <tspan fill="{MUTE}" font-size="13">({d["n"]})</tspan>',
                15,
                a="end",
                w=700 if r == "Lyso-PL" else 400,
            )
            rect(BX, yy + 5, BW, TH - 10, "#E3E8ED", 4)
            rect(BX, yy + 5, BW * p / 100, TH - 10, "#8996A3", 4)
            T(BX + BW * p / 100 - 7, yy + 19.6, f"{p:.0f}", 13.5, "white", "end", 700)
            for a, c in xs:
                v = float(D[(r, c[0])]["pct"])
                if v == 0:
                    rect(a, yy, TW, TH, "white", 5, 'stroke="#DCE2E8" stroke-width="1.2"')
                    T(a + TW / 2, yy + 19.8, "0", 14, "#A3ADB7", "middle")
                else:
                    t = 0.16 + 0.84 * min(math.sqrt(v / 25), 1)
                    rect(a, yy, TW, TH, mix(c[3], t), 5)
                    T(
                        a + TW / 2,
                        yy + 19.8,
                        f"{v:.0f}" if v >= 1 else "<1",
                        14.5,
                        "white" if t > 0.55 else INK,
                        "middle",
                        700,
                    )
        y += h + 7
    H = math.ceil(y + 8)
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, W, H


def community_recognition():

    import html

    def rd(f):
        if f == "a_holdouts.csv":
            d = pd.read_excel(RESULTS, sheet_name="rec7-holdouts")
            d = d[d.withheld.isin(["sample", "genus", "batch"])]
        else:
            d = pd.read_excel(RESULTS, sheet_name="rec7-additions")
        return [{k: ("" if pd.isna(v) else str(v)) for k, v in r.items()} for r in d.to_dict("records")]

    INK, MUTE, CARD, GRID = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9"
    GD, PL, ADD = "#3949AB", "#A9B3E8", "#D9820F"
    W = 1200
    o = []

    def T(x, y, s, size=14, fill=INK, a="start", w=400, halo=""):
        r = f' stroke="{halo}" stroke-width="5" stroke-linejoin="round" paint-order="stroke"' if halo else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}"{r}>{s if "<tspan" in s else html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{min(r, w / 2, h / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2, e=""):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" {e}/>'
        )

    def circ(x, y, r, f, e=""):
        o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{f}" {e}/>')

    def path(P, c, w, e=""):
        o.append(
            f'<polyline points="{" ".join(f"{a:.1f},{b:.1f}" for a, b in P)}" fill="none" stroke="{c}" stroke-width="{w}" stroke-linejoin="round" stroke-linecap="round" {e}/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        T(x + 30, y + 20, sub, 13.5, MUTE)

    def key(x, y):
        rect(x, y - 11, 15, 12, GD, 3)
        T(x + 21, y, "Organism group", 13.5)
        rect(x + 137, y - 11, 15, 12, PL, 3)
        T(x + 158, y, "Phylum", 13.5)

    TOP, BASE = 122, 312
    Y = lambda v: BASE - (BASE - TOP) * v / 100

    head(20, 34, "a", "Holds for new genera, weaker across batches", "Reference organisms assigned correctly (%)")
    key(50, 80)
    cw, x = 134, 20
    for r in rd("a_holdouts.csv"):
        rect(x, 94, cw, 286, CARD, 9)
        for j, (k, c) in enumerate((("group_pct", GD), ("phylum_pct", PL))):
            v = float(r[k])
            bx = x + 19 + j * 50
            rect(bx, TOP, 46, BASE - TOP, "#E7EBF0", 5)
            rect(bx, Y(v), 46, BASE - Y(v), c, 5)
            T(bx + 23, Y(v) + 20, f"{v:.0f}", 15, "white" if j == 0 else INK, "middle", 700)
            ch = Y(100 / (6 if j == 0 else 16))
            line(bx, ch, bx + 46, ch, "white" if j == 0 else INK, 1.6, 'stroke-dasharray="3 3"')
        T(
            x + cw / 2,
            336,
            {"sample": "Sample", "genus": "Genus", "batch": "Batch"}[r["withheld"]],
            15,
            a="middle",
            w=700,
        )
        T(x + cw / 2, 353, "withheld", 13, MUTE, "middle")
        T(x + cw / 2, 370, f"n = {r['n']}", 13, MUTE, "middle")
        x += cw + 8

    B = rd("bc_additions.csv")
    bx, bw = 462, 340
    head(bx, 34, "b", "Recognises small contributors", "Organisms recognised after adding them to soil (%)")
    key(bx + 30, 80)
    rect(bx, 94, bw, 286, CARD, 9)
    XL, XR = bx + 46, bx + bw - 14
    for v in (0, 20, 40, 60, 80, 100):
        line(XL, Y(v), XR, Y(v))
        T(XL - 8, Y(v) + 4.5, str(v), 13, MUTE, "end")
    for v in (100 / 6, 100 / 16):
        line(XL, Y(v), XR, Y(v), MUTE, 1.3, 'stroke-dasharray="3 4"')
    T(XR, Y(20) - 6, "Chance", 13, MUTE, "end")
    xs = [XL + 34 + i * (XR - XL - 68) / 3 for i in range(4)]
    for k, c, dy in (("group_pct", GD, -13), ("phylum_pct", PL, 25)):
        P = [(a, Y(float(r[k]))) for a, r in zip(xs, B)]
        path(P, c, 4)
        for (a, b), r in zip(P, B):
            circ(a, b, 6.5, c, f'stroke="{CARD}" stroke-width="2"')
            T(a, b + dy, f"{float(r[k]):.0f}", 14.5, INK, "middle", 700 if k == "group_pct" else 400, CARD)
    for a, r in zip(xs, B):
        T(a, 336, f"{r['added_pct']}%", 14, a="middle")
    T((XL + XR) / 2, 364, "Share of soil signal added", 13.5, MUTE, "middle")

    cx, cw2 = 822, 358
    head(cx, 34, "c", "Keeps the proportion, not the size", "Rise in the share of the added group (points)")
    rect(cx, 94, cw2, 286, CARD, 9)
    XL, XR = cx + 46, cx + cw2 - 42
    X = lambda v: XL + (XR - XL) * v / 40
    Q = lambda v: BASE - (BASE - TOP) * v / 40
    for v in (0, 10, 20, 30, 40):
        line(XL, Q(v), XR, Q(v))
        T(XL - 8, Q(v) + 4.5, str(v), 13, MUTE, "end")
    R = [(float(r["added_pct"]), float(r["rise_points"])) for r in B]
    path([(X(0), Q(0)), (X(40), Q(40))], ADD, 3, 'stroke-dasharray="7 7"')
    path([(X(0), Q(0))] + [(X(a), Q(v)) for a, v in R], GD, 4)
    for a, v in R:
        circ(X(a), Q(v), 6.5, GD, f'stroke="{CARD}" stroke-width="2"')
        T(X(a), 336, f"{a:.0f}%", 14, a="middle")
    T(X(24), Q(26.5), "Signal added", 14, "#A85F00", "end", 700, CARD)
    T(X(40), Q(6), "Signal read", 14, GD, "end", 700, CARD)
    T((XL + XR) / 2, 364, "Share of soil signal added", 13.5, MUTE, "middle")
    T(X(40) + 13, Q(R[3][1]) + 5, f"{R[3][1]:.0f}", 14.5, INK, w=700)
    T(X(20) + 4, Q(R[2][1]) + 24, f"{R[2][1]:.0f}", 14.5, INK, w=700)
    H = 394
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, W, H


FIG1_VIALS = [
    ("Bacteria", ["Actinomycetota", "Bacillota", "Cyanobacteriota", "Pseudomonadota"]),
    ("Archaea", ["Methanobacteriota", "Thermoproteota"]),
    ("Viridiplantae", ["Chlorophyta", "Streptophyta"]),
    ("Protists", ["Cercozoa", "Discosea", "Evosea", "Heterolobosea"]),
    ("Fungi", ["Ascomycota", "Basidiomycota", "Mortierellomycota", "Mucoromycota"]),
    ("Animalia", ["Arthropoda", "Mollusca", "Nematoda"]),
]


def embed_png(C, name, x, y, w, h):
    import base64

    b = base64.b64encode((ROOT / "assets" / name).read_bytes()).decode()
    C.add(
        f'<image x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" preserveAspectRatio="none" '
        f'href="data:image/png;base64,{b}"></image>'
    )


def uhplc_orbitrap():
    """Flat icons of the UHPLC stack and the Orbitrap mass spectrometer (Fig 1b), in a 740 x 330 box."""
    D, M, L, P, B = "#4A525C", "#5B6470", "#EDEFF2", "#A9C3E8", "#6B8FC9"
    o = []
    for i in range(5):
        x = 58 + i * 37
        o.append(
            f'<path d="M{x} 66V40q0 -8 7 -12V20h12v8q7 4 7 12V66Z" fill="#DDE6F3" stroke="{P}" stroke-width="2"></path>'
            f'<rect x="{x + 5}" y="12" width="14" height="9" rx="2" fill="{D}"></rect>'
        )
    o.append(f'<rect x="40" y="66" width="208" height="248" rx="4" fill="{D}"></rect>')
    for k in range(3):
        y = 80 + k * 52
        o.append(
            f'<rect x="56" y="{y + 12}" width="74" height="16" rx="2" fill="{P}"></rect>'
            f'<rect x="174" y="{y}" width="70" height="46" fill="{L}"></rect>'
            f'<circle cx="230" cy="{y + 12}" r="3.5" fill="{"#2BB673" if k == 2 else M}"></circle>'
        )
    o.append(
        f'<rect x="50" y="240" width="186" height="66" rx="3" fill="#2F353C"></rect>'
        f'<rect x="62" y="248" width="60" height="4" fill="{P}"></rect>'
        + "".join(f'<rect x="{88 + j * 14}" y="282" width="8" height="10" fill="{B}"></rect>' for j in range(8))
        + f'<path d="M70 296H210" stroke="{L}" stroke-width="3"></path>'
    )
    o.append(
        f'<path d="M248 104C320 98 380 96 424 92q10 -16 0 -18q-10 4 0 18" fill="none" stroke="{M}" stroke-width="4"></path>'
    )
    o.append(
        f'<rect x="340" y="104" width="152" height="212" fill="{L}" stroke="{M}" stroke-width="3"></rect>'
        f'<rect x="492" y="20" width="218" height="296" fill="{L}" stroke="{M}" stroke-width="3"></rect>'
        f'<path d="M492 122H710" stroke="{M}" stroke-width="3"></path>'
        f'<rect x="512" y="42" width="42" height="22" rx="3" fill="{D}"></rect>'
        + "".join(
            f'<circle cx="{580 + j * 14}" cy="53" r="3" fill="{"#2BB673" if j == 0 else M}"></circle>'
            for j in range(4)
        )
    )
    for x0 in (344, 668):
        o.append(
            f'<rect x="{x0}" y="{134 if x0 == 344 else 124}" width="34" height="180" fill="{B}"></rect>'
            + "".join(
                f'<path d="M{x0} {y}h34" stroke="#FFFFFF" stroke-width="3"></path>' for y in range(146, 314, 14)
            )
        )
    o.append(
        f'<rect x="390" y="142" width="86" height="160" rx="16" fill="{D}"></rect>'
        f'<circle cx="433" cy="192" r="24" fill="{L}"></circle><circle cx="433" cy="192" r="13" fill="{M}"></circle>'
        f'<ellipse cx="433" cy="262" rx="26" ry="14" fill="{M}"></ellipse>'
    )
    return "".join(o)


def feature_key():
    """Key of Fig 1c: one feature is one molecule (isomers are two features; isotopes and adducts are one), 700 x 300 box."""
    I, G = "#1F2A37", "#C6CCD3"
    o = [
        f'<rect x="0" y="0" width="700" height="300" rx="18" fill="#F1F3F6"></rect>',
        f'<text x="350" y="62" font-size="40" font-weight="700" fill="{I}" text-anchor="middle">One feature = one molecule</text>',
    ]
    peak = lambda x, h, c: (
        f'<path d="M{x - 22} 182Q{x - 8} 182 {x} {182 - h}Q{x + 8} 182 {x + 22} 182Z" fill="{c}"></path>'
    )
    o += [
        peak(70, 18, G),
        peak(120, 56, I),
        peak(193, 50, I),
        peak(245, 14, G),
        f'<path d="M38 182H270" stroke="{I}" stroke-width="4"></path>',
        f'<text x="120" y="112" font-size="30" fill="{I}" text-anchor="middle">1</text>',
        f'<text x="193" y="114" font-size="30" fill="{I}" text-anchor="middle">2</text>',
        f'<text x="276" y="192" font-size="28" fill="{I}">RT</text>',
    ]
    for x, h, c in (
        (362, 16, G),
        (388, 56, I),
        (405, 26, I),
        (422, 8, I),
        (486, 18, G),
        (530, 38, I),
        (547, 14, I),
        (592, 12, G),
    ):
        o.append(f'<rect x="{x - 6}" y="{182 - h}" width="12" height="{h}" fill="{c}"></rect>')
    o += [
        f'<path d="M352 182H604" stroke="{I}" stroke-width="4"></path>',
        f'<path d="M388 132V122H548V132" fill="none" stroke="{I}" stroke-width="4"></path>',
        f'<text x="610" y="192" font-size="28" font-style="italic" fill="{I}">m/z</text>',
        f'<text x="155" y="232" font-size="28" fill="{I}" text-anchor="middle">Isomers</text>',
        f'<text x="155" y="270" font-size="28" font-weight="700" fill="{I}" text-anchor="middle">2 features</text>',
        f'<text x="478" y="232" font-size="28" fill="{I}" text-anchor="middle">Isotopes + adducts</text>',
        f'<text x="478" y="270" font-size="28" font-weight="700" fill="{I}" text-anchor="middle">1 feature</text>',
    ]
    return "".join(o)


def reference_atlas():
    from PIL import Image

    counts = pd.read_excel(RESULTS, sheet_name="ref-unit-counts").set_index("phylum")
    pk = pd.read_excel(RESULTS, sheet_name="ref-trace-peaks")
    colour = dict(GROUPS)
    W, H = 1800, 1294
    A_W = 720
    C = Canvas(W, H)
    aw, ah = Image.open(ROOT / "assets" / "fig1_tree_icons.png").size
    embed_png(C, "fig1_tree_icons.png", 0, (H - A_W * ah / aw) / 2, A_W, A_W * ah / aw)

    ROW, PAD, GAP = 0.95, 0.35, 0.38
    X_VIAL0, DX_VIAL, X_TR, X_C = 0.6, 1.17, (5.0, 9.75), (10.95, 16.0)
    y, boxes, rows, vials = -3.7, [], [], []
    for g, ph in FIG1_VIALS:
        an = [p for p in ph if p in counts.index and not pd.isna(counts.units[p])]
        top, bot = y, y - (len(an) * ROW + PAD)
        boxes.append((g, top, bot))
        rows += [(g, p, top - PAD / 2 - (i + 1) * ROW + 0.08) for i, p in enumerate(an)]
        mid = (top + bot) / 2
        vials += [(g, p, X_VIAL0 + i * DX_VIAL, mid + 0.22, p not in an) for i, p in enumerate(ph)]
        y = bot - GAP
    X_MIN, X_MAX, Y_MAX = -0.25, 16.25, 0.25
    Y_MIN = min(b for _, _, b in boxes) - 1.3
    sx, sy = (W - A_W) / (X_MAX - X_MIN), H / (Y_MAX - Y_MIN)
    X = lambda v: A_W + (v - X_MIN) * sx
    Y = lambda v: (Y_MAX - v) * sy
    top0, bot_min = boxes[0][1], min(b for _, _, b in boxes)

    for g, t, b in boxes:
        C.rect(X(X_MIN + 0.25), Y(t), (X_TR[1] + 0.2 - X_MIN - 0.25) * sx, (t - b) * sy, tint(colour[g], 0.87))
    VW, VH = 0.19, 1.05
    for g, p, x, ym, grey in vials:
        liquid = tint(colour[g], 0.65) if grey else colour[g]
        C.rect(
            X(x - VW),
            Y(ym + VH / 2 - 0.12),
            2 * VW * sx,
            (VH - 0.12) * sy,
            "#FFFFFF",
            extra=f'stroke="{INK}" stroke-width="1.4"',
        )
        C.rect(
            X(x - VW),
            Y(ym + 0.05),
            2 * VW * sx,
            (0.05 + VH / 2) * sy,
            liquid,
            extra=f'stroke="{INK}" stroke-width="1.4"',
        )
        C.rect(X(x - VW * 0.75), Y(ym + VH / 2 + 0.05), 1.5 * VW * sx, 0.17 * sy, INK)
        C.text(
            X(x),
            Y(ym - VH / 2 - 0.3) + 7,
            f"n = {int(counts.n_shown[p])}",
            21,
            "#999999" if grey else "#262626",
            anchor="middle",
        )
    rt = np.arange(0, pk.rt.max() + 0.3, 0.02)
    base = {p: v for _, p, v in rows}
    group_of = {p: g for g, p, _ in rows}
    for p, d in pk.groupby("phylum"):
        h = (d.height.values[None, :] * np.exp(-0.5 * ((rt[:, None] - d.rt.values[None, :]) / 0.05) ** 2)).sum(1)
        h = h / h.max()
        xs = X_TR[0] + rt / rt.max() * (X_TR[1] - X_TR[0])
        pts = " ".join(f"{X(a):.1f},{Y(base[p] + 0.78 * v):.1f}" for a, v in zip(xs, h))
        c = colour[group_of[p]]
        C.add(
            f'<polygon points="{X(xs[0]):.1f},{Y(base[p]):.1f} {pts} {X(xs[-1]):.1f},{Y(base[p]):.1f}" fill="{c}" opacity=".35"></polygon>'
        )
        C.add(
            f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="2.2" stroke-linejoin="round"></polyline>'
        )
    C.text(X(sum(X_TR) / 2), Y(bot_min - 0.55) + 10, "Retention time", 28, anchor="middle")
    iw = 5.1 * sx
    C.icon(X(1.8), Y(top0 + 0.2) - iw * 330 / 740, iw / 740, uhplc_orbitrap())

    for g, t, b in boxes:
        m, x0, x1 = Y((t + b) / 2), X(X_TR[1] + 0.3), X(X_C[0] - 0.25)
        C.line(f"M{x0:.1f} {m:.1f}H{x1 - 14:.1f}", colour[g], 5)
        C.add(f'<path d="M{x1:.1f} {m:.1f}l-16 -8v16z" fill="{colour[g]}"></path>')

    for g, t, b in boxes:
        C.rect(X(X_C[0]), Y(t - 0.06), (X_C[1] - X_C[0]) * sx, (t - b - 0.12) * sy, tint(colour[g], 0.9))
    cm = pk[(pk.mz >= 200) & (pk.mz <= 1100)].copy()
    lh = np.log10(cm.height)
    cm["a"] = (lh - lh.groupby(cm.phylum).transform("min")) / (
        lh.groupby(cm.phylum).transform("max") - lh.groupby(cm.phylum).transform("min")
    )
    cm["alpha"] = 0.04 + 0.5 * cm.a**2
    for p, d in cm.groupby("phylum"):
        y0, y1 = Y(base[p] - 0.02), Y(base[p] + 0.8)
        segs = "".join(
            f'<path d="M{X(X_C[0] + (m - 200) / 900 * (X_C[1] - X_C[0])):.1f} {y0:.1f}V{y1:.1f}" opacity="{a:.3f}"></path>'
            for m, a in zip(d.mz, d.alpha)
        )
        C.add(f'<g stroke="{colour[group_of[p]]}" stroke-width="1.2" fill="none">{segs}</g>')
    C.rect(
        X(X_C[0] - 0.12),
        Y(top0 + 0.12),
        (X_C[1] - X_C[0] + 0.24) * sx,
        (top0 - bot_min + 0.24) * sy,
        "none",
        extra=f'stroke="{INK}" stroke-width="4"',
    )
    C.text(X(sum(X_C) / 2), Y(bot_min - 0.55) + 10, "Mass (m/z)", 28, anchor="middle")
    kw = (X_C[1] - X_C[0] + 0.1) * sx
    C.icon(X(X_C[0] - 0.05), Y(top0 + 0.3) - kw * 300 / 700, kw / 700, feature_key())

    C.text(X(X_MIN + 0.1), Y(Y_MAX - 0.15) + 30, "b", 38, weight=700)
    C.text(X(X_MIN + 0.75), Y(Y_MAX - 0.22) + 26, "One extraction and LC-MS/MS workflow", 29, weight=700)
    C.text(X(X_C[0] - 0.35), Y(Y_MAX - 0.15) + 30, "c", 38, weight=700)
    C.text(X(X_C[0] + 0.3), Y(Y_MAX - 0.22) + 26, "One reference atlas", 29, weight=700)
    return (
        C.svg(
            "Reference lipid atlas: organisms from 19 phyla in six organism groups, one extraction and LC-MS/MS workflow, and one aligned atlas."
        ),
        C.w,
        C.h,
    )


_CG_BOUNDS = {}


def climgrass_budget():

    import html

    INK, MUTE, CARD, GRID = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9"
    W, o = 1200, []
    rd = lambda k: pd.read_excel(RESULTS, sheet_name=k)

    def T(x, y, s, size=14, fill=INK, a="start", w=400, halo=""):
        r = f' stroke="{halo}" stroke-width="4" stroke-linejoin="round" paint-order="stroke"' if halo else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}"{r}>{html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{h:.1f}" rx="{min(r, max(w, 0) / 2, h / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2, e=""):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" {e}/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        T(x + 30, y + 20, sub, 13.5, MUTE)

    def mix(c, t):
        v = [int(c[i : i + 2], 16) for i in (1, 3, 5)]
        return "#" + "".join(f"{round(255 + (z - 255) * t):02X}" for z in v)

    POOL = {
        "Intact membrane": "#0072B2",
        "Carbon storage (TG/CE/WE)": "#E69F00",
        "Microbial PHB storage": "#D55E00",
        "P-sparing (OL/DGTS)": "#56B4E9",
        "Turnover & acyl": "#CC79A7",
        "Stress & oxylipins": "#009E73",
        "Recalcitrant / sphingo": "#8C6BB1",
        "Sulfated / sulfonolipids": "#B8860B",
        "Other annotated": "#AEB8C2",
        "Polar / aromatic SOM": "#2F3B48",
        "Aliphatic dark matter": "#8996A3",
    }
    NAME = {
        "Intact membrane": ("Intact membrane", "phospho-, glycolipids, SM"),
        "P-sparing (OL/DGTS)": ("P-sparing membrane", "OL, DGTS"),
        "Carbon storage (TG/CE/WE)": ("Carbon storage", "TG, sterol and wax esters"),
        "Microbial PHB storage": ("Bacterial carbon storage", "PHB"),
        "Turnover & acyl": ("Turnover and decay", "lyso lipids, DG, free FA"),
        "Stress & oxylipins": ("Stress and plant barriers", "oxylipins, hydroxy FA"),
        "Recalcitrant / sphingo": ("Recalcitrant microbial", "ceramides, hopanoids"),
        "Sulfated / sulfonolipids": ("Sulfur lipids", "sulfated, sulfono"),
        "Other annotated": ("Other annotated lipids", ""),
        "Polar / aromatic SOM": ("Polar, aromatic SOM", "organic-matter-like"),
        "Aliphatic dark matter": ("Aliphatic dark matter", "no class"),
    }
    MODES = (("POS", "Positive mode"), ("NEG", "Negative mode"))

    tiers, pools = rd("cg-tiers"), rd("cg-pools")
    COLX, CW = {"POS": 440, "NEG": 810}, 290
    S = CW / 100

    head(
        20,
        34,
        "a",
        "About three quarters of the soil MS/MS signal is biological",
        "Share of all soil MS/MS signal (%), 12 ClimGrass soils; grey numbers: features",
    )
    y = 74
    for pol, lab in MODES:
        T(COLX[pol], y, lab, 14.5, w=700)
        for v in (0, 25, 50, 75, 100):
            T(COLX[pol] + v * S, y + 16, str(v), 12, MUTE, "middle")
    y += 26
    STEPS = (
        ("Blank / background (soil/blank < 3x)", "Blanks (soil < 3 × blank)"),
        ("PEG / surfactant / salt cluster", "PEG, surfactant and salt clusters"),
        ("Iso / adduct of annotated lipid", "Isotopes and adducts of annotated lipids"),
        ("Poor / unfragmented MS2", "Poor or unfragmented MS/MS"),
        ("Plastic antioxidants (Irgafos/Irganox)", "Plastic additives (known masses)"),
    )
    TIERS = (
        ("T0_Annotated", "Annotated lipids", "#0072B2"),
        ("T2_HighConf_NewClass", "New class, diagnostic ions", "#009E73"),
        ("T3_ClassLevel_DiagMS2", "Class-level MS/MS", "#E69F00"),
        ("T4_Unresolved_DarkMatter", "Unresolved", "#B8C2CC"),
    )
    RH = 26
    rows = (
        [("all", "All soil MS/MS signal")]
        + [("rm", k, lab) for k, lab in STEPS]
        + [("bio", "Biological signal")]
        + [("tier",) + t for t in TIERS]
    )
    rect(14, y - 4, W - 28, RH + 4, CARD, 9)
    rect(14, y + RH + 4, W - 28, 5 * RH + 4, CARD, 9)
    rect(14, y + 6 * RH + 12, W - 28, 5 * RH + 4, CARD, 9)
    for k, r in enumerate(rows):
        yy = y + k * RH + (8 if k >= 1 else 0) + (8 if k >= 6 else 0)
        T(
            COLX["POS"] - 16,
            yy + 17,
            r[1] if r[0] in ("all", "bio") else r[2],
            14 if r[0] != "tier" else 13.5,
            INK,
            "end",
            700 if r[0] in ("all", "bio") else 400,
        )
        for pol in COLX:
            t = tiers[tiers.polarity == pol]
            x0 = COLX[pol]
            nb = t[t.tier.str.startswith("T1")]
            if r[0] == "all":
                rect(x0, yy + 4, 100 * S, RH - 8, "#5B6874", 3)
                T(x0 + 100 * S + 6, yy + 17, f"{int(t.n_features.sum()):,}", 12.5, MUTE)
            elif r[0] == "rm":
                done = sum(
                    nb[nb.subcategory == q].pct_total.sum() for q, _ in STEPS[: [q for q, _ in STEPS].index(r[1])]
                )
                v, n = nb[nb.subcategory == r[1]].pct_total.sum(), int(nb[nb.subcategory == r[1]].n_features.sum())
                left = 100 - done - v
                line(x0 + left * S, yy + 2, x0 + left * S, yy + RH - 2, "#C9D1D8", 1, 'stroke-dasharray="2 3"')
                if v > 0:
                    rect(x0 + left * S, yy + 4, v * S, RH - 8, "#A0663A", 3)
                T(
                    x0 + left * S - 6,
                    yy + 17,
                    "0" if v < 0.05 else (f"−{v:.1f}" if v < 1 else f"−{v:.0f}"),
                    13,
                    "#8A5526" if v >= 0.05 else MUTE,
                    "end",
                    700,
                )
                T(x0 + (100 - done) * S + 6, yy + 17, f"{n:,}", 12.5, MUTE)
            elif r[0] == "bio":
                v = 100 - nb.pct_total.sum()
                rect(x0, yy + 4, v * S, RH - 8, "#0072B2", 3)
                T(x0 + v * S + 6, yy + 17, f"{v:.0f}%", 14, "#0072B2", w=700)
            else:
                b = t[~t.tier.str.startswith("T1")]
                done = sum(b[b.tier == q].pct_total.sum() for q, *_ in TIERS[: [q for q, *_ in TIERS].index(r[1])])
                v, n = b[b.tier == r[1]].pct_total.sum(), int(b[b.tier == r[1]].n_features.sum())
                rect(x0 + done * S, yy + 4, v * S, RH - 8, r[3], 3)
                T(x0 + (done + v) * S + 6, yy + 17, f"{v:.0f}", 13, INK, w=700)
                T(x0 + (done + v) * S + 30, yy + 17, f"{n:,}", 12.5, MUTE)
    T(30, y + 6 * RH + 16 + 17, "What remains", 12.5, MUTE, w=700)
    T(30, y + 1 * RH + 8 + 17, "Removed", 12.5, MUTE, w=700)
    y += len(rows) * RH + 16

    yb = y + 34
    _CG_BOUNDS["budget_a_end"] = yb - 24
    H = yb - 24
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, W, H


def climgrass_feature_map():
    """ClimGrass supplementary figure: retention time against mass defect of every soil MS/MS feature, with a box for the
    central 50 % of each pool's signal (cg-features, cg-pool-regions)."""
    import html, math

    INK, MUTE, CARD, GRID = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9"
    W, o = 1200, []
    rd = lambda k: pd.read_excel(RESULTS, sheet_name=k)

    def T(x, y, s, size=14, fill=INK, a="start", w=400, halo=""):
        r = f' stroke="{halo}" stroke-width="4" stroke-linejoin="round" paint-order="stroke"' if halo else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}"{r}>{html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{h:.1f}" rx="{min(r, max(w, 0) / 2, h / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2, e=""):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" {e}/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        T(x + 30, y + 20, sub, 13.5, MUTE)

    def mix(c, t):
        v = [int(c[i : i + 2], 16) for i in (1, 3, 5)]
        return "#" + "".join(f"{round(255 + (z - 255) * t):02X}" for z in v)

    POOL = {
        "Intact membrane": "#0072B2",
        "Carbon storage (TG/CE/WE)": "#E69F00",
        "Microbial PHB storage": "#D55E00",
        "P-sparing (OL/DGTS)": "#56B4E9",
        "Turnover & acyl": "#CC79A7",
        "Stress & oxylipins": "#009E73",
        "Recalcitrant / sphingo": "#8C6BB1",
        "Sulfated / sulfonolipids": "#B8860B",
        "Other annotated": "#AEB8C2",
        "Polar / aromatic SOM": "#2F3B48",
        "Aliphatic dark matter": "#8996A3",
    }
    NAME = {
        "Intact membrane": "Intact membrane (phospho-, glycolipids, SM)",
        "Carbon storage (TG/CE/WE)": "Carbon storage (TG, sterol and wax esters)",
        "Microbial PHB storage": "Bacterial carbon storage (PHB)",
        "P-sparing (OL/DGTS)": "P-sparing membrane (OL, DGTS)",
        "Turnover & acyl": "Turnover and decay (lyso lipids, DG, free FA)",
        "Stress & oxylipins": "Stress and plant barriers (oxylipins, hydroxy FA)",
        "Recalcitrant / sphingo": "Recalcitrant microbial (ceramides, hopanoids)",
        "Sulfated / sulfonolipids": "Sulfur lipids (sulfated, sulfono)",
        "Other annotated": "Other annotated lipids",
        "Polar / aromatic SOM": "Polar, aromatic SOM (organic-matter-like)",
        "Aliphatic dark matter": "Aliphatic dark matter (no class)",
    }
    MODES = (("POS", "Positive mode"), ("NEG", "Negative mode"))

    feats, regions = rd("cg-features"), rd("cg-pool-regions")
    y = -8

    yc = y + 42
    head(
        20,
        yc,
        "",
        "Pools occupy distinct regions of retention time and mass defect",
        "Each point is a feature (area = signal); boxes: central 50% of each pool's signal (quartiles); dashed black: polar / aromatic rule",
    )
    ORDER = [
        "Aliphatic dark matter",
        "Intact membrane",
        "Polar / aromatic SOM",
        "Turnover & acyl",
        "Carbon storage (TG/CE/WE)",
        "Microbial PHB storage",
        "Stress & oxylipins",
        "Recalcitrant / sphingo",
        "P-sparing (OL/DGTS)",
        "Sulfated / sulfonolipids",
        "Other annotated",
    ]
    x = 50
    for pool in ORDER:
        lab = NAME.get(pool, pool)
        if x + 30 + 6.6 * len(lab) > W - 20:
            x, yc = 50, yc + 20
        o.append(f'<circle cx="{x + 6}" cy="{yc + 47}" r="5.5" fill="{POOL[pool]}"/>')
        T(x + 16, yc + 52, lab, 12.5)
        x += 34 + 6.6 * len(lab)
    if x + 30 + 6.6 * 27 > W - 20:
        x, yc = 50, yc + 20
    o.append(f'<circle cx="{x + 6}" cy="{yc + 47}" r="3.5" fill="#C9D1D8"/>')
    T(x + 16, yc + 52, "Not biological or redundant", 12.5, MUTE)
    PW, PH, top = 560, 300, yc + 68
    for j, (pol, lab) in enumerate(MODES):
        x0 = 20 + j * (PW + 40)
        L, R_, B, Tp = x0 + 72, x0 + PW - 10, top + PH, top + 22
        rect(x0, top, PW, PH + 46, CARD, 9)
        T(L, top + 16, lab, 14.5, w=700)
        X = lambda v: L + (R_ - L) * v / 28
        Y = lambda v: B - (B - Tp) * v
        for v in (0, 0.25, 0.5, 0.75, 1):
            line(L, Y(v), R_, Y(v))
            T(L - 8, Y(v) + 4.5, f"{v:.2f}", 12, MUTE, "end")
        for v in (0, 5, 10, 15, 20, 25):
            T(X(v), B + 17, str(v), 12, MUTE, "middle")
        T((L + R_) / 2, B + 36, "Retention time (min)", 13, MUTE, "middle")
        f = feats[(feats.polarity == pol) & (feats.rt <= 28)]
        nb_ = f[f.tier.str.startswith("T1")]
        o.extend(
            f'<circle cx="{X(r.rt):.1f}" cy="{Y(r.mass_defect):.1f}" r="0.9" fill="#C9D1D8" fill-opacity="0.6"/>'
            for r in nb_.itertuples()
        )
        bio_ = f[~f.tier.str.startswith("T1")]
        for pool in ORDER:
            q = bio_[bio_.pool == pool].sort_values("pct_total", ascending=False)
            o.extend(
                f'<circle cx="{X(r.rt):.1f}" cy="{Y(r.mass_defect):.1f}" r="{max(1.2, min(5.0, 1.2 + 6 * math.sqrt(r.pct_total / 2))):.1f}" '
                f'fill="{POOL[pool]}" fill-opacity="0.45"/>'
                for r in q.itertuples()
            )
        placed = []
        for r in regions[
            (regions.polarity == pol)
            & ~regions.pool.isin(["Aliphatic dark matter", "Polar / aromatic SOM", "Other annotated"])
        ].itertuples():
            c = POOL[r.pool]
            o.append(
                f'<rect x="{X(r.rt_lo):.1f}" y="{Y(r.md_hi):.1f}" width="{X(r.rt_hi) - X(r.rt_lo):.1f}" height="{Y(r.md_lo) - Y(r.md_hi):.1f}" '
                f'rx="5" fill="{c}" fill-opacity="0.06" stroke="{c}" stroke-width="2.2"/>'
            )
            lx, ly, lab = X(r.rt_lo) + 4, Y(r.md_hi) - 5, NAME.get(r.pool, r.pool).split(" (")[0].split(",")[0]
            while any(abs(ly - py) < 13 and lx < px + pw and px < lx + 6.4 * len(lab) for px, py, pw in placed):
                ly -= 13
            placed.append((lx, ly, 6.4 * len(lab)))
            T(lx, ly, lab, 11.5, c, w=700, halo="white")
        o.append(
            f'<rect x="{X(0):.1f}" y="{Y(0.35):.1f}" width="{X(6) - X(0):.1f}" height="{Y(0) - Y(0.35):.1f}" fill="none" stroke="{INK}" stroke-width="1.4" stroke-dasharray="4 4"/>'
        )
        T(X(6) + 6, Y(0.08), "Polar / aromatic rule", 12, INK, w=700, halo="white")
        T(X(6) + 6, Y(0.08) + 15, "< 6 min, mass defect < 0.35, m/z < 850", 11, MUTE, halo="white")
        if j == 0:
            o.append(
                f'<text transform="translate({x0 + 20},{(Tp + B) / 2}) rotate(-90)" font-size="13" fill="{MUTE}" text-anchor="middle">Mass defect (m/z − integer)</text>'
            )
    H = math.ceil(top + PH + 60)
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, W, H


def climgrass_drought():

    import html, math

    INK, MUTE, CARD, GRID = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9"
    W, o = 1200, []
    rd = lambda k: pd.read_excel(RESULTS, sheet_name=k)

    def T(x, y, s, size=14, fill=INK, a="start", w=400, halo=""):
        r = f' stroke="{halo}" stroke-width="4" stroke-linejoin="round" paint-order="stroke"' if halo else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}"{r}>{html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{h:.1f}" rx="{min(r, max(w, 0) / 2, h / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2, e=""):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}" {e}/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17.5, w=700)
        T(x + 30, y + 20, sub, 13.5, MUTE)

    def mix(c, t):
        v = [int(c[i : i + 2], 16) for i in (1, 3, 5)]
        return "#" + "".join(f"{round(255 + (z - 255) * t):02X}" for z in v)

    POOL = {
        "Intact membrane": "#0072B2",
        "Carbon storage (TG/CE/WE)": "#E69F00",
        "Microbial PHB storage": "#D55E00",
        "P-sparing (OL/DGTS)": "#56B4E9",
        "Turnover & acyl": "#CC79A7",
        "Stress & oxylipins": "#009E73",
        "Recalcitrant / sphingo": "#8C6BB1",
        "Sulfated / sulfonolipids": "#B8860B",
        "Other annotated": "#AEB8C2",
        "Polar / aromatic SOM": "#2F3B48",
        "Aliphatic dark matter": "#8996A3",
    }
    NAME = {
        "Intact membrane": "Intact membrane (phospho-, glycolipids, SM)",
        "Carbon storage (TG/CE/WE)": "Carbon storage (TG, sterol and wax esters)",
        "Microbial PHB storage": "Bacterial carbon storage (PHB)",
        "P-sparing (OL/DGTS)": "P-sparing membrane (OL, DGTS)",
        "Turnover & acyl": "Turnover and decay (lyso lipids, DG, free FA)",
        "Stress & oxylipins": "Stress and plant barriers (oxylipins, hydroxy FA)",
        "Recalcitrant / sphingo": "Recalcitrant microbial (ceramides, hopanoids)",
        "Sulfated / sulfonolipids": "Sulfur lipids (sulfated, sulfono)",
        "Other annotated": "Other annotated lipids",
        "Polar / aromatic SOM": "Polar, aromatic SOM (organic-matter-like)",
        "Aliphatic dark matter": "Aliphatic dark matter (no class)",
    }
    MODES = (("POS", "Positive mode"), ("NEG", "Negative mode"))

    ct, cps = rd("cg-class-tests"), rd("cg-class-per-soil")
    DR, FU = "#D55E00", "#0072B2"

    def mark(x, y, filled, c=DR, r=6):
        o.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{c if filled else "white"}" stroke="{c}" stroke-width="2"/>'
        )

    def diamond(x, y, c=FU, r=5):
        o.append(
            f'<path d="M{x:.1f},{y - r:.1f} L{x + r:.1f},{y:.1f} L{x:.1f},{y + r:.1f} L{x - r:.1f},{y:.1f} Z" fill="white" stroke="{c}" stroke-width="1.8"/>'
        )

    LY = 1
    mark(54, 84 + LY, True)
    T(66, 89 + LY, "Drought, q < 0.05", 13)
    mark(214, 84 + LY, False)
    T(226, 89 + LY, "Drought, q ≥ 0.05", 13)
    diamond(374, 84 + LY)
    T(386, 89 + LY, "Future climate", 13)

    head(
        20,
        34,
        "c",
        "Lipid classes under drought: membrane and lyso lipids decrease",
        "Each class from one mode (neg: anionic classes and FA; pos: the rest)",
    )
    FAM = (
        ("Phospholipids", ["PE", "PG+BMP", "PG", "BMP", "PA", "PS", "PI", "CL", "PC"]),
        ("Lyso lipids, fatty acids", ["LPE", "LPC", "LPA", "LPI", "FA"]),
        ("Sphingolipids", ["SM", "Cer", "HexCer", "Hex1Cer", "Hex2Cer"]),
        ("Glycolipids", ["MGDG", "DGDG", "SQDG"]),
        ("Neutral and ether lipids", ["TG", "DG", "MG", "CE", "DEG", "AEG", "AcHexSiE"]),
    )
    L, R_ = 190, 560
    X = lambda v: L + (R_ - L) * (v + 1.5) / 2.25
    y = 116
    T(L, y, "Change of share with treatment (log2 fold)", 13, MUTE)
    for v in (-1.5, -1, -0.5, 0, 0.5):
        T(X(v), y + 17, f"{v:g}".replace("-", "−"), 12, MUTE, "middle")
    y += 26
    RH = 20
    for fam, cls in FAM:
        rows = ct[ct.lipid_class.isin(cls)].copy()
        rows = rows.set_index("lipid_class").loc[[c for c in cls if c in set(rows.lipid_class)]].reset_index()
        h = len(rows) * RH + 26
        rect(14, y, 580, h, CARD, 9)
        T(28, y + 17, fam, 12.5, MUTE, w=700)
        line(X(0), y + 22, X(0), y + h - 4, "#8996A3", 1.3, 'stroke-dasharray="3 3"')
        for v in (-1.5, -1, -0.5, 0.5):
            line(X(v), y + 22, X(v), y + h - 4, GRID, 1)
        for k, r in enumerate(rows.itertuples()):
            yy = y + 26 + k * RH + 8
            T(L - 34, yy + 5, r.lipid_class, 13.5, a="end")
            T(L - 6, yy + 5, r.polarity.lower(), 11, MUTE, "end")
            sig = r.drought_q < 0.05
            line(X(0), yy, X(r.drought_log2fc), yy, DR if sig else mix(DR, 0.45), 2.6 if sig else 1.6)
            diamond(X(r.future_log2fc), yy)
            mark(X(r.drought_log2fc), yy, sig)
            if sig:
                lab = f"{r.drought_change_pct:+.0f}%".replace("-", "−")
                right = r.drought_log2fc > 0 or X(r.drought_log2fc) - L < 44
                T(
                    X(r.drought_log2fc) + (10 if right else -10),
                    yy - (7 if right and r.drought_log2fc < 0 else -4.5),
                    lab,
                    12,
                    DR,
                    "start" if right else "end",
                    700,
                    halo=CARD,
                )
        y += h + 6
    ya_end = y
    _CG_BOUNDS["drought_a_end"] = ya_end
    classes = "".join(o)
    o.clear()
    bx, yc = 616, 490
    sig = ct[ct.drought_q < 0.1].sort_values("drought_log2fc")
    _CG_BOUNDS["drought_c_start"] = yc - 34
    head(
        bx - 10,
        yc,
        "d",
        "Per-soil values of the classes that change with drought",
        "Share of biological signal per soil (%); ● ambient, △ future climate; bars: means",
    )
    ncol, gap = 3, 10
    PWc = (W - 12 - (bx - 2) - gap * (ncol - 1)) / ncol
    nrow = math.ceil(len(sig) / ncol)
    top = yc + 34
    PHc = (max(ya_end, top + 3 * 120) - top - gap * (nrow - 1)) / nrow
    for k, r in enumerate(sig.itertuples()):
        x0 = bx - 2 + (k % ncol) * (PWc + gap)
        y0 = top + (k // ncol) * (PHc + gap)
        rect(x0, y0, PWc, PHc, CARD, 9)
        T(x0 + 12, y0 + 19, r.lipid_class, 14, w=700)
        T(x0 + 18 + 10.5 * len(r.lipid_class), y0 + 19, r.polarity.lower(), 11, MUTE)
        T(x0 + PWc - 10, y0 + 19, f"{r.drought_change_pct:+.0f}%".replace("-", "−"), 13, DR, "end", 700)
        T(
            x0 + PWc - 10,
            y0 + 35,
            f"q {r.drought_q:.2f}",
            11.5,
            DR if r.drought_q < 0.05 else MUTE,
            "end",
            700 if r.drought_q < 0.05 else 400,
        )
        y_ = cps[(cps.polarity == r.polarity) & (cps.lipid_class == r.lipid_class)]
        lo, hi = y_.pct_of_bio.min(), y_.pct_of_bio.max()
        span = hi - lo or abs(hi) * 0.1 or 0.01
        lo, hi = lo - 0.12 * span, hi + 0.12 * span
        Ty, By = y0 + 44, y0 + PHc - 22
        Y = lambda v: By - (By - Ty) * (v - lo) / (hi - lo)
        PL = x0 + 46
        for v in (lo + 0.12 * span / 1.24 * 0 + (hi - lo) * 0.12, (lo + hi) / 2, hi - (hi - lo) * 0.12):
            line(PL, Y(v), x0 + PWc - 10, Y(v), GRID, 1)
            T(
                PL - 5,
                Y(v) + 4,
                f"{v:.3f}" if hi < 0.05 else (f"{v:.2f}" if hi < 1 else (f"{v:.1f}" if hi < 10 else f"{v:.0f}")),
                10.5,
                MUTE,
                "end",
            )
        for gi, (g, gl) in enumerate((("control", "Control"), ("drought", "Drought"))):
            cx = PL + (x0 + PWc - 10 - PL) * (0.27 + 0.46 * gi)
            c = "#5B6874" if g == "control" else DR
            z = y_[y_.drought == g].sort_values("pct_of_bio")
            for m, row in enumerate(z.itertuples()):
                dx = (m % 3 - 1) * 7
                yy = Y(row.pct_of_bio)
                if row.climate == "ambient":
                    o.append(f'<circle cx="{cx + dx:.1f}" cy="{yy:.1f}" r="3.8" fill="{c}" fill-opacity="0.85"/>')
                else:
                    o.append(
                        f'<path d="M{cx + dx:.1f},{yy - 4.4:.1f} L{cx + dx + 4.2:.1f},{yy + 3:.1f} L{cx + dx - 4.2:.1f},{yy + 3:.1f} Z" fill="white" stroke="{c}" stroke-width="1.5"/>'
                    )
            m_ = z.pct_of_bio.mean()
            line(cx - 13, Y(m_), cx + 13, Y(m_), c, 2.6)
            T(cx, By + 16, gl, 11.5, MUTE, "middle")
    H = math.ceil(max(ya_end, top + nrow * (PHc + gap)) + 6)
    return classes, "".join(o), H


def climgrass_community():

    import html, math

    INK, MUTE, CARD, GRID = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9"
    DR, CT = "#D55E00", "#5B6874"
    W, o = 1200, []
    rd = lambda k: pd.read_excel(RESULTS, sheet_name=k)

    def T(x, y, s, size=14, fill=INK, a="start", w=400):
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}">{html.escape(s, quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{max(h, 0):.1f}" rx="{min(r, max(w, 0) / 2, max(h, 0) / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}"/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17, w=700)
        T(x + 30, y + 20, sub, 13, MUTE)

    def mix(c, t):
        v = [int(c[i : i + 2], 16) for i in (1, 3, 5)]
        return "#" + "".join(f"{round(255 + (z - 255) * t):02X}" for z in v)

    GC = {
        "Bacteria": "#0072B2",
        "Fungi": "#009E73",
        "Viridiplantae": "#56B4E9",
        "Consumers": "#D55E00",
        "Archaea": "#E69F00",
        "Unattributed": "#DDE3E9",
    }
    LAB = {
        "Bacteria": "Bacteria",
        "Fungi": "Fungi",
        "Viridiplantae": "Plant roots",
        "Consumers": "Animals, protists",
        "Archaea": "Archaea",
        "Unattributed": "Not assigned",
    }
    STACK = ["Bacteria", "Fungi", "Viridiplantae", "Consumers", "Archaea"]
    per = rd("cg-community-per-plot").astype({"sid": str})
    p11 = per[per.sid != "50"].reset_index(drop=True)
    ct = rd("cg-community-tests").set_index("measure")
    pm = rd("cg-plfa-markers")

    amb = p11[p11.future == 0]
    head(
        20,
        34,
        "b",
        "Lipid biomass by organism group, ambient climate",
        f"% of the assigned lipid biomass per field plot ({amb.Unattributed.mean():.0f} % of the signal not assigned, mean)",
    )
    lx = 50
    for g in STACK:
        rect(lx, 70, 13, 13, GC[g], 3, 'stroke="#AEB8C2"' if g == "Unattributed" else "")
        T(lx + 18, 81, LAB[g], 12.5)
        lx += 32 + 6.6 * len(LAB[g])
    top, Hb, X0 = 110, 226, 56
    for v in (0, 50, 100):
        T(X0 - 8, top + Hb * (1 - v / 100) + 4, str(v), 11.5, MUTE, "end")
    bw, gb = 62, 11
    xx = X0 + 10
    for fu, dr, clim in ((0, 0, "Ambient"), (0, 1, "Ambient")):
        q = p11[(p11.future == fu) & (p11.drought == dr)].sort_values("sid")
        xs = xx
        for r in q.itertuples():
            att = sum(getattr(r, g) for g in STACK)
            y = top + Hb
            for g in STACK:
                v = 100 * getattr(r, g) / att
                h = Hb * v / 100
                rect(xx, y - h, bw, h - 1, GC[g], 2)
                if g in ("Bacteria", "Viridiplantae", "Fungi") and v >= 6:
                    T(
                        xx + bw / 2,
                        y - h / 2 + 4.5,
                        f"{v:.0f}",
                        12.5,
                        "white" if g in ("Bacteria", "Fungi") else INK,
                        "middle",
                        700,
                    )
                y -= h
            xx += bw + gb
        xe = xx - gb
        line(xs, top + Hb + 8, xe, top + Hb + 8, DR if dr else CT, 3)
        T((xs + xe) / 2, top + Hb + 24, "Drought" if dr else "Control", 12, DR if dr else CT, "middle", 700)
        xx += 30
    ya_end = top + Hb + 34

    GRPC = {"Bacteria": "#0072B2", "Fungi": "#009E73", "Fauna": "#D55E00"}
    ROWS = [
        ("i15:0, a15:0", "Gram+", "Bacteria"),
        ("i17:0, a17:0", "Gram+", "Bacteria"),
        ("10Me16:0", "actinobacteria", "Bacteria"),
        ("10Me18:0", "actinobacteria", "Bacteria"),
        ("cy17:0", "Gram−", "Bacteria"),
        ("cy19:0", "Gram−", "Bacteria"),
        ("16:1ω7", "Gram−", "Bacteria"),
        ("18:1ω7", "Gram−", "Bacteria"),
        ("18:2ω6,9", "fungi", "Fungi"),
        ("20:4", "fauna", "Fauna"),
        ("20:5", "fauna", "Fauna"),
    ]
    bx = 560
    head(
        bx,
        34,
        "c",
        "Specificity of classic PLFA markers",
        "% of the marker in reference cultures from that group; right: change in soil with drought",
    )
    XA, SA = bx + 190, 1.7
    XB0, SB = bx + 470, 1.1
    y = 82
    for v in (0, 50, 100):
        T(XA + v * SA, y, str(v), 11.5, MUTE, "middle")
    for v in (-40, 0, 40):
        T(XB0 + (v + 50) * SB, y, f"{v:+d}".replace("+0", "0").replace("-", "−"), 11.5, MUTE, "middle")
    y += 8
    RH = 25
    rect(bx - 6, y, W - 14 - (bx - 6), RH * len(ROWS) + 10, CARD, 9)
    line(XB0 + 50 * SB, y + 5, XB0 + 50 * SB, y + RH * len(ROWS) + 5, "#8996A3", 1.3)
    for i, (mk, grp, gk) in enumerate(ROWS):
        r = pm[pm.marker == mk].iloc[0]
        yy = y + 5 + i * RH + RH / 2
        o.append(
            f'<text x="{XA - 10:.1f}" y="{yy + 4:.1f}" font-size="13" fill="{INK}" text-anchor="end" font-weight="700">{html.escape(mk)}<tspan font-weight="400" fill="{MUTE}" font-size="11.5"> {html.escape(grp)}</tspan></text>'
        )
        v = r.atlas_share_assumed
        rect(XA, yy - 7, v * SA, 14, GRPC[gk], 3)
        T(XA + v * SA + 5, yy + 4, f"{v:.0f}%", 12, INK, w=700)
        if r.soil_pct > 0 and pd.notna(r.chain_drought_effect):
            e = 100 * (2**r.chain_drought_effect - 1)
            sig = r.chain_drought_p < 0.05
            xv = XB0 + (max(-50, min(50, e)) + 50) * SB
            line(XB0 + 50 * SB, yy, xv, yy, mix(DR, 0.5), 3)
            o.append(
                f'<circle cx="{xv:.1f}" cy="{yy:.1f}" r="5.2" fill="{DR if sig else "white"}" stroke="{DR}" stroke-width="1.8"/>'
            )
            T(W - 22, yy + 4, f"{e:+.0f}%".replace("-", "−"), 12, INK if sig else MUTE, "end", 700 if sig else 400)
        else:
            T(W - 22, yy + 4, "not in soil", 12, MUTE, "end")
    yb_end = y + RH * len(ROWS) + 10
    T(W - 22, yb_end + 16, "filled: P < 0.05, 12 plots", 11, MUTE, "end")

    nn = rd("cg-network-numbers").set_index(["item_id", "key"]).value
    num = lambda a, b: float(nn[a, b])
    yc = max(ya_end, yb_end + 20) + 36
    head(
        20,
        yc,
        "a",
        "Soil molecules are found in the culture lipid atlas far above chance",
        "Molecular families of the soil lipidome compared with the families of the reference cultures; grey: the same test with shuffled or decoy spectra",
    )
    cards = [
        (
            "Soil families linked to atlas families",
            "of " + f"{num('fl-links', 'soil families'):.0f}" + " soil families",
            num("fl-links", "linked soil families"),
            num("fl-links", "linked soil families with decoy scores (chance)"),
            num("fl-links", "soil families"),
            "{:.0f}",
        ),
        (
            "Chain pairs agree, soil and atlas",
            "% of soil–atlas attributions",
            num("ng-soil", "attributions agree %"),
            num("ng-soil", "baseline agree % (shuffled within class)"),
            100,
            "{:.0f}%",
        ),
        (
            "Soil signal in linked families",
            "% of soil signal",
            num("fl-signal", "linked families: % of soil signal"),
            None,
            100,
            "{:.0f}%",
        ),
    ]
    cw, cg_ = (W - 28 - 2 * 10) / 3, 10
    cy0, chh = yc + 40, 120
    for k, (t, sub, obs, ch, mx, f) in enumerate(cards):
        x0 = 14 + k * (cw + cg_)
        rect(x0, cy0, cw, chh, CARD, 9)
        T(x0 + 12, cy0 + 22, t, 13.5, w=700)
        T(x0 + 12, cy0 + 38, sub, 11, MUTE)
        bl, br = x0 + 92, x0 + cw - 60
        X = lambda v: bl + (br - bl) * v / mx
        rows = [("Soil", obs, "#0072B2")] + ([("Chance", ch, "#B8C2CC")] if ch is not None else [])
        if ch is None:
            rows += [
                ("Unlinked", num("fl-signal", "unlinked families: % of soil signal"), "#B8C2CC"),
                ("No family", num("fl-signal", "compounds outside families: % of soil signal"), "#DDE3E9"),
            ]
        for m, (lab, v, col) in enumerate(rows):
            yy = cy0 + 56 + m * (22 if len(rows) > 2 else 26)
            T(bl - 8, yy + 12, lab, 12, INK if m == 0 else MUTE, "end", 700 if m == 0 else 400)
            rect(bl, yy, X(v) - bl, 15, col, 3)
            T(X(v) + 6, yy + 12, f.format(v), 12.5, INK if m == 0 else MUTE, "start", 700 if m == 0 else 400)
    yd = cy0 + chh + 34

    yc = yd
    head(
        20,
        yc,
        "d",
        "Drought responses: bacteria decrease, a storage TG family doubles, membrane chains become longer",
        "Each point is a field plot: ● ambient, △ future climate (+3 °C, +300 ppm CO₂); bars: means; P: permutation test within climate (11 plots; TG: 12)",
    )
    tgp = rd("cg-tg-family-per-plot").astype({"sid": str})
    tgt = rd("cg-tg-family-tests").set_index("measure")
    P = [
        ("FB", "Fungi : bacteria", "biomass ratio", "log", lambda v: f"{v:.2f}"),
        ("Bacteria", "Bacteria", "% of biomass", "diff", lambda v: f"{v:.0f}"),
        ("Fungi", "Fungi", "% of biomass", "diff", lambda v: f"{v:.1f}"),
        ("Viridiplantae", "Plant roots", "% of biomass", "diff", lambda v: f"{v:.0f}"),
        ("Consumers", "Animals, protists", "% of biomass", "diff", lambda v: f"{v:.1f}"),
        ("pos Protists", "Protist lipids", "% of soil signal", "log", lambda v: f"{v:.2f}"),
        ("neg Animalia", "Animal lipids", "% of soil signal", "log", lambda v: f"{v:.2f}"),
        ("tg_16_1_family", "TG rich in 16:1", "% of soil signal", "log", lambda v: f"{v:.2f}"),
        ("tg_other", "Other TG", "% of soil signal", "log", lambda v: f"{v:.2f}"),
        ("mean chain length", "Chain length", "C per fatty acid", "diff", lambda v: f"{v:.2f}"),
        ("saturated chains %", "Saturated chains", "% of fatty acids", "diff", lambda v: f"{v:.1f}"),
        ("double bonds per chain", "Double bonds", "per fatty acid", "diff", lambda v: f"{v:.3f}"),
    ]
    ncol, gap = 6, 10
    pw, ph = (W - 28 - gap * (ncol - 1)) / ncol, 200
    y0 = yc + 40
    for k, (key, t, sub, kind, fmt) in enumerate(P):
        x0 = 14 + (k % ncol) * (pw + gap)
        yy0 = y0 + (k // ncol) * (ph + gap)
        rect(x0, yy0, pw, ph, CARD, 9)
        T(x0 + 10, yy0 + 20, t, 13.5, w=700)
        T(x0 + 10, yy0 + 36, sub, 11, MUTE)
        src, tst = (tgp, tgt) if key.startswith("tg_") else (p11, ct)
        vals = src[key].astype(float)
        tr = tst.loc[key]
        ch, pv = tr.drought_change_pct, tr.drought_p
        sig = pv < 0.05
        T(x0 + pw - 10, yy0 + 20, f"{ch:+.0f}%".replace("-", "−"), 13.5, DR if sig else MUTE, "end", 700)
        T(
            x0 + pw - 10,
            yy0 + 36,
            f"P {pv:.3f}" if pv < 0.01 else f"P {pv:.2f}",
            11,
            DR if sig else MUTE,
            "end",
            700 if sig else 400,
        )
        lo, hi = vals.min(), vals.max()
        sp = hi - lo
        lo -= 0.12 * sp
        hi += 0.12 * sp
        PT, PB, PL, PR = yy0 + 52, yy0 + ph - 26, x0 + 44, x0 + pw - 10
        Y = lambda v: PB - (PB - PT) * (v - lo) / (hi - lo)
        for v in np.linspace(vals.min(), vals.max(), 3):
            line(PL, Y(v), PR, Y(v), GRID, 1)
            T(PL - 5, Y(v) + 4, fmt(v), 10, MUTE, "end")
        for g in (0, 1):
            cx = PL + (PR - PL) * (0.27 + 0.46 * g)
            c = DR if g else CT
            q = src[src.drought == g].sort_values(key)
            for m, r in enumerate(q.itertuples()):
                dx = (m % 3 - 1) * 6.5
                v = q.loc[r.Index, key]
                yy = Y(v)
                if r.future == 0:
                    o.append(f'<circle cx="{cx + dx:.1f}" cy="{yy:.1f}" r="3.9" fill="{c}" fill-opacity="0.85"/>')
                else:
                    o.append(
                        f'<path d="M{cx + dx:.1f},{yy - 4.4:.1f} L{cx + dx + 4.2:.1f},{yy + 3:.1f} L{cx + dx - 4.2:.1f},{yy + 3:.1f} Z" fill="white" stroke="{c}" stroke-width="1.5"/>'
                    )
            mv = q[key].mean()
            line(cx - 14, Y(mv), cx + 14, Y(mv), c, 2.6)
            T(cx, PB + 18, "Drought" if g else "Control", 11.5, c, "middle", 700)
    H = math.ceil(y0 + 2 * ph + gap + 12)
    svg = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'
    return svg, W, H


def _svg_kit():
    import html

    INK, MUTE, CARD, GRID = "#1B2A3A", "#5F6B78", "#F4F6F8", "#DDE3E9"
    o = []

    def T(x, y, s, size=14, fill=INK, a="start", w=400, rot=None):
        r = f' transform="rotate({rot} {x:.1f} {y:.1f})"' if rot is not None else ""
        o.append(
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" fill="{fill}" text-anchor="{a}" font-weight="{w}"{r}>{html.escape(str(s), quote=False)}</text>'
        )

    def rect(x, y, w, h, f, r=4, e=""):
        o.append(
            f'<rect x="{x:.1f}" y="{y:.1f}" width="{max(w, 0):.1f}" height="{max(h, 0):.1f}" rx="{min(r, max(w, 0) / 2, max(h, 0) / 2):.1f}" fill="{f}" {e}/>'
        )

    def line(x1, y1, x2, y2, c=GRID, w=1.2):
        o.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{c}" stroke-width="{w}"/>'
        )

    def head(x, y, t, title, sub):
        T(x, y, t, 24, w=700)
        T(x + 30, y, title, 17, w=700)
        T(x + 30, y + 20, sub, 13, MUTE)

    def mix(c, t):
        v = [int(c[i : i + 2], 16) for i in (1, 3, 5)]
        return "#" + "".join(f"{round(255 + (z - 255) * t):02X}" for z in v)

    def svg(W, H):
        return f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Arial, Helvetica, sans-serif"><rect width="{W}" height="{H}" fill="white"/>{"".join(o)}</svg>'

    return dict(
        o=o, T=T, rect=rect, line=line, head=head, mix=mix, svg=svg, INK=INK, MUTE=MUTE, CARD=CARD, GRID=GRID
    )


GROUP_COL = dict(
    Bacteria="#0072B2",
    Archaea="#E69F00",
    Viridiplantae="#56B4E9",
    Protists="#CC79A7",
    Fungi="#009E73",
    Animalia="#D55E00",
)


def sup_sharing():

    import math

    k = _svg_kit()
    T, rect, line, head, mix, MUTE, CARD, GRID, INK = (
        k[x] for x in ("T", "rect", "line", "head", "mix", "MUTE", "CARD", "GRID", "INK")
    )
    W = 1200
    neg = pd.read_excel(RESULTS, sheet_name="sup-sharing-neg")
    pos = pd.read_excel(RESULTS, sheet_name="share-heatmap-pos")
    cl = pd.read_excel(RESULTS, sheet_name="sup-clades")
    order = [p for p, _ in ORDER]
    g = GROUP_OF

    def vir(v):
        t = min(max(v, 0), 100) / 100 * (len(VIRIDIS) - 1)
        i = min(int(t), len(VIRIDIS) - 2)
        f = t - i
        a, b = hx(VIRIDIS[i]), hx(VIRIDIS[i + 1])
        return "#%02X%02X%02X" % tuple(round(a[c] + (b[c] - a[c]) * f) for c in range(3))

    head(
        20,
        34,
        "a",
        "Lipid sharing between phyla, negative mode",
        "% of the smaller phylum's features also found in the other, negative mode",
    )
    val = {frozenset((r.phylum_1, r.phylum_2)): 100 * r.frac_of_smaller for r in neg.itertuples()}
    C, x0, y0 = 30, 170, 76
    for i, p in enumerate(order[1:], start=1):
        T(x0 - 8, y0 + i * C + C / 2 + 4, p, 12, GROUP_COL[g[p]], "end", 700)
        T(
            x0 + i * C + C / 2 + 4, y0 + (i + 1) * C - 4 + 2, p, 12, GROUP_COL[g[p]], "start", 700, rot=-55
        ) if False else None
    for i, a in enumerate(order):
        for j, b in enumerate(order[:i]):
            v = val[frozenset((a, b))]
            rect(x0 + j * C + 1, y0 + i * C + 1, C - 2, C - 2, vir(v), 2)
            T(x0 + j * C + C / 2, y0 + i * C + C / 2 + 4, f"{v:.0f}", 9.5, "white" if v > 45 else INK, "middle")
    for j, b in enumerate(order[:-1]):
        T(x0 + j * C + C / 2 + 3, y0 + 16 * C + 10, b, 11.5, GROUP_COL[g[b]], "end", 700, rot=-55)
    ya_end = y0 + 16 * C + 150
    lx = x0
    for v in (0, 25, 50, 75, 100):
        rect(lx, ya_end - 20, 36, 12, vir(v), 2)
        T(lx + 18, ya_end + 4, f"{v}%", 11, MUTE, "middle")
        lx += 40

    bx = 700
    head(
        bx,
        34,
        "b",
        "Sharing per phylum pair agrees between ionisation modes",
        "% shared per phylum pair, positive against negative mode",
    )
    PL, PR, PT, PB = bx + 60, W - 30, 90, 440
    both = pos.merge(neg, on=["phylum_1", "phylum_2"], suffixes=("_p", "_n"))
    for v in (0, 25, 50, 75, 100):
        line(PL, PB - (PB - PT) * v / 100, PR, PB - (PB - PT) * v / 100, GRID, 1)
        T(PL - 6, PB - (PB - PT) * v / 100 + 4, v, 11.5, MUTE, "end")
        T(PL + (PR - PL) * v / 100, PB + 18, v, 11.5, MUTE, "middle")
    line(PL, PB, PR, PT, "#AEB8C2", 1.2)
    for r in both.itertuples():
        same = g[r.phylum_1] == g[r.phylum_2]
        c = GROUP_COL[g[r.phylum_1]] if same else "#8996A3"
        k["o"].append(
            f'<circle cx="{PL + (PR - PL) * r.frac_of_smaller_p:.1f}" cy="{PB - (PB - PT) * r.frac_of_smaller_n:.1f}" r="{5 if same else 3.6}" fill="{c}" fill-opacity="{0.9 if same else 0.55}"/>'
        )
    rho = both.frac_of_smaller_p.corr(both.frac_of_smaller_n, method="spearman")
    T(PL + 10, PT + 16, f"Spearman ρ = {rho:.2f}, {len(both)} pairs", 13, INK, w=700)
    T(PL + 10, PT + 34, "coloured: both phyla in the same organism group", 12, MUTE)
    T((PL + PR) / 2, PB + 38, "Positive mode (%)", 12.5, MUTE, "middle")
    T(PL - 40, (PT + PB) / 2, "Negative mode (%)", 12.5, MUTE, "middle", rot=-90)

    cy = 530
    head(
        bx,
        cy,
        "c",
        "Features exclusive to a clade",
        "In every phylum of the clade, in no other; ● positive, ○ negative mode",
    )
    CL = [
        ("All Plantae", "Plants", "Viridiplantae"),
        ("Dikarya", "Dikarya (Ascomycota, Basidiomycota)", "Fungi"),
        ("All Fungi", "Fungi", "Fungi"),
        ("All Archaea", "Archaea", "Archaea"),
        ("Opisthokonta", "Fungi and animals", "Animalia"),
        ("All Bacteria", "Bacteria", "Bacteria"),
        ("All Animalia", "Animals", "Animalia"),
        ("Ecdysozoa", "Arthropods and nematodes", "Animalia"),
        ("Amoebozoa", "Amoebozoa (Discosea, Evosea)", "Protists"),
    ]
    XL, SC = bx + 250, (W - 60 - (bx + 250)) / 700
    y = cy + 52
    for v in (0, 200, 400, 600):
        T(XL + v * SC, y, v, 11.5, MUTE, "middle")
    y += 8
    RH = 30
    rect(bx - 6, y, W - 14 - (bx - 6), RH * len(CL) + 10, CARD, 9)
    for i, (key, lab, gk) in enumerate(CL):
        yy = y + 5 + i * RH + RH / 2
        T(XL - 12, yy + 4, lab, 12.5, a="end")
        for mode, filled, dy in (("POS", True, -5), ("NEG", False, 5)):
            r = cl[(cl["mode"] == mode) & (cl.clade == key)].iloc[0]
            xv = XL + r.exclusive * SC
            line(XL, yy + dy, xv, yy + dy, mix(GROUP_COL[gk], 0.5), 3)
            k["o"].append(
                f'<circle cx="{xv:.1f}" cy="{yy + dy:.1f}" r="4.8" fill="{GROUP_COL[gk] if filled else "white"}" stroke="{GROUP_COL[gk]}" stroke-width="1.8"/>'
            )
            T(xv + 9, yy + dy + 4, r.exclusive, 11, MUTE)
    H = math.ceil(max(ya_end + 20, y + RH * len(CL) + 24))
    return k["svg"](W, H), W, H


def sup_annotation():

    import math

    k = _svg_kit()
    T, rect, line, head, MUTE, CARD, GRID = (k[x] for x in ("T", "rect", "line", "head", "MUTE", "CARD", "GRID"))
    W = 1200
    tf = pd.read_excel(RESULTS, sheet_name="sup-annotation-tiers")
    order = [p for p, _ in ORDER]
    g = GROUP_OF
    TC = {"Gold": "#8C6D1F", "Silver": "#8F9BA8", "Bronze": "#C08552", "Unidentified": "#E3E7EC"}
    TL = {
        "Gold": "Gold: MS/MS matches a library spectrum",
        "Silver": "Silver: class and chains from MS/MS",
        "Bronze": "Bronze: class from mass and diagnostic ions",
        "Unidentified": "No lipid class",
    }
    tot = {m: tf[tf["mode"] == m] for m in ("POS", "NEG")}
    pct = {m: 100 * t[["Gold", "Silver", "Bronze"]].sum().sum() / t.n.sum() for m, t in tot.items()}
    head(
        20,
        34,
        "",
        "Annotation level of the enriched features",
        f"Enriched features of each phylum by annotation level (%); annotated: {pct['POS']:.0f} % positive, {pct['NEG']:.0f} % negative mode",
    )
    lx = 50
    for t in ("Gold", "Silver", "Bronze", "Unidentified"):
        rect(lx, 70, 13, 13, TC[t], 3, 'stroke="#AEB8C2"' if t == "Unidentified" else "")
        T(lx + 18, 81, TL[t], 12.5)
        lx += 40 + 6.3 * len(TL[t])
    COLX = {"POS": 250, "NEG": 720}
    BW = 300
    y = 118
    for m, lab in (("POS", "Positive mode"), ("NEG", "Negative mode")):
        T(COLX[m], y, lab, 14, w=700)
        T(COLX[m] + BW + 50, y + 18, "features", 11.5, MUTE)
        for v in (0, 50, 100):
            T(COLX[m] + BW * v / 100, y + 18, f"{v}", 11.5, MUTE, "middle")
    y += 26
    RH = 27
    rect(14, y, W - 28, RH * len(order) + 10, CARD, 9)
    for i, p in enumerate(order):
        yy = y + 5 + i * RH
        T(COLX["POS"] - 14, yy + 18, p, 13, GROUP_COL[g[p]], "end", 700)
        for m in ("POS", "NEG"):
            r = tot[m].set_index("phylum").loc[p]
            x = COLX[m]
            for t in ("Gold", "Silver", "Bronze", "Unidentified"):
                w = BW * r[t] / r.n if r.n else 0
                rect(x, yy + 5, w - 1, RH - 10, TC[t], 2)
                x += w
            ann = 100 * (r.Gold + r.Silver + r.Bronze) / r.n if r.n else 0
            T(COLX[m] + BW + 10, yy + 18, f"{ann:.0f}%", 12.5, k["INK"], w=700)
            T(COLX[m] + BW + 50, yy + 18, f"{int(r.n):,}", 11.5, MUTE)
    H = math.ceil(y + RH * len(order) + 22)
    return k["svg"](W, H), W, H


def sup_batch():

    import math

    k = _svg_kit()
    T, rect, line, head, mix, MUTE, CARD, GRID, INK = (
        k[x] for x in ("T", "rect", "line", "head", "mix", "MUTE", "CARD", "GRID", "INK")
    )
    W = 1200
    co = pd.read_excel(RESULTS, sheet_name="sup-ordination")
    wb = pd.read_excel(RESULTS, sheet_name="sup-within-batch-mantel")
    num = pd.read_excel(RESULTS, sheet_name="numbers") if "numbers" in pd.ExcelFile(RESULTS).sheet_names else None
    BC = ["#4E79A7", "#F28E2B", "#59A14F", "#B07AA1", "#9C755F", "#76B7B2"]
    p = co[co["mode"] == "POS"]
    batches = sorted(p.batch.unique())
    bcol = dict(zip(batches, BC))
    blab = {b: "Batch " + b.split("_")[0].lstrip("0") for b in batches}

    def scatter(x0, y0, w, h, colour_of, title_letter, title, sub):
        head(x0, y0, title_letter, title, sub)
        PL, PR, PT, PB = x0 + 16, x0 + w, y0 + 40, y0 + 40 + h
        rect(x0 + 6, PT - 6, w + 4, h + 12, CARD, 9)
        X, Y = p.PCo1, p.PCo2
        lx, hx, ly, hy = X.min(), X.max(), Y.min(), Y.max()
        for r, xv, yv in zip(p.itertuples(), X, Y):
            cx = PL + 8 + (PR - PL - 16) * (xv - lx) / (hx - lx)
            cy = PB - 8 - (PB - PT - 16) * (yv - ly) / (hy - ly)
            k["o"].append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.6" fill="{colour_of(r)}" fill-opacity="0.85"/>'
            )
        T((PL + PR) / 2, PB + 22, f"Axis 1 ({p.axis1_pct.iloc[0]:.0f} %)", 12, MUTE, "middle")
        T(PL - 4, (PT + PB) / 2, f"Axis 2 ({p.axis2_pct.iloc[0]:.0f} %)", 12, MUTE, "middle", rot=-90)
        return PB

    sil = {}
    if num is not None:
        nn = num[num.item_id == "sup-ordination"].set_index("key").value
        sil = {kk: float(nn[f"POS: silhouette by {kk}"]) for kk in ("organism group", "batch")}
    s_g = f"; silhouette {sil['organism group']:.2f}" if sil else ""
    s_b = f"; silhouette {sil['batch']:.2f}" if sil else ""
    pb = scatter(
        20,
        34,
        560,
        400,
        lambda r: GROUP_COL[r.group],
        "a",
        "Ordination of the reference units by organism group",
        "Bray–Curtis PCoA of per-mg lipid profiles, positive mode" + s_g,
    )
    scatter(
        620,
        34,
        560,
        400,
        lambda r: bcol[r.batch],
        "b",
        "The same ordination by acquisition batch",
        "Coloured by acquisition batch" + s_b,
    )
    lx = 50
    for gname, c in GROUP_COL.items():
        rect(lx, pb + 40, 12, 12, c, 3)
        T(lx + 17, pb + 50, gname, 12)
        lx += 30 + 6.6 * len(gname)
    lx = 650
    for b in batches:
        rect(lx, pb + 40, 12, 12, bcol[b], 3)
        T(lx + 17, pb + 50, blab[b], 12)
        lx += 82
    yc = pb + 96
    head(
        20,
        yc,
        "c",
        "Lipidome distance follows SSU rRNA distance within batches",
        "Mantel r of phylum lipidome distance against SSU rRNA distance, phyla measured in the same batch; filled: P < 0.05",
    )
    y = yc + 56
    XL, SC = 300, 640
    for v in (0, 0.25, 0.5, 0.75, 1):
        T(XL + v * SC, y, f"{v:.2f}", 11.5, MUTE, "middle")
    y += 8
    RH = 30
    rect(14, y, W - 28, RH * len(batches) + 10, CARD, 9)
    for v in (0, 0.25, 0.5, 0.75, 1):
        line(XL + v * SC, y + 5, XL + v * SC, y + RH * len(batches) + 5, GRID, 1)
    for i, b in enumerate(batches):
        yy = y + 5 + i * RH + RH / 2
        lab = "batch " + b.split("_")[0]
        nph = wb[(wb.batch == lab)].n_phyla.max()
        T(XL - 16, yy + 4, blab[b], 13, bcol[b], "end", 700)
        T(XL - 90, yy + 4, f"{nph} phyla", 11.5, MUTE, "end")
        for mode, dy, filled_c in (("POS", -5, "#1B2A3A"), ("NEG", 5, "#8996A3")):
            r = wb[(wb["mode"] == mode) & (wb.batch == lab)]
            if not len(r):
                continue
            r = r.iloc[0]
            xv = XL + max(r.mantel_r, 0) * SC
            sig = r.p < 0.05
            k["o"].append(
                f'<circle cx="{xv:.1f}" cy="{yy + dy:.1f}" r="5.2" fill="{filled_c if sig else "white"}" stroke="{filled_c}" stroke-width="1.8"/>'
            )
    k["o"].append(f'<circle cx="{W - 250}" cy="{y - 36}" r="5" fill="#1B2A3A"/>')
    T(W - 240, y - 32, "positive", 12, MUTE)
    k["o"].append(f'<circle cx="{W - 165}" cy="{y - 36}" r="5" fill="#8996A3"/>')
    T(W - 155, y - 32, "negative mode", 12, MUTE)
    H = math.ceil(y + RH * len(batches) + 22)
    return k["svg"](W, H), W, H


def sup_identification():

    import math

    k = _svg_kit()
    T, rect, line, head, mix, MUTE, CARD, GRID, INK = (
        k[x] for x in ("T", "rect", "line", "head", "mix", "MUTE", "CARD", "GRID", "INK")
    )
    W = 1200
    asg = pd.read_excel(RESULTS, sheet_name="rec7-holdout-assignments")
    order = [p for p, _ in ORDER]
    g = GROUP_OF
    s = asg[(asg.withheld == "sample") & asg.phylum_testable]
    head(
        20,
        34,
        "a",
        "Assignment of each withheld culture",
        "Rows: true phylum; columns: phylum with the largest weight; number of cultures",
    )
    C, x0, y0 = 30, 170, 76
    ct = pd.crosstab(s.phylum, s.predicted_phylum).reindex(index=order, columns=order, fill_value=0)
    for i, a in enumerate(order):
        T(x0 - 8, y0 + i * C + C / 2 + 4, a, 12, GROUP_COL[g[a]], "end", 700)
        n = ct.loc[a].sum()
        for j, b in enumerate(order):
            v = ct.loc[a, b]
            same_grp = g[a] == g[b]
            base = "#EEF1F4" if same_grp else "#FFFFFF"
            rect(x0 + j * C + 1, y0 + i * C + 1, C - 2, C - 2, base, 2)
            if v:
                rect(
                    x0 + j * C + 1,
                    y0 + i * C + 1,
                    C - 2,
                    C - 2,
                    mix(GROUP_COL[g[a]], 0.25 + 0.75 * v / max(n, 1))
                    if i == j
                    else mix("#8996A3", 0.3 + 0.7 * v / max(n, 1)),
                    2,
                )
                T(
                    x0 + j * C + C / 2,
                    y0 + i * C + C / 2 + 4,
                    v,
                    10.5,
                    "white" if v / max(n, 1) > 0.45 else INK,
                    "middle",
                    700,
                )
        T(x0 + 16 * C + 10, y0 + i * C + C / 2 + 4, f"{n}", 11, MUTE)
    T(x0 + 16 * C + 10, y0 - 8, "n", 11, MUTE)
    for j, b in enumerate(order):
        T(x0 + j * C + C / 2 + 3, y0 + 16 * C + 10, b, 11.5, GROUP_COL[g[b]], "end", 700, rot=-55)
    ok = (s.predicted_phylum == s.phylum).mean() * 100
    okg = (s.predicted_group == s.group).mean() * 100
    ya_end = y0 + 16 * C + 130
    T(
        x0,
        ya_end,
        f"Own phylum {ok:.0f} %, own organism group {okg:.0f} % of {len(s)} cultures; shaded: same organism group",
        12,
        MUTE,
    )

    bx = 700
    head(
        bx,
        34,
        "b",
        "Per-phylum accuracy by what is withheld",
        "% in own phylum; ● culture, ◇ genus, △ batch withheld",
    )
    XL, SC = bx + 150, (W - 40 - (bx + 150)) / 100
    y = 84
    for v in (0, 50, 100):
        T(XL + v * SC, y, f"{v}", 11.5, MUTE, "middle")
    y += 8
    RH = 32
    rect(bx - 6, y, W - 14 - (bx - 6), RH * len(order) + 10, CARD, 9)
    for v in (0, 50, 100):
        line(XL + v * SC, y + 5, XL + v * SC, y + RH * len(order) + 5, GRID, 1)
    for i, p in enumerate(order):
        yy = y + 5 + i * RH + RH / 2
        T(XL - 12, yy + 4, p, 12.5, GROUP_COL[g[p]], "end", 700)
        if not len(asg[(asg.withheld == "sample") & (asg.phylum == p) & asg.phylum_testable]):
            T(XL + 4, yy + 4, "not testable (one culture or no signal)", 11, MUTE)
        for d, mk, dy in (("batch", "t", 8), ("genus", "d", 0), ("sample", "c", -8)):
            z = asg[(asg.withheld == d) & (asg.phylum == p) & asg.phylum_testable]
            if not len(z):
                continue
            v = 100 * (z.predicted_phylum == p).mean()
            x = XL + v * SC
            c = GROUP_COL[g[p]]
            yy0 = yy
            yy = yy0 + dy
            if mk == "c":
                k["o"].append(f'<circle cx="{x:.1f}" cy="{yy:.1f}" r="5.5" fill="{c}"/>')
            elif mk == "d":
                k["o"].append(
                    f'<path d="M{x:.1f},{yy - 6:.1f} l6,6 l-6,6 l-6,-6 Z" fill="white" stroke="{c}" stroke-width="1.8"/>'
                )
            else:
                k["o"].append(
                    f'<path d="M{x:.1f},{yy - 6:.1f} l5.5,10 l-11,0 Z" fill="none" stroke="#5F6B78" stroke-width="1.5"/>'
                )
            yy = yy0
    yb_end = y + RH * len(order) + 10
    T(bx, yb_end + 20, "Phyla with one genus cannot be tested with the genus withheld", 11.5, MUTE)
    H = math.ceil(max(ya_end + 16, yb_end + 30))
    return k["svg"](W, H), W, H


def climgrass_lipidome():

    import math, re

    W = 1200
    bud, _, hb = climgrass_budget()
    ya = _CG_BOUNDS["budget_a_end"]
    dro_b, dro_d, hd = climgrass_drought()
    yb_end = _CG_BOUNDS["drought_a_end"]
    yc0 = _CG_BOUNDS["drought_c_start"]

    def inner(svg):
        return re.sub(r"^<svg[^>]*>", "", svg).replace("</svg>", "")

    k = _svg_kit()
    T, rect, line, head, mix, MUTE, CARD, GRID, INK = (
        k[x] for x in ("T", "rect", "line", "head", "mix", "MUTE", "CARD", "GRID", "INK")
    )
    o = k["o"]
    o.append(f'<svg x="0" y="0" width="{W}" height="{ya}" viewBox="0 0 {W} {ya}">{inner(bud)}</svg>')
    y2 = ya + 10
    o.append(f'<svg x="0" y="{y2}" width="600" height="{yb_end}" viewBox="0 0 600 {yb_end}">{dro_b}</svg>')

    pools = pd.read_excel(RESULTS, sheet_name="cg-pools")
    pt = pd.read_excel(RESULTS, sheet_name="cg-pool-tests")
    PO = [
        ("Intact membrane", "Intact membrane"),
        ("P-sparing (OL/DGTS)", "P-sparing membrane"),
        ("Carbon storage (TG/CE/WE)", "Carbon storage"),
        ("Microbial PHB storage", "Bacterial storage (PHB)"),
        ("Turnover & acyl", "Turnover and decay"),
        ("Stress & oxylipins", "Stress, plant barriers"),
        ("Recalcitrant / sphingo", "Recalcitrant microbial"),
        ("Sulfated / sulfonolipids", "Sulfur lipids"),
        ("Polar / aromatic SOM", "Polar, aromatic SOM"),
        ("Aliphatic dark matter", "Aliphatic dark matter"),
    ]
    PC = {
        "Intact membrane": "#0072B2",
        "Carbon storage (TG/CE/WE)": "#E69F00",
        "Microbial PHB storage": "#D55E00",
        "P-sparing (OL/DGTS)": "#56B4E9",
        "Turnover & acyl": "#CC79A7",
        "Stress & oxylipins": "#009E73",
        "Recalcitrant / sphingo": "#8C6BB1",
        "Sulfated / sulfonolipids": "#B8860B",
        "Polar / aromatic SOM": "#2F3B48",
        "Aliphatic dark matter": "#8996A3",
    }
    DR = "#D55E00"
    cx0 = 610
    head(
        cx0,
        y2 + 34,
        "b",
        "Lipid pools and their drought change",
        "Share of biological signal (%) and change with drought (%), filled: P < 0.05",
    )
    COL = {"POS": cx0 + 170, "NEG": cx0 + 370}
    SW, CW = 60, 100
    y = y2 + 94
    for m, lab in (("POS", "Positive mode"), ("NEG", "Negative mode")):
        T(COL[m], y - 14, lab, 13.5, w=700)
        T(COL[m], y + 2, "share", 11, MUTE)
        T(COL[m] + SW + 12 + CW / 2, y + 2, "drought change", 11, MUTE, "middle")
    y += 10
    RH = 30
    rect(cx0 - 6, y, W - 14 - (cx0 - 6), RH * len(PO) + 10, CARD, 9)
    for m in COL:
        z0 = COL[m] + SW + 12 + CW / 2
        line(z0, y + 5, z0, y + RH * len(PO) + 5, "#8996A3", 1.2)
    for i, (key, lab) in enumerate(PO):
        yy = y + 5 + i * RH + RH / 2
        T(COL["POS"] - 10, yy + 4, lab, 12.5, a="end")
        for m in COL:
            sh = pools[(pools.polarity == m) & (pools.pool == key)].pct_bio.sum()
            if sh < 0.05:
                continue
            rect(COL[m], yy - 7, SW * min(sh, 40) / 40, 14, PC[key], 3)
            T(COL[m] + SW * min(sh, 40) / 40 + 4, yy + 4, f"{sh:.0f}" if sh >= 10 else f"{sh:.1f}", 10.5, MUTE)
            r = pt[(pt.polarity == m) & (pt.pool == key)]
            if not len(r):
                continue
            r = r.iloc[0]
            z0 = COL[m] + SW + 12 + CW / 2
            v = max(-40, min(40, r.drought_change_pct))
            xv = z0 + CW / 2 * v / 40
            sig = r.drought_p < 0.05
            line(z0, yy, xv, yy, mix(DR, 0.5), 3)
            o.append(
                f'<circle cx="{xv:.1f}" cy="{yy:.1f}" r="5" fill="{DR if sig else "white"}" stroke="{DR}" stroke-width="1.8"/>'
            )
    yc_end = y + RH * len(PO) + 10
    T(cx0, yc_end + 18, "filled: P < 0.05; axis ±40 %", 11.5, MUTE)

    yd = yc_end + 30
    hgt = hd - yc0
    o.append(f'<svg x="600" y="{yd}" width="600" height="{hgt}" viewBox="600 {yc0} 600 {hgt}">{dro_d}</svg>')
    H = math.ceil(max(y2 + yb_end, yd + hgt) + 6)
    return k["svg"](W, H), W, H


def sup_soil_networks():

    import math

    k = _svg_kit()
    T, rect, line, head, mix, MUTE, CARD, GRID, INK, o = (
        k[x] for x in ("T", "rect", "line", "head", "mix", "MUTE", "CARD", "GRID", "INK", "o")
    )
    W, UP, DN = 1200, "#D55E00", "#0072B2"
    rd = lambda n: pd.read_excel(RESULTS, sheet_name=n)
    lay, le = (
        rd("cg-tg-network-layout").astype({"feature_id": str}),
        rd("cg-tg-network-layout-edges").astype({"source": str, "target": str}),
    )
    nn = rd("cg-network-numbers").set_index(["item_id", "key"]).value
    num = lambda a, b: float(nn[a, b])
    tgt = rd("cg-tg-family-tests").set_index("measure")
    fam = rd("cg-core-families")

    def dcol(v):
        t = max(-1, min(1, v / 1.5))
        return mix(UP, 0.15 + 0.85 * t) if t > 0 else mix(DN, 0.15 - 0.85 * t)

    head(
        20,
        34,
        "a",
        "Triacylglycerol network of the soil lipidome",
        f"{len(lay)} TG molecules linked by MS/MS similarity (cosine ≥ 0.7); colour: drought change; size: share of soil signal",
    )
    ax0, ay0, aw, ah = 14, 66, 700, 560
    rect(ax0, ay0, aw, ah, CARD, 9)
    X = lambda v: ax0 + 30 + (aw - 60) * (v - lay.x.min()) / (lay.x.max() - lay.x.min())
    Y = lambda v: ay0 + 30 + (ah - 90) * (v - lay.y.min()) / (lay.y.max() - lay.y.min())
    P = lay.set_index("feature_id")
    for r in le.itertuples():
        a, b = P.loc[r.source], P.loc[r.target]
        line(X(a.x), Y(a.y), X(b.x), Y(b.y), "#C9D1D9", 0.5 + 1.2 * (r.modified_cosine - 0.7) / 0.3)
    for r in lay.sort_values("soil_pct").itertuples():
        rr = 2.6 + 15 * math.sqrt(max(r.soil_pct, 0) / lay.soil_pct.max())
        ring = (
            ' stroke="#1B2A3A" stroke-width="1.6"'
            if r.top_chain == "16:1"
            else ' stroke="white" stroke-width="0.6"'
        )
        o.append(f'<circle cx="{X(r.x):.1f}" cy="{Y(r.y):.1f}" r="{rr:.1f}" fill="{dcol(r.log2)}"{ring}/>')
    for name, lab, dx in (
        ("TG(16:1_16:1_16:1)", "TG 16:1/16:1/16:1", 1),
        ("TG(18:3_18:3_18:3)", "TG 18:3/18:3/18:3", -1),
    ):
        z = lay[lay.name == name]
        if len(z):
            r = z.iloc[0]
            x, y = X(r.x), Y(r.y)
            T(x + dx * 14, y - (22 if dx > 0 else 40), lab, 12.5, INK, "start" if dx > 0 else "end", 700)

    ly = ay0 + ah - 34
    for i, v in enumerate((-1.5, -0.75, 0, 0.75, 1.5)):
        o.append(f'<circle cx="{ax0 + 30 + i * 22:.1f}" cy="{ly:.1f}" r="7" fill="{dcol(v)}"/>')
    T(ax0 + 30, ly + 22, "decrease", 11, MUTE)
    T(ax0 + 30 + 4 * 22, ly + 22, "increase", 11, MUTE, "middle")
    o.append(
        f'<circle cx="{ax0 + 190:.1f}" cy="{ly:.1f}" r="7" fill="white" stroke="#1B2A3A" stroke-width="1.6"/>'
    )
    T(ax0 + 204, ly + 4, "16:1 is the main chain (MS/MS)", 11.5, MUTE)

    bx = 740
    head(bx, 34, "b", "Drought change of TG groups", "% change with drought, 12 plots; filled: P < 0.05")
    pct = lambda l2: 100 * (2**l2 - 1)
    rows = [
        (
            "TG rich in 16:1 (C46–50, 1–3 DB)",
            tgt.drought_change_pct["tg_16_1_family"],
            tgt.drought_p["tg_16_1_family"],
            True,
        ),
        ("Other TG", tgt.drought_change_pct["tg_other"], tgt.drought_p["tg_other"], True),
        ("All TG", pct(num("tg-family", "all TG log2")), num("tg-family", "all TG p"), False),
        (
            "16:1 main chain",
            pct(num("tg-network", "main chain 16:1 log2")),
            num("tg-network", "main chain 16:1 p"),
            False,
        ),
        (
            "16:1 minor chain",
            pct(num("tg-network", "16:1 minor chain log2")),
            num("tg-network", "16:1 minor chain p"),
            False,
        ),
        ("No 16:1", pct(num("tg-network", "no 16:1 log2")), num("tg-network", "no 16:1 p"), False),
    ]
    rect(bx - 6, ay0, W - bx - 8, ah, CARD, 9)
    zx, sc = bx + 215, 1.1
    line(zx, ay0 + 40, zx, ay0 + 40 + 62 * len(rows), "#8A96A3", 1.2)
    for v in (-50, 50, 100):
        line(zx + v * sc, ay0 + 40, zx + v * sc, ay0 + 40 + 62 * len(rows), GRID, 1)
        T(zx + v * sc, ay0 + 30, f"{v:+d}%".replace("-", "−"), 11, MUTE, "middle")
    T(zx, ay0 + 30, "0", 11, MUTE, "middle")
    for i, (lab, ch, p, bold) in enumerate(rows):
        y = ay0 + 56 + 62 * i
        if i == 2:
            line(bx + 6, y - 22, W - 22, y - 22, GRID, 1)
        T(
            bx + 150,
            y + 5,
            lab.replace(" (C46–50, 1–3 DB)", ""),
            12.5 if bold else 12,
            INK,
            "end",
            700 if bold else 400,
        )
        c = UP if ch > 0 else DN
        x2 = zx + ch * sc
        line(zx, y, x2, y, mix(c, 0.45), 3)
        f = c if p < 0.05 else "white"
        o.append(f'<circle cx="{x2:.1f}" cy="{y:.1f}" r="7" fill="{f}" stroke="{c}" stroke-width="2"/>')
        T(
            W - 22,
            y - 4,
            f"{ch:+.0f}%".replace("-", "−"),
            12.5,
            c if p < 0.05 else MUTE,
            "end",
            700 if p < 0.05 else 400,
        )
        T(
            W - 22,
            y + 12,
            f"P {p:.3f}" if p < 0.01 else f"P {p:.2f}",
            11,
            c if p < 0.05 else MUTE,
            "end",
            700 if p < 0.05 else 400,
        )
    T(bx + 6, ay0 + ah - 52, f"TG 16:1/16:1/16:1: 16:1 loss in all soils with MS/MS;", 11.5, MUTE)
    T(
        bx + 6,
        ay0 + ah - 34,
        f"best match to any reference culture: cosine {num('tg-network', 'TG 16:1x3 best atlas cosine'):.2f}",
        11.5,
        MUTE,
    )

    cy = ay0 + ah + 50
    nf, ns = len(fam), int((fam.p < 0.05).sum())
    head(
        20,
        cy,
        "c",
        "Molecular families of the soil lipidome under drought",
        f"{nf} families; {ns} with P < 0.05 ({0.05 * nf:.0f} expected by chance); size: share of soil signal",
    )
    CLS = {
        **{
            c: ("Membrane lipids", "#0072B2")
            for c in ("PA", "PE", "PC", "PG", "PI", "PS", "LPC", "LPE", "BMP", "CL", "BisMePA", "BisMePE")
        },
        **{c: ("Storage lipids", "#E69F00") for c in ("TG", "DG", "WE", "__PHB__")},
        **{c: ("Sphingolipids", "#CC79A7") for c in ("Cer", "SM", "HexCer", "SPB")},
    }
    cx0, cy0, cw, chh = 14, cy + 36, 700, 450
    rect(cx0, cy0, cw, chh, CARD, 9)
    PL, PR, PT, PB = cx0 + 60, cx0 + cw - 20, cy0 + 24, cy0 + chh - 76
    lx = lambda v: PL + (PR - PL) * (max(-2, min(2, v)) + 2) / 4
    ly_ = lambda p: PB - (PB - PT) * min(-math.log10(max(p, 0.004)), 2.5) / 2.5
    for v in (-2, -1, 0, 1, 2):
        line(lx(v), PT, lx(v), PB, "#8A96A3" if v == 0 else GRID, 1.2 if v == 0 else 1)
        T(lx(v), PB + 18, f"{100 * (2**v - 1):+.0f}%".replace("-", "−") if v else "0", 11, MUTE, "middle")
    T((PL + PR) / 2, PB + 36, "Change with drought", 12, MUTE, "middle")
    for pv in (0.5, 0.1, 0.05, 0.01):
        line(
            PL,
            ly_(pv),
            PR,
            ly_(pv),
            "#C9D1D9" if pv != 0.05 else "#8A96A3",
            1,
        )
        T(PL - 6, ly_(pv) + 4, f"P {pv:g}", 10.5, MUTE, "end")
    for r in fam.sort_values("soil_pct", ascending=False).itertuples():
        lab, col = CLS.get(r.dominant_class, ("Other or unannotated", "#9AA5B1"))
        rr = 2.5 + 13 * math.sqrt(r.soil_pct / fam.soil_pct.max())
        op = 0.9 if r.p < 0.05 else 0.35
        o.append(
            f'<circle cx="{lx(r.log2):.1f}" cy="{ly_(r.p):.1f}" r="{rr:.1f}" fill="{col}" fill-opacity="{op}" stroke="white" stroke-width="0.6"/>'
        )
    NAME = {
        7: ("PA/PE", -1, -10),
        131: ("CL", -1, 14),
        83: ("LPE", -1, -10),
        15: ("LPC", 1, 4),
        30: ("BMP/PI", -1, 4),
        34: ("TG", 1, -8),
        59: ("wax esters", 1, -10),
        1: ("TG/DG", 1, 4),
    }
    for r in fam[fam.family.isin(NAME)].itertuples():
        lab, sd, dy = NAME[r.family]
        T(lx(r.log2) + sd * 12, ly_(r.p) + dy, lab, 11.5, INK, "start" if sd > 0 else "end", 700)
    for i, (lab, col) in enumerate(
        (
            ("Membrane lipids", "#0072B2"),
            ("Storage lipids", "#E69F00"),
            ("Sphingolipids", "#CC79A7"),
            ("Other or unannotated", "#9AA5B1"),
        )
    ):
        o.append(f'<circle cx="{PL + 10 + i * 150:.1f}" cy="{cy0 + chh - 14:.1f}" r="6" fill="{col}"/>')
        T(PL + 22 + i * 150, cy0 + chh - 10, lab, 11.5, MUTE)

    dx = 740
    head(
        dx,
        cy,
        "d",
        "Soil families linked to the culture atlas",
        "Linked families by leading organism group; dark: group-specific",
    )
    rect(dx - 6, cy0, W - dx - 8, chh, CARD, 9)
    GL = [
        ("Bacteria", "Bacteria"),
        ("Archaea", "Archaea"),
        ("Fungi", "Fungi"),
        ("Viridiplantae", "Plants, algae"),
        ("Animalia", "Animals"),
        ("Protists", "Protists"),
    ]
    zx = dx + 120
    s2 = (W - 60 - zx) / 20
    for v in (0, 5, 10, 15, 20):
        line(zx + v * s2, cy0 + 40, zx + v * s2, cy0 + 40 + 46 * 6, GRID, 1)
        T(zx + v * s2, cy0 + 30, str(v), 11, MUTE, "middle")
    for i, (g, lab) in enumerate(GL):
        led, spec = (int(z) for z in str(nn["fl-signal", f"{g}: families led / specific"]).split(" / "))
        y = cy0 + 50 + 46 * i
        T(zx - 10, y + 13, lab, 12.5, INK, "end")
        rect(zx, y, led * s2, 18, mix(GROUP_COL[g], 0.4), 3)
        rect(zx, y, spec * s2, 18, GROUP_COL[g], 3)
        T(zx + led * s2 + 6, y + 14, f"{led}" + (f"  ({spec} specific)" if spec else ""), 11.5, MUTE)
    yy = cy0 + 50 + 46 * 6 + 14
    T(
        dx + 6,
        yy,
        f"{num('fl-links', 'linked soil families'):.0f} linked families hold {num('fl-signal', 'linked families: % of soil signal'):.0f} % of the soil signal;",
        11.5,
        MUTE,
    )
    T(
        dx + 6,
        yy + 18,
        f"Bacteria-specific families: {num('fl-signal', 'group-specific soil families: % of soil signal'):.0f} % of soil signal, almost all PHB",
        11.5,
        MUTE,
    )
    H = cy0 + chh + 14
    return k["svg"](W, H), W, H


def sup_biomass_check():

    k = _svg_kit()
    T, rect, line, head, mix, MUTE, CARD, GRID, INK, o = (
        k[x] for x in ("T", "rect", "line", "head", "mix", "MUTE", "CARD", "GRID", "INK", "o")
    )
    W, SEL = 1200, "Universal-Block Sparse-KL"
    b = pd.read_excel(RESULTS, sheet_name="cg-estimator-benchmark")
    rob = pd.read_excel(RESULTS, sheet_name="cg-community-robustness")
    MODELS = [
        "Verified-Row least squares",
        "Verified-Row Sparse-KL",
        "Exact-Species least squares",
        "Exact-Species Sparse-KL",
        "Universal-Block least squares",
        SEL,
    ]
    MLAB = {
        m: m.replace("Verified-Row", "Verified rows,")
        .replace("Exact-Species", "Species blocks,")
        .replace("Universal-Block", "Universal blocks,")
        .replace("least squares", "least squares")
        .replace("Sparse-KL", "sparse KL")
        for m in MODELS
    }
    mx = b[b.test == "Mixtures"]
    BG = [
        ("0% background", "No background"),
        ("80% spiky-structured background", "80 % structured soil-like background"),
        ("80% flat-shuffled background", "80 % shuffled background"),
    ]
    head(
        20,
        34,
        "a",
        "Error of biomass shares in known culture mixtures",
        "Total-variation error of the five group shares (0 = exact); lower is better",
    )
    x0, y0, cw = 14, 70, (W - 28 - 20) / 3
    for j, (bg, lab) in enumerate(BG):
        cx = x0 + j * (cw + 10)
        rect(cx, y0, cw, 300, CARD, 9)
        T(cx + 12, y0 + 22, lab, 13, INK, w=700)
        z = mx[mx.background == bg].set_index("model")
        bl, br = cx + 170, cx + cw - 50
        X = lambda v: bl + (br - bl) * v / 0.6
        for v in (0, 0.2, 0.4, 0.6):
            line(X(v), y0 + 40, X(v), y0 + 40 + 6 * 40, GRID, 1)
            T(X(v), y0 + 290, f"{v:.1f}", 10.5, MUTE, "middle")
        best = z["biomass TV5"].min()
        for i, m in enumerate(MODELS):
            y = y0 + 50 + 40 * i
            v = z.loc[m, "biomass TV5"]
            sel = m == SEL
            T(bl - 8, y + 13, MLAB[m], 11.5, INK, "end", 700 if sel else 400)
            rect(bl, y, X(v) - bl, 18, "#0072B2" if sel else "#B8C2CC", 3)
            T(X(v) + 6, y + 14, f"{v:.2f}", 11.5, INK if sel else MUTE, "start", 700 if sel else 400)
    yb = y0 + 340
    head(
        20,
        yb,
        "b",
        "Bacterial biomass share decreases with drought under every estimator and normalisation",
        "Drought change of the bacterial share, 6 estimators × 6 normalisations, 11 plots; filled: P < 0.05; ringed: the estimator used in the main figure",
    )
    NORM = list(dict.fromkeys(rob.regime))
    NLAB = [
        "Internal standard + response factors",
        "Response factors only",
        "Each mode scaled per soil",
        "Alternative SM/PC rule",
        "Cleaned molar response factors",
        "Cleaned factors, mode-scaled",
    ]
    by0 = yb + 40
    rect(14, by0, W - 28, 330, CARD, 9)
    zx, sc = 330, (W - 60 - 330) / 70
    for v in (-60, -40, -20, 0):
        line(
            zx + (v + 70) * sc,
            by0 + 30,
            zx + (v + 70) * sc,
            by0 + 30 + 46 * 6,
            "#8A96A3" if v == 0 else GRID,
            1.2 if v == 0 else 1,
        )
        T(zx + (v + 70) * sc, by0 + 22, f"{v:+d}%".replace("-", "−") if v else "0", 11, MUTE, "middle")
    for i, reg in enumerate(NORM):
        y = by0 + 52 + 46 * i
        T(zx - 14, y + 4, NLAB[i] if i < len(NLAB) else reg, 12, INK, "end", 700 if reg.startswith("vi_") else 400)
        line(zx, y, W - 60, y, GRID, 0.8)
        z = rob[rob.regime == reg]
        for r in z.itertuples():
            x = zx + (r.bacteria_drought_change_pct + 70) * sc
            col = "#0072B2"
            f = col if r.drought_p < 0.05 else "white"
            o.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="{f}" fill-opacity="0.85" stroke="{col}" stroke-width="1.5"/>'
            )
            if r.model == SEL and reg.startswith("vi_"):
                o.append(
                    f'<circle cx="{x:.1f}" cy="{y:.1f}" r="11" fill="none" stroke="#1B2A3A" stroke-width="1.8"/>'
                )
                T(
                    x,
                    y - 16,
                    f"{r.bacteria_drought_change_pct:+.0f}%, P {r.drought_p:.2f}".replace("-", "−"),
                    11.5,
                    INK,
                    "middle",
                    700,
                )
    n_sig = int((rob.drought_p < 0.05).sum())
    T(W - 30, by0 + 318, f"{len(rob)} of {len(rob)} runs decrease; {n_sig} with P < 0.05", 12, INK, "end", 700)
    H = by0 + 344
    return k["svg"](W, H), W, H


def sup_class_composition():

    k = _svg_kit()
    T, rect, line, head, MUTE, CARD, GRID, INK, o = (
        k[x] for x in ("T", "rect", "line", "head", "MUTE", "CARD", "GRID", "INK", "o")
    )
    W = 1200
    TINT = dict(
        Bacteria="#EAF2F9",
        Viridiplantae="#EFF8FE",
        Protists="#FBF3F7",
        Fungi="#EAF6F2",
        Animalia="#FDF2EA",
        Archaea="#FDF6E6",
    )
    c = pd.read_excel(RESULTS, sheet_name="sup-class-composition")
    SHOW = [
        ("PC, SM and related", ["PC, SM and related"], "#0072B2"),
        ("PE", ["PE"], "#56B4E9"),
        ("PG, CL, PI, PS, PA", ["PG, CL", "PI, PS, PA", "Unresolved phospholipids"], "#A6CEE8"),
        ("Galactolipids", ["Galactolipids"], "#009E73"),
        ("Sulfo- and betaine lipids", ["Sulfolipids", "Betaine lipids"], "#8FD3BD"),
        ("Sphingolipids", ["Sphingolipids"], "#CC79A7"),
        ("TG", ["TG"], "#E69F00"),
        ("DG, MG, wax esters", ["DG, MG", "Wax esters"], "#F5CF7A"),
        ("Fatty acids, OAHFA", ["Free fatty acids", "OAHFA"], "#D55E00"),
        ("Sterols, terpenoids, quinones", ["Sterols", "Terpenoids", "Quinones"], "#8C6D31"),
        ("Archaeal lipids", ["Archaeal lipids"], "#5B3A8E"),
        ("Other", ["Other"], "#C8CED6"),
    ]

    lx, ly = 50, 30
    for lab, _, col in SHOW:
        w_ = 24 + 6.3 * len(lab)
        if lx + w_ > W - 20:
            lx, ly = 50, ly + 22
        rect(lx, ly - 11, 13, 13, col, 3)
        T(lx + 18, ly, lab, 12)
        lx += w_ + 14
    names = [p for p, _ in ORDER]
    groups = []
    for p_ in names:
        if not groups or groups[-1][0] != GROUP_OF[p_]:
            groups.append((GROUP_OF[p_], []))
        groups[-1][1].append(p_)
    RH, GG = 27, 8
    top0 = ly + 40
    PW = (W - 28 - 16) / 2
    for m, (letter, title) in zip(("POS", "NEG"), (("a", "Positive mode"), ("b", "Negative mode"))):
        x0 = 14 + (0 if m == "POS" else PW + 16)
        head(x0 + 6, top0, letter, title, "% of the phylum's annotated enriched features")
        ty = top0 + 40
        bx, BW = x0 + 128, PW - 128 - 92
        T(x0 + PW - 8, ty - 4, "annotated / enriched", 10.5, MUTE, "end")
        y = ty
        for g, ps in groups:
            h = len(ps) * RH + 6
            rect(x0, y, PW, h, TINT[g], 8)
            for i, p_ in enumerate(ps):
                yy = y + 3 + i * RH
                T(bx - 8, yy + 18, p_, 12.5, GROUP_COL[g], "end", 700)
                z = c[(c["mode"] == m) & (c.phylum == p_)].set_index("lipid_group")
                ann, enr = int(z.annotated.iloc[0]), int(z.enriched.iloc[0])
                o.append(
                    f'<clipPath id="cp{m}{p_}"><rect x="{bx:.1f}" y="{yy + 5:.1f}" width="{BW:.1f}" height="{RH - 10:.1f}" rx="4"/></clipPath><g clip-path="url(#cp{m}{p_})">'
                )
                xx = bx
                for lab, ks, col in SHOW:
                    v = z.n.reindex(ks).fillna(0).sum() / ann if ann else 0
                    if v > 0:
                        rect(xx, yy + 5, BW * v + 0.4, RH - 10, col, 0)
                        xx += BW * v
                o.append("</g>")
                T(bx + BW + 8, yy + 18, f"{ann:,}", 12, INK, "start", 700)
                T(bx + BW + 8 + 7.5 * len(f"{ann:,}") + 4, yy + 18, f"/ {enr:,}", 11, MUTE)
            y += h + GG
        for v in (0, 50, 100):
            T(bx + BW * v / 100, y + 10, f"{v}%", 11, MUTE, "middle")
        yend = y + 16
    H = yend + 14
    return k["svg"](W, H), W, H


def sup_clustering_neg():

    from scipy.cluster.hierarchy import dendrogram

    k = _svg_kit()
    T, rect, line, head, mix, MUTE, CARD, GRID, INK, o = (
        k[x] for x in ("T", "rect", "line", "head", "mix", "MUTE", "CARD", "GRID", "INK", "o")
    )
    W = 1200
    TINT = dict(
        Bacteria="#EAF2F9",
        Viridiplantae="#EFF8FE",
        Protists="#FBF3F7",
        Fungi="#EAF6F2",
        Animalia="#FDF2EA",
        Archaea="#FDF6E6",
    )
    D = pd.read_excel(RESULTS, sheet_name="sup-braycurtis-neg", index_col=0)
    up = pd.read_excel(RESULTS, sheet_name="sup-upgma-neg")
    mt = pd.read_excel(RESULTS, sheet_name="evo4-mantel").set_index("mode").loc["Negative"]
    L = up[["a", "b", "height", "size"]].to_numpy()
    dg = dendrogram(L, no_plot=True, labels=list(D.index))
    leaves = dg["ivl"]
    RH, y0 = 33, 84

    head(
        20,
        34,
        "a",
        "Lipid clusters, negative mode",
        f"UPGMA of the phylum lipidomes; cophenetic r {mt.cophenetic_r:.2f}",
    )
    ax0, aw = 14, 470
    for i, p_ in enumerate(leaves):
        rect(ax0 + 300, y0 + i * RH + 2, aw - 300, RH - 4, TINT[GROUP_OF[p_]], 6)
        T(ax0 + 312, y0 + i * RH + RH / 2 + 5, p_, 13, GROUP_COL[GROUP_OF[p_]], "start", 700)
    hmax = L[:, 2].max()
    X = lambda h: ax0 + 20 + 272 * (1 - h / hmax)
    Y = lambda v: y0 + RH * (v - 5) / 10 + RH / 2
    for ic, dc in zip(dg["icoord"], dg["dcoord"]):
        pts = [(X(h), Y(v)) for v, h in zip(ic, dc)]
        o.append(
            '<polyline points="'
            + " ".join(f"{a:.1f},{b:.1f}" for a, b in pts)
            + '" fill="none" stroke="#5F6B78" stroke-width="1.8" stroke-linejoin="round"/>'
        )
    yb = y0 + len(leaves) * RH
    for v in (0, 0.25, 0.5, 0.75):
        if v <= hmax:
            line(X(v), yb + 6, X(v), yb + 12, MUTE, 1)
            T(X(v), yb + 26, f"{v:.2f}", 10.5, MUTE, "middle")
    T(X(hmax / 2), yb + 44, "Bray–Curtis distance", 11.5, MUTE, "middle")

    bx = 520
    head(
        bx,
        34,
        "b",
        "Lipidome similarity, negative mode",
        f"1 − Bray–Curtis; with evolutionary distance: Mantel r {mt.mantel_r:.2f}, P {mt.p:.4f}",
    )
    hx0 = bx + 140
    cs = min(RH, (W - 24 - hx0) / len(leaves))
    rect(bx - 6, y0 - 26, W - bx - 8, len(leaves) * RH + 40, CARD, 9)
    S = 1 - D.loc[leaves, leaves].to_numpy()
    off = S[~np.eye(len(leaves), dtype=bool)]
    hi = off.max()
    BLUE = "#3949AB"
    for j, p_ in enumerate(leaves):
        rect(hx0 + j * cs + 1, y0 - 14, cs - 2, 8, GROUP_COL[GROUP_OF[p_]], 2)
    for i in range(len(leaves)):
        rect(hx0 - 14, y0 + i * RH + 1, 8, RH - 2, GROUP_COL[GROUP_OF[leaves[i]]], 2)
        T(hx0 - 20, y0 + i * RH + RH / 2 + 4.5, leaves[i], 12, GROUP_COL[GROUP_OF[leaves[i]]], "end", 700)
        for j in range(len(leaves)):
            if i == j:
                continue
            rect(hx0 + j * cs + 1, y0 + i * RH + 1, cs - 2, RH - 2, mix(BLUE, 0.06 + 0.94 * S[i, j] / hi), 3)
    ly = y0 + len(leaves) * RH + 34
    for i in range(6):
        v = hi * i / 5
        rect(hx0 + i * 44, ly, 44, 12, mix(BLUE, 0.06 + 0.94 * i / 5), 0)
    for i in (0, 5):
        T(hx0 + i * 44 + (0 if i == 0 else 44), ly + 28, f"{hi * i / 5:.2f}", 10.5, MUTE, "middle")
    T(hx0 + 6 * 44 + 10, ly + 11, "similarity (1 − Bray–Curtis)", 11.5, MUTE)
    H = ly + 40
    return k["svg"](W, H), W, H


FIGURES = {
    "Fig1": reference_atlas,
    "Fig2": sharing_and_enrichment,
    "Fig3": lipid_chemistry,
    "Fig4": evolution,
    "Fig5": shared_patterns,
    "Fig6": community_recognition,
    "Fig7": climgrass_lipidome,
    "Fig8": climgrass_community,
    "FigS1": sup_sharing,
    "FigS2": sup_annotation,
    "FigS3": sup_class_composition,
    "FigS4": sup_batch,
    "FigS5": sup_clustering_neg,
    "FigS6": sup_identification,
    "FigS7": public_recurrence,
    "FigS8": climgrass_feature_map,
    "FigS9": sup_soil_networks,
    "FigS10": sup_biomass_check,
}


def write_png(svg, path, width, height, scale=2):
    """Render an SVG with Arimo in headless Chrome. Requires Playwright."""
    from playwright.sync_api import sync_playwright

    with sync_playwright() as p:
        browser = p.chromium.launch(executable_path=__import__("os").environ.get("CHROMIUM"))
        page = browser.new_page(viewport={"width": width, "height": height}, device_scale_factor=scale)
        page.set_content(f"<style>{FONT_CSS}</style>" + svg)
        page.evaluate("document.fonts.ready")
        page.wait_for_timeout(300)
        page.screenshot(path=str(path), clip={"x": 0, "y": 0, "width": width, "height": height})
        browser.close()


def main():
    ap = argparse.ArgumentParser(description="Draw figures", formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, default=ROOT / "outputs" / "figures")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    for name, draw in FIGURES.items():
        svg, w, h = draw()
        (args.out / f"{name}.svg").write_text(svg, encoding="utf-8")
        write_png(svg, args.out / f"{name}.png", w, h)
        print(f"{name}.svg  {w} x {h}")


ARIMO = [
    (
        400,
        "U+0000-00FF,U+2000-206F,U+2212",
        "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",
    ),
    (
        700,
        "U+0000-00FF,U+2000-206F,U+2212",
        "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",
    ),
    (
        400,
        "U+0370-03FF",
        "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",
    ),
    (
        700,
        "U+0370-03FF",
        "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",
    ),
]
FONT_CSS = (
    "".join(
        f"@font-face{{font-family:Arimo;font-weight:{w};src:url(data:font/woff2;base64,{b});unicode-range:{r}}}"
        for w, r, b in ARIMO
    )
    + "body{margin:0}"
)

if __name__ == "__main__":
    main()
