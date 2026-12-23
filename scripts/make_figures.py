"""Generate standalone SVG figures for docs/figures/ (zero external dependencies)."""

import html
import math
import xml.etree.ElementTree as ET
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent.parent / "docs" / "figures"

# Consistent colorblind-friendly palette on white card background (dark-mode safe)
BG = "#ffffff"
BORDER = "#e2e8f0"
INK = "#0f172a"
MUTED = "#475569"
SUBTLE = "#94a3b8"
GRID = "#f1f5f9"
BLUE = "#2563eb"
BLUE_LIGHT = "#dbeafe"
TEAL = "#0d9488"
TEAL_LIGHT = "#ccfbf1"
AMBER = "#d97706"
AMBER_LIGHT = "#fef3c7"
RED = "#dc2626"
RED_LIGHT = "#fee2e2"
PURPLE = "#7c3aed"
PURPLE_LIGHT = "#ede9fe"
SLATE_LIGHT = "#f8fafc"

FONT_SANS = "ui-sans-serif, -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif"
FONT_MONO = "ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace"


def _esc(text: str) -> str:
    return html.escape(text, quote=True)


def _svg_open(width: int, height: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" role="img" aria-label="{_esc(title)}">',
        f"<title>{_esc(title)}</title>",
        "<style>",
        f"  .sans {{ font-family: {FONT_SANS}; }}",
        f"  .mono {{ font-family: {FONT_MONO}; }}",
        "</style>",
        f'<rect x="0.5" y="0.5" width="{width - 1}" height="{height - 1}" rx="12" '
        f'fill="{BG}" stroke="{BORDER}" stroke-width="1"/>',
    ]


def _svg_close(lines: list[str]) -> str:
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def _text(
    x: float,
    y: float,
    content: str,
    *,
    size: float = 12,
    weight: str = "400",
    fill: str = INK,
    anchor: str = "start",
    cls: str = "sans",
) -> str:
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" class="{cls}" font-size="{size}" '
        f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}">{_esc(content)}</text>'
    )


def make_chomsky_smiles_map() -> str:
    w, h = 920, 420
    lines = _svg_open(w, h, "Chomsky memory ladder and 3-tier SMILES boundary")
    lines.append(
        _text(
            28,
            34,
            "Chomsky Memory Ladder Mapped to the 3-Tier SMILES Boundary",
            size=16,
            weight="700",
        )
    )
    lines.append(
        _text(
            28,
            54,
            "At fixed k = 100 ring labels, all three OpenSMILES tiers stay inside DCFL. "
            "Unbounded graph properties break out to CSL.",
            size=11.5,
            fill=MUTED,
        )
    )

    # Left: 4 nested/stepped memory bands
    lines.append(
        _text(28, 86, "1. LEFT-TO-RIGHT MEMORY LADDER", size=10.5, weight="700", fill=MUTED)
    )
    rungs = [
        (
            "CSL  (Context-Sensitive)",
            "O(n) scratchpad  •  e.g. aⁿbⁿcⁿ, copy ww",
            RED_LIGHT,
            RED,
            98,
            64,
        ),
        (
            "CFL  (Context-Free)",
            "1 stack + guessing  •  e.g. palin. abba",
            AMBER_LIGHT,
            AMBER,
            172,
            64,
        ),
        (
            "DCFL  (Deterministic CF)",
            "1 stack, zero guessing  •  e.g. ab#ba, JSON",
            BLUE_LIGHT,
            BLUE,
            246,
            64,
        ),
        (
            "Regular",
            "Finite switches, no stack  •  e.g. regex",
            TEAL_LIGHT,
            TEAL,
            320,
            64,
        ),
    ]
    for title, desc, bg, accent, y, bh in rungs:
        lines.append(
            f'<rect x="28" y="{y}" width="372" height="{bh}" rx="8" '
            f'fill="{bg}" stroke="{accent}" stroke-width="1.5"/>'
        )
        lines.append(f'<rect x="28" y="{y}" width="6" height="{bh}" rx="3" fill="{accent}"/>')
        lines.append(_text(46, y + 25, title, size=13, weight="700", fill=INK))
        lines.append(_text(46, y + 46, desc, size=11, fill=MUTED))

    # Containment label on far left arrow
    lines.append(
        _text(
            214,
            404,
            "Regular  ⊂  DCFL  ⊂  CFL  ⊂  CSL",
            size=11.5,
            weight="600",
            fill=MUTED,
            anchor="middle",
        )
    )

    # Right: 3-tier SMILES map
    lines.append(_text(452, 86, "2. SMILES VALIDITY LAYERS", size=10.5, weight="700", fill=MUTED))

    # Dashed breakout box aligned with CSL
    lines.append(
        f'<rect x="452" y="98" width="440" height="84" rx="8" '
        f'fill="{RED_LIGHT}" fill-opacity="0.45" stroke="{RED}" stroke-width="1.5" stroke-dasharray="5,4"/>'
    )
    lines.append(_text(466, 118, "Outside CFL (CSL)", size=12, weight="700", fill=RED))
    lines.append(_text(466, 138, "• Unbounded ring labels (%12345…)", size=11, fill=INK))
    lines.append(
        _text(466, 155, "• Unbounded SSSR aromaticity  (Θ-graph: a < b ∧ a < c)", size=11, fill=INK)
    )
    lines.append(
        _text(466, 172, "• Canonicalization  •  Global unbounded charge = 0", size=11, fill=INK)
    )

    # Connector arrow from DCFL to CSL breakout
    lines.append(
        f'<path d="M 672 206 L 672 186" stroke="{RED}" stroke-width="1.5" stroke-dasharray="4,3" fill="none"/>'
    )
    lines.append('<polygon points="672,182 667,190 677,190" fill="' + RED + '"/>')

    # DCFL container box holding Tiers 1, 2, 3 at fixed k = 100
    lines.append(
        f'<rect x="452" y="206" width="440" height="178" rx="10" '
        f'fill="{BLUE_LIGHT}" fill-opacity="0.38" stroke="{BLUE}" stroke-width="1.5"/>'
    )
    lines.append(
        _text(
            466,
            226,
            "Inside DCFL at fixed k = 100  (2^Ω(k) flattened size)",
            size=12,
            weight="700",
            fill=BLUE,
        )
    )

    tiers = [
        (
            "Tier 3: Chemical semantics",
            "Valence, Kekulé, Hückel 4n+2 (CMSO₂)",
            "tw ≤ 3k+1 → CMSO₂",
            238,
            PURPLE,
        ),
        (
            "Tier 2: Graph encoding",
            "Ring balance (standalone Regular), simple graph",
            "no C11 / C12CC12",
            286,
            TEAL,
        ),
        (
            "Tier 1: String syntax",
            "Tokens, left-factored bonds, balanced (...)",
            "LL(1) parser",
            334,
            BLUE,
        ),
    ]
    for title, desc, badge, y, col in tiers:
        lines.append(
            f'<rect x="466" y="{y}" width="412" height="40" rx="6" '
            f'fill="{BG}" stroke="{col}" stroke-width="1.2"/>'
        )
        lines.append(_text(478, y + 17, title, size=11.5, weight="700", fill=INK))
        lines.append(_text(478, y + 32, desc, size=10.2, fill=MUTED))
        lines.append(
            f'<rect x="742" y="{y + 10}" width="126" height="20" rx="10" fill="{SLATE_LIGHT}" stroke="{BORDER}"/>'
        )
        lines.append(
            _text(805, y + 24, badge, size=9.2, weight="600", fill=col, anchor="middle", cls="mono")
        )

    # Horizontal mapping arrows between ladder and tiers
    lines.append(
        f'<line x1="400" y1="130" x2="448" y2="130" stroke="{RED}" stroke-width="1.5" stroke-dasharray="4,3"/>'
    )
    lines.append('<polygon points="452,130 444,125 444,135" fill="' + RED + '"/>')

    lines.append(f'<line x1="400" y1="278" x2="448" y2="278" stroke="{BLUE}" stroke-width="1.5"/>')
    lines.append('<polygon points="452,278 444,273 444,283" fill="' + BLUE + '"/>')

    lines.append(
        f'<text x="672" y="404" font-size="10.2" font-weight="400" fill="{MUTED}" '
        f'text-anchor="middle" class="sans">'
        f'Standalone L<tspan dy="3" font-size="7.5">bal</tspan><tspan dy="-3"> </tspan>'
        f"ignores parens and sits in Regular; cumulative validity sits in DCFL.</text>"
    )
    return _svg_close(lines)


def make_treewidth_and_theta() -> str:
    w, h = 920, 355
    lines = _svg_open(w, h, "Treewidth boundary cut and SSSR theta graph")
    lines.append(
        _text(
            28,
            34,
            "Bounded Parse Cuts (Naphthalene) vs. Unbounded SSSR (Θ-Graph)",
            size=15.5,
            weight="700",
        )
    )

    # Left panel: Naphthalene with cut line
    lines.append(
        f'<rect x="24" y="54" width="424" height="278" rx="10" fill="{SLATE_LIGHT}" stroke="{BORDER}"/>'
    )
    lines.append(
        _text(
            42,
            78,
            "A. Parse-Tree Cut on Naphthalene  (c1ccc2ccccc2c1)",
            size=12.5,
            weight="700",
            fill=INK,
        )
    )
    lines.append(
        _text(
            42,
            96,
            "Only currently open ring atoms cross the boundary → finite summary DP.",
            size=10.8,
            fill=MUTED,
        )
    )

    # Two fused hexagons centered nicely
    r = 46.0
    cx1, cy = 192.0, 198.0
    dx = r * math.sqrt(3)
    cx2 = cx1 + dx

    def hex_pts(cx: float, cy0: float) -> list[tuple[float, float]]:
        return [
            (cx + r * math.cos(math.radians(a)), cy0 + r * math.sin(math.radians(a)))
            for a in (-90, -30, 30, 90, 150, 210)
        ]

    h1 = hex_pts(cx1, cy)
    h2 = hex_pts(cx2, cy)

    # Draw standard bonds first (every bond except the two true ring closures of c1ccc2ccccc2c1)
    # Atoms: 0=h1[5], 1=h1[4], 2=h1[3], 3=h1[2], 4=h2[3], 5=h2[2], 6=h2[1], 7=h2[0], 8=h1[1], 9=h1[0]
    edges_std = [
        (h1[5], h1[4]),
        (h1[4], h1[3]),
        (h1[3], h1[2]),
        (h1[2], h2[3]),
        (h2[3], h2[2]),
        (h2[2], h2[1]),
        (h2[1], h2[0]),
        (h2[0], h1[1]),
        (h1[1], h1[0]),
    ]
    for (x1, y1), (x2, y2) in edges_std:
        lines.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{INK}" stroke-width="2.4" stroke-linecap="round"/>'
        )

    # Ring 1 closure (blue): atom 0 (h1[5]) -- atom 9 (h1[0])
    lines.append(
        f'<line x1="{h1[5][0]:.1f}" y1="{h1[5][1]:.1f}" x2="{h1[0][0]:.1f}" y2="{h1[0][1]:.1f}" '
        f'stroke="{BLUE}" stroke-width="3.8" stroke-linecap="round"/>'
    )
    # Ring 2 closure (amber): atom 3 (h1[2]) -- atom 8 (h1[1]), the single central fusion bond
    lines.append(
        f'<line x1="{h1[2][0]:.1f}" y1="{h1[2][1]:.1f}" x2="{h1[1][0]:.1f}" y2="{h1[1][1]:.1f}" '
        f'stroke="{AMBER}" stroke-width="3.8" stroke-linecap="round"/>'
    )

    # Smooth parse-cut curve separating parsed prefix {0..5: c1ccc2cc} from suffix {6..9: ccc2c1}
    # Passes cleanly through midpoints of: ring 1 (h1[5]-h1[0]), ring 2 (h1[2]-h1[1]), active bond (h2[2]-h2[1])
    m1x, m1y = (h1[5][0] + h1[0][0]) / 2.0, (h1[5][1] + h1[0][1]) / 2.0
    m2x, m2y = (h1[2][0] + h1[1][0]) / 2.0, (h1[2][1] + h1[1][1]) / 2.0
    m3x, m3y = (h2[2][0] + h2[1][0]) / 2.0, (h2[2][1] + h2[1][1]) / 2.0
    cut_d = (
        f"M {m1x - 24:.1f} {m1y - 26:.1f} "
        f"L {m1x:.1f} {m1y:.1f} "
        f"Q {m2x - 10:.1f} {m2y - 2:.1f}, {m2x:.1f} {m2y:.1f} "
        f"Q {m2x + 36:.1f} {m2y + 4:.1f}, {m3x + 26:.1f} {m3y:.1f}"
    )
    lines.append(
        f'<path d="{cut_d}" fill="none" stroke="{RED}" stroke-width="2.1" stroke-dasharray="6,4"/>'
    )
    # Pill placed cleanly above-left of the cut
    lines.append(
        f'<rect x="70" y="114" width="122" height="20" rx="10" fill="{RED_LIGHT}" stroke="{RED}"/>'
    )
    lines.append(
        _text(131, 128, "parse cut (≤ k open)", size=9.4, weight="700", fill=RED, anchor="middle")
    )

    # Atom circles: highlight the 3 boundary atoms on the parsed side (h1[5], h1[2], h2[2])
    boundary_pts = [h1[5], h1[2], h2[2]]
    seen_pts: list[tuple[float, float]] = []
    for p in h1 + h2:
        if not any(abs(p[0] - q[0]) < 1 and abs(p[1] - q[1]) < 1 for q in seen_pts):
            seen_pts.append(p)
    for px, py in seen_pts:
        on_cut = any(abs(px - bx) < 1 and abs(py - by) < 1 for bx, by in boundary_pts)
        fill_c = BLUE_LIGHT if on_cut else BG
        stroke_c = BLUE if on_cut else INK
        lines.append(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="9" fill="{fill_c}" stroke="{stroke_c}" stroke-width="1.8"/>'
        )
        lines.append(
            _text(px, py + 3.5, "c", size=9.5, weight="700", fill=INK, anchor="middle", cls="mono")
        )

    # Labels for the two true ring-closure edges, cleanly inside the left hex clear of cut & atoms
    lines.append(
        _text(m1x + 6, m1y + 20, "ring 1", size=9.2, weight="700", fill=BLUE, anchor="middle")
    )
    lines.append(
        _text(m2x - 8, m2y + 12, "ring 2", size=9.2, weight="700", fill=AMBER, anchor="end")
    )
    lines.append(
        _text(m3x + 8, m3y - 10, "active", size=8.8, weight="600", fill=MUTED, anchor="start")
    )

    lines.append(
        _text(
            136,
            274,
            "Already parsed (c1ccc2cc)",
            size=10.1,
            weight="600",
            fill=MUTED,
            anchor="middle",
        )
    )
    lines.append(
        _text(
            350,
            128,
            "Remaining suffix (ccc2c1)",
            size=9.8,
            weight="600",
            fill=MUTED,
            anchor="middle",
        )
    )
    lines.append(
        _text(
            236,
            306,
            "Parse-tree treewidth ≤ 3k + 1  ⇒  Courcelle (CMSO₂) stays in DCFL",
            size=10.8,
            weight="700",
            fill=BLUE,
            anchor="middle",
        )
    )

    # Right panel: Theta graph for unbounded SSSR
    lines.append(
        f'<rect x="472" y="54" width="424" height="278" rx="10" fill="{SLATE_LIGHT}" stroke="{BORDER}"/>'
    )
    lines.append(
        _text(
            490, 78, "B. Unbounded SSSR on a Θ-Graph  (Non-CF)", size=12.5, weight="700", fill=INK
        )
    )
    lines.append(
        _text(
            490,
            96,
            "3 parallel chains of lengths a, b, c form 3 cycles: a+b, a+c, b+c.",
            size=10.8,
            fill=MUTED,
        )
    )

    lx, rx, ty = 556.0, 812.0, 196.0
    # Top arc (length b)
    lines.append(
        f'<path d="M {lx:.1f} {ty:.1f} C {lx + 30:.1f} {ty - 92:.1f}, {rx - 30:.1f} {ty - 92:.1f}, {rx:.1f} {ty:.1f}" '
        f'stroke="{TEAL}" stroke-width="3.2" fill="none" stroke-dasharray="7,4"/>'
    )
    # Middle line (length a - shortest)
    lines.append(
        f'<line x1="{lx:.1f}" y1="{ty:.1f}" x2="{rx:.1f}" y2="{ty:.1f}" '
        f'stroke="{RED}" stroke-width="4"/>'
    )
    # Bottom arc (length c)
    lines.append(
        f'<path d="M {lx:.1f} {ty:.1f} C {lx + 30:.1f} {ty + 92:.1f}, {rx - 30:.1f} {ty + 92:.1f}, {rx:.1f} {ty:.1f}" '
        f'stroke="{PURPLE}" stroke-width="3.2" fill="none" stroke-dasharray="7,4"/>'
    )

    # Junction nodes
    for jx in (lx, rx):
        lines.append(f'<circle cx="{jx:.1f}" cy="{ty:.1f}" r="12" fill="{INK}"/>')
        lines.append(
            _text(jx, ty + 4, "J", size=10.5, weight="700", fill=BG, anchor="middle", cls="mono")
        )

    # Chain badges
    lines.append(
        f'<rect x="640" y="118" width="88" height="22" rx="11" fill="{TEAL_LIGHT}" stroke="{TEAL}"/>'
    )
    lines.append(
        _text(684, 133, "length b", size=10.5, weight="700", fill=TEAL, anchor="middle", cls="mono")
    )

    lines.append(
        f'<rect x="634" y="185" width="100" height="22" rx="11" fill="{RED_LIGHT}" stroke="{RED}"/>'
    )
    lines.append(
        _text(684, 200, "length a", size=10.5, weight="700", fill=RED, anchor="middle", cls="mono")
    )

    lines.append(
        f'<rect x="640" y="252" width="88" height="22" rx="11" fill="{PURPLE_LIGHT}" stroke="{PURPLE}"/>'
    )
    lines.append(
        _text(
            684, 267, "length c", size=10.5, weight="700", fill=PURPLE, anchor="middle", cls="mono"
        )
    )

    lines.append(
        _text(
            684,
            296,
            "Arm a is in both smallest rings  ⟺  a < b  ∧  a < c",
            size=10.8,
            weight="700",
            fill=INK,
            anchor="middle",
        )
    )
    lines.append(
        _text(
            684,
            314,
            "1 stack cannot compare 3 arbitrary lengths in lockstep",
            size=10.2,
            fill=RED,
            anchor="middle",
        )
    )
    return _svg_close(lines)


def make_toolkit_divergences() -> str:
    w, h = 920, 478
    lines = _svg_open(w, h, "7-toolkit accept rates and silent divergences")
    lines.append(
        _text(
            28,
            34,
            "Accept Rates and Silent Divergences Across Seven SMILES Parsers",
            size=15.5,
            weight="700",
        )
    )
    lines.append(
        _text(
            28,
            54,
            "Accept rates vary widely on curated and unique fuzz inputs; silent divergences hit "
            "malformed SMILES, real stereo centers, and tmQMg metals.",
            size=11.0,
            fill=MUTED,
        )
    )

    # Left panel: Grouped horizontal bars (accept rates %)
    lines.append(_text(28, 84, "A. ACCEPT RATE (%) BY PARSER", size=10.5, weight="700", fill=MUTED))
    # Legend
    lines.append(f'<rect x="234" y="74" width="12" height="10" rx="2" fill="{BLUE}"/>')
    lines.append(_text(250, 83, "Curated (105)", size=10, fill=INK))
    lines.append(f'<rect x="330" y="74" width="12" height="10" rx="2" fill="{AMBER}"/>')
    lines.append(_text(346, 83, "Fuzz unique (1K)", size=10, fill=INK))

    parsers = [
        ("OpenBabel", 93.3, 86.5),
        ("OpenChemLib", 90.5, 80.6),
        ("Chython", 85.7, 79.9),
        ("Indigo", 65.7, 34.4),
        ("RDKit", 65.7, 34.8),
        ("PySMILES", 58.1, 41.0),
        ("SELFIES*", 57.1, 40.0),
        ("Ref (strict)", 51.4, 22.4),
    ]
    bx0 = 114.0
    bw_max = 276.0
    for idx, (label, cur, fuz) in enumerate(parsers):
        y = 100 + idx * 31
        lines.append(_text(bx0 - 8, y + 14, label, size=10.8, weight="600", fill=INK, anchor="end"))
        # Background track
        lines.append(
            f'<rect x="{bx0}" y="{y + 1}" width="{bw_max}" height="10" rx="2" fill="{GRID}"/>'
        )
        lines.append(
            f'<rect x="{bx0}" y="{y + 13}" width="{bw_max}" height="10" rx="2" fill="{GRID}"/>'
        )
        cw = bw_max * (cur / 100.0)
        fw = bw_max * (fuz / 100.0)
        lines.append(
            f'<rect x="{bx0}" y="{y + 1}" width="{cw:.1f}" height="10" rx="2" fill="{BLUE}"/>'
        )
        lines.append(
            f'<rect x="{bx0}" y="{y + 13}" width="{fw:.1f}" height="10" rx="2" fill="{AMBER}"/>'
        )
        lines.append(_text(bx0 + cw + 5, y + 10, f"{cur:.1f}%", size=9.2, fill=BLUE, cls="mono"))
        lines.append(_text(bx0 + fw + 5, y + 22, f"{fuz:.1f}%", size=9.2, fill=AMBER, cls="mono"))

    lines.append(
        _text(
            28,
            364,
            "Curated includes 51/105 invalid inputs (higher = more permissive).",
            size=9.2,
            fill=MUTED,
        )
    )
    lines.append(_text(28, 378, "*SELFIES run with strict=False round-trip.", size=9.2, fill=MUTED))

    # Right panel: Silent divergence % across 8 suites
    rx0 = 582.0
    rw_max = 276.0
    lines.append(_text(468, 84, "B. SILENT DIVERGENCE (%)", size=10.5, weight="700", fill=MUTED))
    lines.append(f'<rect x="698" y="74" width="12" height="10" rx="2" fill="{RED}"/>')
    lines.append(_text(714, 83, "Formula (6 kits)", size=10, fill=INK))
    lines.append(f'<rect x="802" y="74" width="12" height="10" rx="2" fill="{PURPLE}"/>')
    lines.append(_text(818, 83, "InChI (4)", size=10, fill=INK))

    suites = [
        ("tmQMg (10K)", 36.3, 67.2),
        ("Template fuzz (1K)", 32.1, 24.4),
        ("Curated (105)", 11.4, 12.4),
        ("COCONUT (10K)", 0.0, 3.0),
        ("PubChem k≥8 (10K)", 0.2, 1.9),
        ("PubChem 100K (10K)", 0.1, 0.7),
        ("CycPeptMPDB (7,451)", 0.0, 0.0),
        ("GDB-17 (10K)", 0.01, 0.0),
    ]
    # Scale to max 70%
    max_pct = 70.0
    for idx, (label, f_pct, i_pct) in enumerate(suites):
        y = 100 + idx * 31
        lines.append(_text(rx0 - 8, y + 14, label, size=9.9, weight="600", fill=INK, anchor="end"))
        lines.append(
            f'<rect x="{rx0}" y="{y + 1}" width="{rw_max}" height="10" rx="2" fill="{GRID}"/>'
        )
        lines.append(
            f'<rect x="{rx0}" y="{y + 13}" width="{rw_max}" height="10" rx="2" fill="{GRID}"/>'
        )
        fw = max(0.0, rw_max * (f_pct / max_pct))
        iw = max(0.0, rw_max * (i_pct / max_pct))
        if fw > 0:
            lines.append(
                f'<rect x="{rx0}" y="{y + 1}" width="{max(1.5, fw):.1f}" height="10" rx="2" fill="{RED}"/>'
            )
        if iw > 0:
            lines.append(
                f'<rect x="{rx0}" y="{y + 13}" width="{max(1.5, iw):.1f}" height="10" rx="2" fill="{PURPLE}"/>'
            )
        f_txt = f"{f_pct:.2f}%" if 0 < f_pct < 0.05 else f"{f_pct:.1f}%"
        lines.append(
            _text(
                rx0 + (max(1.5, fw) if fw > 0 else 0) + 5,
                y + 10,
                f_txt,
                size=9.0,
                fill=RED if f_pct else SUBTLE,
                cls="mono",
            )
        )
        lines.append(
            _text(
                rx0 + (max(1.5, iw) if iw > 0 else 0) + 5,
                y + 22,
                f"{i_pct:.1f}%",
                size=9.0,
                fill=PURPLE if i_pct else SUBTLE,
                cls="mono",
            )
        )

    lines.append(
        _text(
            468,
            364,
            "Excludes OCL D/T isotope symbols (PubChem, COCONUT).",
            size=9.2,
            fill=MUTED,
        )
    )
    lines.append(
        _text(
            468,
            378,
            "0.0% at n=10K bounds true rate <0.04% (95% Wilson CI).",
            size=9.2,
            fill=MUTED,
        )
    )

    # Bottom callout: verified witnesses
    lines.append(
        f'<rect x="28" y="394" width="864" height="66" rx="8" fill="{SLATE_LIGHT}" stroke="{BORDER}"/>'
    )
    lines.append(_text(44, 413, "Same malformed input:", size=9.8, weight="700", fill=MUTED))
    lines.append(_text(172, 413, "C-1CCC=1", size=10.6, weight="700", fill=INK, cls="mono"))
    lines.append(
        _text(
            238,
            413,
            "→  RDKit/Chython/OCL: C4H8  •  OpenBabel: C4H6  •  Indigo/PySMILES/SELFIES: reject   "
            "(C/1CCCCCCC/C=C/1: /b2-1- vs /b2-1+ vs dropped)",
            size=9.2,
            fill=INK,
        )
    )
    lines.append(
        _text(
            44,
            432,
            "Valid-input bugs: Chython 3.9 /t stereo on 3.9% of chiral COCONUT (296/7,629) & "
            "10.8% of chiral PubChem cages (182/1,691)  •  Indigo 1.49.0 on 3.2% of CycPeptMPDB (239/7,451)",
            size=9.0,
            fill=RED,
            weight="600",
        )
    )
    lines.append(
        _text(
            44,
            449,
            "OpenBabel 3.1.1.23: [C+0]→+1, [C-0]→-1  •  OpenChemLib 9.26.0: drops H on [HH], adds H on [Al]  •  "
            "COCONUT: 1 RDKit sulfoxide + 2 aziridine /t splits",
            size=9.0,
            fill=MUTED,
            weight="600",
        )
    )
    return _svg_close(lines)


def _draw_ring_arc_strip(
    lines: list[str],
    smiles: str,
    x0: float,
    y_text: float,
    char_w: float,
    title: str,
    stats: str,
    accent: str,
    max_arc_h: float,
) -> None:
    lines.append(_text(x0, y_text - max_arc_h - 14, title, size=11.5, weight="700", fill=INK))
    lines.append(
        _text(
            x0 + 148,
            y_text - max_arc_h - 14,
            stats,
            size=10.8,
            weight="600",
            fill=accent,
            cls="mono",
        )
    )

    # Parse ring-closure digit pairs (single-digit 1..9 used in both GuacaMol strings)
    open_pos: dict[str, int] = {}
    pairs: list[tuple[str, int, int]] = []
    for idx, ch in enumerate(smiles):
        if ch.isdigit():
            if ch in open_pos:
                pairs.append((ch, open_pos.pop(ch), idx))
            else:
                open_pos[ch] = idx

    # Arc colors
    arc_palette = [BLUE, RED, AMBER, PURPLE, TEAL, "#db2777"]
    max_dist = max((b - a for _, a, b in pairs), default=1)
    y_base = y_text - 14
    for p_idx, (_lbl, a, b) in enumerate(pairs):
        xa = x0 + (a + 0.5) * char_w
        xb = x0 + (b + 0.5) * char_w
        dist = b - a
        arc_h = 10.0 + (max_arc_h - 10.0) * (dist / max_dist) ** 0.72
        col = arc_palette[p_idx % len(arc_palette)]
        lines.append(
            f'<path d="M {xa:.1f} {y_base:.1f} C {xa:.1f} {y_base - arc_h:.1f}, '
            f'{xb:.1f} {y_base - arc_h:.1f}, {xb:.1f} {y_base:.1f}" '
            f'fill="none" stroke="{col}" stroke-width="2.1" stroke-opacity="0.88"/>'
        )
        lines.append(f'<circle cx="{xa:.1f}" cy="{y_base:.1f}" r="2.2" fill="{col}"/>')
        lines.append(f'<circle cx="{xb:.1f}" cy="{y_base:.1f}" r="2.2" fill="{col}"/>')

    # Render monospace characters at exact fixed advance so arcs align to digits
    for idx, ch in enumerate(smiles):
        cx = x0 + (idx + 0.5) * char_w
        col = RED if ch.isdigit() else INK
        wt = "700" if ch.isdigit() else "400"
        lines.append(
            _text(cx, y_text, ch, size=10.2, weight=wt, fill=col, anchor="middle", cls="mono")
        )


def make_working_memory_corpora() -> str:
    w, h = 920, 560
    lines = _svg_open(w, h, "Multi-corpus working memory and ring-closure arc diagram")
    lines.append(
        _text(
            28,
            34,
            "Effective Working Memory by Traversal Order (k_eff, d_max, Ring Span)",
            size=15.5,
            weight="700",
        )
    )
    lines.append(
        _text(
            28,
            54,
            "7 real corpora (177.6M scanned, 2.68M re-serializations; 0 min_cutwidth failures). "
            "OpenEye (PubChem) and ChemAxon (GDB-17) start tighter than RDKit (GuacaMol).",
            size=10.4,
            fill=MUTED,
        )
    )

    # Legend
    lx = 28
    for col, lbl in ((MUTED, "Input order"), (AMBER, "Random DFS"), (TEAL, "min_cutwidth DFS")):
        lines.append(f'<rect x="{lx}" y="68" width="12" height="10" rx="2" fill="{col}"/>')
        lines.append(_text(lx + 17, 77, lbl, size=10.5, weight="600", fill=INK))
        lx += 126

    # Top left chart: Mean k_eff across 7 corpora
    corpora_k = [
        ("GuacaMol", 2.58, 2.14, 1.61),
        ("COCONUT", 2.75, 2.44, 1.86),
        ("PubChem", 1.44, 1.89, 1.41),
        ("GDB-17", 1.81, 1.88, 1.69),
        ("tmQMg*", 3.66, 3.59, 2.96),
        ("ChEMBL", 2.51, 2.64, 2.16),
        ("CycPept", 2.03, 2.19, 1.97),
    ]
    lines.append(
        _text(28, 108, "A. MEAN PEAK OPEN RINGS (k_eff)", size=10.5, weight="700", fill=MUTED)
    )
    x_base_a, y_bot, chart_h, max_k = 56.0, 278.0, 148.0, 4.2
    for tick in (0, 1, 2, 3, 4):
        ty = y_bot - chart_h * (tick / max_k)
        lines.append(
            f'<line x1="{x_base_a}" y1="{ty:.1f}" x2="438" y2="{ty:.1f}" stroke="{GRID}" stroke-width="1"/>'
        )
        lines.append(
            _text(x_base_a - 6, ty + 3.5, str(tick), size=9.5, fill=MUTED, anchor="end", cls="mono")
        )

    grp_w = 54.0
    bw = 13.0
    for idx, (lbl, v_in, v_rn, v_mc) in enumerate(corpora_k):
        gx = x_base_a + 6 + idx * grp_w
        for bi, (val, col) in enumerate(((v_in, MUTED), (v_rn, AMBER), (v_mc, TEAL))):
            bh = chart_h * (val / max_k)
            bx = gx + bi * (bw + 2)
            lines.append(
                f'<rect x="{bx:.1f}" y="{y_bot - bh:.1f}" width="{bw}" height="{bh:.1f}" rx="2" fill="{col}"/>'
            )
        lines.append(_text(gx + 21, y_bot + 15, lbl, size=8.4, fill=INK, anchor="middle"))

    # Top right chart: Max branch depth (d_max) across 7 corpora
    corpora_d = [
        ("GuacaMol", 11, 15, 3),
        ("COCONUT", 38, 56, 4),
        ("PC 100K", 33, 58, 5),
        ("PC k≥8", 78, 52, 4),
        ("GDB-17", 4, 6, 2),
        ("tmQMg*", 7, 11, 3),
        ("CycPept", 5, 24, 3),
    ]
    lines.append(
        _text(476, 108, "B. MAX BRANCH DEPTH (d_max)", size=10.5, weight="700", fill=MUTED)
    )
    x_base_b, max_d = 504.0, 82.0
    for tick in (0, 20, 40, 60, 80):
        ty = y_bot - chart_h * (tick / max_d)
        lines.append(
            f'<line x1="{x_base_b}" y1="{ty:.1f}" x2="892" y2="{ty:.1f}" stroke="{GRID}" stroke-width="1"/>'
        )
        lines.append(
            _text(x_base_b - 6, ty + 3.5, str(tick), size=9.5, fill=MUTED, anchor="end", cls="mono")
        )

    for idx, (lbl, v_in, v_rn, v_mc) in enumerate(corpora_d):
        gx = x_base_b + 6 + idx * grp_w
        for bi, (val, col) in enumerate(((v_in, MUTED), (v_rn, AMBER), (v_mc, TEAL))):
            bh = chart_h * (val / max_d)
            bx = gx + bi * (bw + 2)
            lines.append(
                f'<rect x="{bx:.1f}" y="{y_bot - bh:.1f}" width="{bw}" height="{bh:.1f}" rx="2" fill="{col}"/>'
            )
            if bi == 2:
                lines.append(
                    _text(
                        bx + bw / 2,
                        y_bot - bh - 4,
                        str(val),
                        size=8.6,
                        weight="700",
                        fill=TEAL,
                        anchor="middle",
                        cls="mono",
                    )
                )
        lines.append(_text(gx + 21, y_bot + 15, lbl, size=8.4, fill=INK, anchor="middle"))

    lines.append(
        _text(
            28,
            308,
            "*tmQMg after dative-to-single conversion (73,410 parsed). "
            "Panel A shows ChEMBL rings; Panel B swaps in PubChem k≥8 tail to show extreme d_max.",
            size=9.2,
            fill=MUTED,
        )
    )

    # Bottom panel: Ring-closure arc diagram for GuacaMol example
    lines.append(
        f'<rect x="28" y="324" width="864" height="214" rx="10" fill="{SLATE_LIGHT}" stroke="{BORDER}"/>'
    )
    lines.append(
        _text(
            44,
            346,
            "C. RING-CLOSURE ARC DIAGRAM ON A REAL GUACAMOL DRUG MOLECULE",
            size=10.5,
            weight="700",
            fill=MUTED,
        )
    )

    in_smi = "CCN1CCC2(CCN(c3cncc(-c4cn(-c5cc(C(=O)N=c6cc(C(C)(C)C)o[nH]6)ccc5C)nn4)c3)C2)C1"
    mc_smi = "CCN1CCC2(C1)CCN(C2)c1cncc(c1)-c1cn(nn1)-c1cc(ccc1C)C(=O)N=c1cc(o[nH]1)C(C)(C)C"
    char_w = 10.4
    _draw_ring_arc_strip(
        lines,
        in_smi,
        46.0,
        438.0,
        char_w,
        "RDKit canonical input",
        "k_eff = 6   d_max = 7   span = 38 atoms",
        RED,
        58.0,
    )
    lines.append(f'<line x1="44" y1="454" x2="876" y2="454" stroke="{BORDER}" stroke-width="1"/>')
    _draw_ring_arc_strip(
        lines,
        mc_smi,
        46.0,
        522.0,
        char_w,
        "min_cutwidth DFS",
        "k_eff = 2   d_max = 1   span = 5 atoms",
        TEAL,
        36.0,
    )
    return _svg_close(lines)


def make_mask_rollouts() -> str:
    w, h = 880, 362
    lines = _svg_open(w, h, "Incremental mask random rollout validity")
    lines.append(
        _text(
            28,
            34,
            "Uniform Random Rollouts (n = 10,000, max_len = 30): Aromatic vs. Kekulé Mode",
            size=15.0,
            weight="700",
        )
    )
    lines.append(
        _text(
            28,
            54,
            "With aromatic tokens, local checks hit 98.8% valence validity but 2.3% full validity. "
            "Explicit double bonds in Kekulé mode reach 98.9% all_ok.",
            size=10.8,
            fill=MUTED,
        )
    )

    # Legend
    lx = 28
    for col, lbl in ((BLUE, "syntax%"), (AMBER, "valence%"), (TEAL, "all_ok%")):
        lines.append(f'<rect x="{lx}" y="68" width="12" height="10" rx="2" fill="{col}"/>')
        lines.append(_text(lx + 17, 77, lbl, size=10.5, weight="600", fill=INK))
        lx += 96

    configs = [
        ("unconstrained", 29.4, 0.2, 0.0),
        ("syntax", 89.8, 1.3, 0.1),
        ("+ring_bal", 62.6, 1.1, 0.1),
        ("+simple", 61.0, 1.2, 0.1),
        ("+valence", 71.9, 9.3, 1.7),
        ("+val+budget", 98.9, 98.8, 2.3),
        ("kekule+val+bud", 99.0, 98.9, 98.9),
    ]
    x0, y_bot, ch = 58.0, 278.0, 176.0
    for tick in (0, 25, 50, 75, 100):
        ty = y_bot - ch * (tick / 100.0)
        lines.append(
            f'<line x1="{x0}" y1="{ty:.1f}" x2="848" y2="{ty:.1f}" stroke="{GRID}" stroke-width="1"/>'
        )
        lines.append(
            _text(x0 - 8, ty + 3.5, f"{tick}%", size=9.5, fill=MUTED, anchor="end", cls="mono")
        )

    grp_w = 111.0
    bw = 23.0
    for idx, (lbl, s_p, v_p, a_p) in enumerate(configs):
        gx = x0 + 18 + idx * grp_w
        if idx == 5:
            # Highlight aromatic kekulization failures
            lines.append(
                f'<rect x="{gx - 6:.1f}" y="84" width="84" height="202" rx="6" '
                f'fill="{RED_LIGHT}" fill-opacity="0.38" stroke="{RED}" stroke-width="1" stroke-dasharray="4,3"/>'
            )
        if idx == 6:
            lines.append(
                f'<rect x="{gx - 6:.1f}" y="84" width="84" height="202" rx="6" '
                f'fill="{TEAL_LIGHT}" fill-opacity="0.45" stroke="{TEAL}" stroke-width="1.2"/>'
            )
        for bi, (val, col) in enumerate(((s_p, BLUE), (v_p, AMBER), (a_p, TEAL))):
            bh = ch * (val / 100.0)
            bx = gx + bi * (bw + 3)
            lines.append(
                f'<rect x="{bx:.1f}" y="{y_bot - bh:.1f}" width="{bw}" height="{bh:.1f}" rx="2" fill="{col}"/>'
            )
            if val >= 2.0 or (idx in (5, 6) and bi == 2):
                lines.append(
                    _text(
                        bx + bw / 2,
                        y_bot - bh - 4,
                        f"{val:.0f}" if val in (0.0, 100.0) else f"{val:.1f}",
                        size=8.3,
                        weight="700" if idx in (5, 6) and bi == 2 else "400",
                        fill=RED if (idx == 5 and bi == 2) else col,
                        anchor="middle",
                        cls="mono",
                    )
                )
        lines.append(
            _text(gx + 36, y_bot + 18, lbl, size=9.8, weight="600", fill=INK, anchor="middle")
        )

    lines.append(
        _text(
            667,
            318,
            "2.3% all_ok (aromatic)",
            size=9.5,
            weight="700",
            fill=RED,
            anchor="middle",
        )
    )
    lines.append(
        _text(
            778,
            318,
            "Kekulé mode",
            size=9.8,
            weight="700",
            fill=TEAL,
            anchor="middle",
        )
    )
    lines.append(
        _text(
            28,
            346,
            "Note: identical p_stop = 0.25 across all rows; replay speed (0.0167 ms/token) uses a 53-token atom vocab (45 in Kekulé mode).",
            size=9.5,
            fill=MUTED,
        )
    )
    return _svg_close(lines)


def _visit_color(step: int, max_step: int = 40) -> str:
    """Smooth blue -> teal -> amber -> red ramp for DFS visit index."""
    stops = [
        (0.00, (29, 78, 216)),  # #1d4ed8 deep blue
        (0.35, (13, 148, 136)),  # #0d9488 teal
        (0.70, (217, 119, 6)),  # #d97706 amber
        (1.00, (220, 38, 38)),  # #dc2626 crimson
    ]
    t = max(0.0, min(1.0, step / max(1, max_step)))
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t <= t1:
            f = (t - t0) / max(1e-9, t1 - t0)
            r = round(c0[0] + (c1[0] - c0[0]) * f)
            g = round(c0[1] + (c1[1] - c0[1]) * f)
            b = round(c0[2] + (c1[2] - c0[2]) * f)
            return f"#{r:02x}{g:02x}{b:02x}"
    return "#dc2626"


# Verified CoordGen 2D layout for GuacaMol example:
#   input:        CCN1CCC2(CCN(c3cncc(-c4cn(-c5cc(C(=O)N=c6cc(C(C)(C)C)o[nH]6)ccc5C)nn4)c3)C2)C1
#   min_cutwidth: CCN1CCC2(C1)CCN(C2)c1cncc(c1)-c1cn(nn1)-c1cc(ccc1C)C(=O)N=c1cc(o[nH]1)C(C)(C)C
_MOL_COORDS: list[tuple[float, float]] = [
    (-8.485, 3.391),
    (-7.490, 3.492),
    (-6.905, 2.681),
    (-7.217, 1.731),
    (-6.410, 1.141),
    (-5.599, 1.726),
    (-4.789, 2.311),
    (-3.981, 1.720),
    (-4.294, 0.770),
    (-3.709, -0.041),
    (-4.119, -0.953),
    (-3.533, -1.764),
    (-2.539, -1.663),
    (-2.129, -0.750),
    (-1.134, -0.649),
    (-0.467, -1.394),
    (0.447, -0.991),
    (1.312, -1.494),
    (2.180, -0.996),
    (3.044, -1.499),
    (3.912, -1.002),
    (3.915, -0.002),
    (4.776, -1.505),
    (5.644, -1.008),
    (5.751, -0.014),
    (6.730, 0.190),
    (7.140, 1.102),
    (6.228, 1.512),
    (7.039, 2.097),
    (8.135, 1.203),
    (7.227, -0.677),
    (6.556, -1.418),
    (3.040, -2.499),
    (2.173, -2.996),
    (1.308, -2.494),
    (0.441, -2.991),
    (0.346, 0.004),
    (-0.631, 0.215),
    (-2.714, 0.061),
    (-5.294, 0.774),
    (-5.905, 2.678),
]
_MOL_SYMBOLS: list[str] = [
    "C",
    "C",
    "N",
    "C",
    "C",
    "C",
    "C",
    "C",
    "N",
    "C",
    "C",
    "N",
    "C",
    "C",
    "C",
    "C",
    "N",
    "C",
    "C",
    "C",
    "C",
    "O",
    "N",
    "C",
    "C",
    "C",
    "C",
    "C",
    "C",
    "C",
    "O",
    "N",
    "C",
    "C",
    "C",
    "C",
    "N",
    "N",
    "C",
    "C",
    "C",
]
_MOL_BONDS: list[tuple[int, int, int]] = [
    (0, 1, 1),
    (1, 2, 1),
    (2, 3, 1),
    (3, 4, 1),
    (4, 5, 1),
    (5, 6, 1),
    (6, 7, 1),
    (7, 8, 1),
    (8, 9, 1),
    (9, 10, 0),
    (10, 11, 0),
    (11, 12, 0),
    (12, 13, 0),
    (13, 14, 1),
    (14, 15, 0),
    (15, 16, 0),
    (16, 17, 1),
    (17, 18, 0),
    (18, 19, 0),
    (19, 20, 1),
    (20, 21, 2),
    (20, 22, 1),
    (22, 23, 2),
    (23, 24, 0),
    (24, 25, 0),
    (25, 26, 1),
    (26, 27, 1),
    (26, 28, 1),
    (26, 29, 1),
    (25, 30, 0),
    (30, 31, 0),
    (19, 32, 0),
    (32, 33, 0),
    (33, 34, 0),
    (34, 35, 1),
    (16, 36, 0),
    (36, 37, 0),
    (13, 38, 0),
    (8, 39, 1),
    (5, 40, 1),
    (40, 2, 1),
    (39, 5, 1),
    (38, 9, 0),
    (37, 14, 0),
    (34, 17, 0),
    (31, 23, 0),
]
_MC_VISIT: list[int] = [
    0,
    1,
    2,
    3,
    4,
    5,
    7,
    8,
    9,
    11,
    12,
    13,
    14,
    15,
    17,
    18,
    19,
    22,
    23,
    24,
    29,
    30,
    31,
    32,
    33,
    34,
    37,
    38,
    39,
    40,
    35,
    36,
    25,
    26,
    27,
    28,
    20,
    21,
    16,
    10,
    6,
]
_IN_RING_PAIRS: list[tuple[str, int, int, int]] = [
    ("6", 23, 31, 8),
    ("5", 17, 34, 17),
    ("4", 14, 37, 23),
    ("3", 9, 38, 29),
    ("2", 5, 39, 34),
    ("1", 2, 40, 38),
]
_MC_RING_PAIRS: list[tuple[str, int, int, int]] = [
    ("1", 2, 40, 4),
    ("2", 5, 39, 5),
    ("1", 9, 38, 5),
    ("1", 14, 37, 4),
    ("1", 17, 34, 5),
    ("1", 23, 31, 4),
]


def _draw_2d_mol_panel(
    lines: list[str],
    y_top: float,
    panel_h: float,
    title: str,
    stats: str,
    stats_color: str,
    visit_order: list[int],
    ring_pairs: list[tuple[str, int, int, int]],
) -> None:
    lines.append(
        f'<rect x="24" y="{y_top:.1f}" width="872" height="{panel_h:.1f}" '
        f'rx="10" fill="{SLATE_LIGHT}" stroke="{BORDER}"/>'
    )
    lines.append(_text(42, y_top + 24, title, size=12.5, weight="700", fill=INK))
    lines.append(
        _text(
            878,
            y_top + 24,
            stats,
            size=10.8,
            weight="600",
            fill=stats_color,
            anchor="end",
            cls="mono",
        )
    )

    # Fit 41-atom CoordGen coordinates cleanly inside the panel
    xs = [c[0] for c in _MOL_COORDS]
    ys = [c[1] for c in _MOL_COORDS]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    pad_x = 58.0
    pad_top = 46.0
    pad_bot = 28.0
    avail_w = 872.0 - 2 * pad_x
    avail_h = panel_h - pad_top - pad_bot
    scale = min(avail_w / (max_x - min_x), avail_h / (max_y - min_y))
    cx_mol = (min_x + max_x) / 2.0
    cy_mol = (min_y + max_y) / 2.0
    cx_svg = 24.0 + 436.0
    cy_svg = y_top + pad_top + avail_h / 2.0

    def pt(idx: int) -> tuple[float, float]:
        mx, my = _MOL_COORDS[idx]
        return cx_svg + (mx - cx_mol) * scale, cy_svg - (my - cy_mol) * scale

    arc_palette = [BLUE, RED, AMBER, PURPLE, TEAL, "#db2777"]
    ring_edge_color: dict[tuple[int, int], tuple[str, str, int]] = {}
    for p_idx, (lbl, u, v, span) in enumerate(ring_pairs):
        key = (min(u, v), max(u, v))
        ring_edge_color[key] = (arc_palette[p_idx % len(arc_palette)], lbl, span)

    # Draw standard bonds first
    for u, v, order in _MOL_BONDS:
        key = (min(u, v), max(u, v))
        if key in ring_edge_color:
            continue
        x1, y1 = pt(u)
        x2, y2 = pt(v)
        if order == 2:
            dx, dy = x2 - x1, y2 - y1
            length = max(1e-6, math.hypot(dx, dy))
            nx, ny = -dy / length * 2.5, dx / length * 2.5
            lines.append(
                f'<line x1="{x1 + nx:.1f}" y1="{y1 + ny:.1f}" x2="{x2 + nx:.1f}" y2="{y2 + ny:.1f}" '
                f'stroke="#64748b" stroke-width="1.8" stroke-linecap="round"/>'
            )
            lines.append(
                f'<line x1="{x1 - nx:.1f}" y1="{y1 - ny:.1f}" x2="{x2 - nx:.1f}" y2="{y2 - ny:.1f}" '
                f'stroke="#64748b" stroke-width="1.8" stroke-linecap="round"/>'
            )
        elif order == 0:
            lines.append(
                f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                f'stroke="#64748b" stroke-width="2.0" stroke-linecap="round"/>'
            )
        else:
            lines.append(
                f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                f'stroke="#94a3b8" stroke-width="2.0" stroke-linecap="round"/>'
            )

    # Draw highlighted ring-closure bonds first (matching arc diagram colors)
    ring_pills: list[tuple[float, float, str, str]] = []
    for (u, v), (col, lbl, _span) in ring_edge_color.items():
        x1, y1 = pt(u)
        x2, y2 = pt(v)
        lines.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{col}" stroke-width="4.4" stroke-dasharray="5,3" stroke-linecap="round"/>'
        )
        ring_pills.append(((x1 + x2) / 2.0, (y1 + y2) / 2.0, col, lbl))

    # Build adjacency list so heteroatom N/O labels pick the widest open angular gap
    adj_pts: list[list[tuple[float, float]]] = [[] for _ in range(len(_MOL_COORDS))]
    for u, v, _order in _MOL_BONDS:
        adj_pts[u].append(pt(v))
        adj_pts[v].append(pt(u))

    # Draw numbered, color-ramped atoms (radius 9.8 keeps crisp gaps at min_dist=1.0 -> ~34px)
    r = 9.8
    for idx in range(len(_MOL_COORDS)):
        px, py = pt(idx)
        step = visit_order[idx]
        fill_c = _visit_color(step, 40)
        sym = _MOL_SYMBOLS[idx]
        lines.append(
            f'<circle cx="{px:.1f}" cy="{py:.1f}" r="{r:.1f}" fill="{fill_c}" '
            f'stroke="{BG}" stroke-width="1.4"/>'
        )
        lines.append(
            _text(
                px,
                py + 3.0,
                str(step),
                size=8.1,
                weight="700",
                fill=BG,
                anchor="middle",
                cls="mono",
            )
        )
        if sym != "C":
            angles = sorted(math.atan2(ny - py, nx - px) for nx, ny in adj_pts[idx])
            best_ang = -math.pi / 4.0
            best_gap = -1.0
            for ai in range(len(angles)):
                a0 = angles[ai]
                a1 = angles[(ai + 1) % len(angles)]
                gap = (a1 - a0) % (2.0 * math.pi)
                if gap == 0.0:
                    gap = 2.0 * math.pi
                if gap > best_gap:
                    best_gap = gap
                    best_ang = a0 + gap / 2.0
            dist = r + 6.0
            tx = px + math.cos(best_ang) * dist
            ty = py + math.sin(best_ang) * dist + 2.5
            lines.append(
                _text(tx, ty, sym, size=7.2, weight="700", fill=INK, anchor="middle", cls="sans")
            )

    # Draw ring-closure pills LAST so neighboring atom circles never clip them
    for mx, my, col, lbl in ring_pills:
        lines.append(
            f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="5.6" fill="{BG}" stroke="{col}" stroke-width="1.5"/>'
        )
        lines.append(
            _text(mx, my + 2.5, lbl, size=6.9, weight="700", fill=col, anchor="middle", cls="mono")
        )


def make_traversal_2d_comparison() -> str:
    w, h = 920, 680
    lines = _svg_open(
        w, h, "2D molecular traversal order comparison: RDKit canonical vs min_cutwidth DFS"
    )
    lines.append(
        _text(
            28,
            34,
            "Same 2D Molecule, Two DFS Visit Orders (Step 0 to Step 40)",
            size=16,
            weight="700",
        )
    )
    lines.append(
        _text(
            28,
            54,
            "Colors and numbers show when each atom is visited; dashed bonds mark ring closures "
            "(matching the arc colors in the figure above).",
            size=11.0,
            fill=MUTED,
        )
    )

    # Visit-order color bar legend
    lines.append(
        "<defs>"
        '<linearGradient id="visitRamp" x1="0%" y1="0%" x2="100%" y2="0%">'
        '<stop offset="0%" stop-color="#1d4ed8"/>'
        '<stop offset="35%" stop-color="#0d9488"/>'
        '<stop offset="70%" stop-color="#d97706"/>'
        '<stop offset="100%" stop-color="#dc2626"/>'
        "</linearGradient>"
        "</defs>"
    )
    lines.append(_text(28, 79, "Visit order:", size=10.2, weight="700", fill=MUTED))
    lines.append('<rect x="98" y="69" width="180" height="11" rx="5.5" fill="url(#visitRamp)"/>')
    lines.append(_text(98, 92, "0 (start)", size=8.8, fill=MUTED, cls="mono"))
    lines.append(_text(188, 92, "20", size=8.8, fill=MUTED, anchor="middle", cls="mono"))
    lines.append(_text(278, 92, "40 (end)", size=8.8, fill=MUTED, anchor="end", cls="mono"))

    lines.append(
        f'<line x1="330" y1="75" x2="366" y2="75" stroke="{BLUE}" stroke-width="4" stroke-dasharray="5,3"/>'
    )
    lines.append(
        _text(
            374,
            79,
            "Ring-closure bond (pill = SMILES ring digit; heteroatoms tagged N / O)",
            size=10.2,
            fill=MUTED,
        )
    )

    _draw_2d_mol_panel(
        lines,
        104.0,
        270.0,
        "A. RDKit canonical input traversal",
        "k_eff = 6   d_max = 7   span = 38 atoms   (spans: 8, 17, 23, 29, 34, 38)",
        RED,
        list(range(41)),
        _IN_RING_PAIRS,
    )
    _draw_2d_mol_panel(
        lines,
        390.0,
        270.0,
        "B. min_cutwidth DFS traversal",
        "k_eff = 2   d_max = 1   span = 5 atoms   (spans: 4, 5, 5, 4, 5, 4)",
        TEAL,
        _MC_VISIT,
        _MC_RING_PAIRS,
    )
    return _svg_close(lines)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    builders = {
        "chomsky_smiles_map.svg": make_chomsky_smiles_map,
        "treewidth_and_theta.svg": make_treewidth_and_theta,
        "toolkit_divergences.svg": make_toolkit_divergences,
        "working_memory_corpora.svg": make_working_memory_corpora,
        "mask_rollouts.svg": make_mask_rollouts,
        "traversal_2d_comparison.svg": make_traversal_2d_comparison,
    }
    for name, fn in builders.items():
        svg = fn()
        ET.fromstring(svg)  # Validate well-formed XML
        out_path = OUT_DIR / name
        out_path.write_text(svg, encoding="utf-8")
        print(f"wrote {out_path} ({len(svg):,} bytes)")


if __name__ == "__main__":
    main()
