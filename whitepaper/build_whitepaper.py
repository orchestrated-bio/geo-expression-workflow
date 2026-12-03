#!/usr/bin/env python3
"""Build DrugAdopt-themed SVG figures and the print-ready PDF of the white paper.

Reads primary data tables directly from the repository so figure values never drift from source files.
"""

from __future__ import annotations

import csv
import gzip
import html
import math
import pathlib
import random
import re
import shutil
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
WP_DIR = ROOT / "whitepaper"
IMG_DIR = WP_DIR / "images"
PREVIEW_DIR = WP_DIR / "preview"

FONT = "'Helvetica Neue', Helvetica, Arial, -apple-system, sans-serif"
C = {
    "paper": "#ffffff",
    "surface": "#f7f6f3",
    "surface_green": "#edf5f0",
    "surface_teal": "#eef5f6",
    "surface_warn": "#fdf3f1",
    "hairline": "#e5e3de",
    "axis": "#8a8378",
    "axis_light": "#b5afa3",
    "ink": "#1f1b16",
    "subtle": "#5e574c",
    "green": "#1b5e43",
    "green_mid": "#4b856b",
    "green_light": "#a7cab9",
    "teal": "#4c7d86",
    "teal_light": "#a9c5ca",
    "ochre": "#b8882b",
    "ochre_light": "#e3cfa4",
    "sienna": "#b05632",
    "error": "#ba4f36",
}


def esc(text: str) -> str:
    return html.escape(str(text), quote=True)


def svg_open(w: int, h: int, title: str, extra_style: str = "") -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" '
        f'width="{w}" height="{h}" role="img" aria-label="{esc(title)}">\n'
        f"<title>{esc(title)}</title>\n"
        f"<style>\n"
        f"  text {{ font-family: {FONT}; fill: {C['ink']}; }}\n"
        f"  .t-title {{ font-size: 16px; font-weight: 700; fill: {C['ink']}; }}\n"
        f"  .t-sub {{ font-size: 12.5px; font-weight: 400; fill: {C['subtle']}; }}\n"
        f"  .t-panel {{ font-size: 13.5px; font-weight: 700; fill: {C['ink']}; }}\n"
        f"  .t-label {{ font-size: 12px; font-weight: 600; fill: {C['ink']}; }}\n"
        f"  .t-muted {{ font-size: 11.5px; font-weight: 400; fill: {C['subtle']}; }}\n"
        f"  .t-tick {{ font-size: 11px; font-weight: 400; fill: {C['axis']}; }}\n"
        f"  .t-val {{ font-size: 11.5px; font-weight: 700; fill: {C['ink']}; }}\n"
        f"  .t-note {{ font-size: 11px; font-weight: 400; fill: {C['subtle']}; }}\n"
        f"  .t-kicker {{ font-size: 10px; font-weight: 700; letter-spacing: 0.08em; fill: {C['subtle']}; }}\n"
        f"  .ax {{ stroke: {C['axis']}; stroke-width: 1; fill: none; }}\n"
        f"  .grid {{ stroke: {C['hairline']}; stroke-width: 1; fill: none; }}\n"
        f"{extra_style}"
        f"</style>\n"
        f'<rect width="{w}" height="{h}" fill="{C["paper"]}"/>\n'
    )


def panel_head(x: float, y: float, letter: str, title: str) -> str:
    """Crisp separated panel letter ('A.') in DrugAdopt green followed by bold title."""
    return (
        f'<text x="{x}" y="{y}" style="font-size:13.5px;font-weight:700;fill:{C["green"]};">{esc(letter)}.</text>'
        f'<text x="{x + 22}" y="{y}" class="t-panel">{esc(title)}</text>'
    )


def arrow_h(x1: float, x2: float, y: float, col: str, sw: float = 1.6, dashed: bool = False) -> str:
    dash = ' stroke-dasharray="4 3"' if dashed else ""
    return (
        f'<line x1="{x1:.1f}" y1="{y:.1f}" x2="{x2 - 6:.1f}" y2="{y:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>'
        f'<polygon points="{x2:.1f},{y:.1f} {x2 - 7:.1f},{y - 4.2:.1f} {x2 - 7:.1f},{y + 4.2:.1f}" fill="{col}"/>'
    )


def mini_paper_data_icon(x: float, y: float) -> str:
    """Clean vector icon of a published paper (Methods) + sample table."""
    parts = [
        # Paper sheet (back-left)
        f'<rect x="{x}" y="{y}" width="58" height="72" rx="5" fill="#ffffff" stroke="{C["axis"]}" stroke-width="1.3"/>',
        f'<rect x="{x + 8}" y="{y + 9}" width="28" height="4.5" rx="1.5" fill="{C["ink"]}"/>',
        # Highlighted Methods band clearly visible above the overlapping card
        f'<rect x="{x + 7}" y="{y + 18}" width="44" height="14" rx="2.5" fill="{C["surface_green"]}" stroke="{C["green"]}" stroke-width="0.9"/>',
        f'<text x="{x + 29}" y="{y + 28}" text-anchor="middle" style="font-size:8px;font-weight:700;fill:{C["green"]};">Methods</text>',
        f'<line x1="{x + 8}" y1="{y + 40}" x2="{x + 38}" y2="{y + 40}" stroke="{C["axis_light"]}" stroke-width="2"/>',
        f'<line x1="{x + 8}" y1="{y + 48}" x2="{x + 34}" y2="{y + 48}" stroke="{C["axis_light"]}" stroke-width="2"/>',
        f'<line x1="{x + 8}" y1="{y + 56}" x2="{x + 32}" y2="{y + 56}" stroke="{C["axis_light"]}" stroke-width="2"/>',
        # Data table card (front-right, shifted lower so Methods is completely clear)
        f'<rect x="{x + 36}" y="{y + 34}" width="62" height="48" rx="5" fill="{C["surface"]}" stroke="{C["teal"]}" stroke-width="1.3"/>',
        f'<rect x="{x + 36}" y="{y + 34}" width="62" height="14" rx="5" fill="{C["teal"]}"/>',
        f'<rect x="{x + 36}" y="{y + 43}" width="62" height="5" fill="{C["teal"]}"/>',
        f'<text x="{x + 67}" y="{y + 44}" text-anchor="middle" style="font-size:8px;font-weight:700;fill:#ffffff;">GEO Counts</text>',
    ]
    for r in range(3):
        ry = y + 55 + r * 9.5
        col = C["error"] if r == 2 else C["green"]
        parts.append(f'<circle cx="{x + 46}" cy="{ry:.1f}" r="2.6" fill="{col}"/>')
        parts.append(f'<line x1="{x + 53}" y1="{ry:.1f}" x2="{x + 88}" y2="{ry:.1f}" stroke="{C["axis_light"]}" stroke-width="2"/>')
    return "".join(parts)


def mini_code_icon(x: float, y: float) -> str:
    """Clean vector icon of saved R/Python code + pinned version badge."""
    parts = [
        f'<rect x="{x}" y="{y}" width="84" height="68" rx="6" fill="{C["surface"]}" stroke="{C["green"]}" stroke-width="1.4"/>',
        # Window dots
        f'<circle cx="{x + 12}" cy="{y + 11}" r="2.3" fill="{C["axis_light"]}"/>',
        f'<circle cx="{x + 20}" cy="{y + 11}" r="2.3" fill="{C["axis_light"]}"/>',
        f'<circle cx="{x + 28}" cy="{y + 11}" r="2.3" fill="{C["axis_light"]}"/>',
        f'<line x1="{x}" y1="{y + 19}" x2="{x + 84}" y2="{y + 19}" stroke="{C["hairline"]}" stroke-width="1"/>',
        # Code lines
        f'<rect x="{x + 10}" y="{y + 27}" width="22" height="3.5" rx="1.5" fill="{C["green"]}"/>',
        f'<rect x="{x + 36}" y="{y + 27}" width="32" height="3.5" rx="1.5" fill="{C["axis_light"]}"/>',
        f'<rect x="{x + 16}" y="{y + 36}" width="44" height="3.5" rx="1.5" fill="{C["teal"]}"/>',
        f'<rect x="{x + 16}" y="{y + 45}" width="30" height="3.5" rx="1.5" fill="{C["axis_light"]}"/>',
        f'<rect x="{x + 10}" y="{y + 54}" width="48" height="3.5" rx="1.5" fill="{C["green_mid"]}"/>',
        # Re-run badge at corner
        f'<rect x="{x + 48}" y="{y + 52}" width="46" height="22" rx="11" fill="{C["green"]}"/>',
        f'<text x="{x + 71}" y="{y + 66}" text-anchor="middle" style="font-size:9px;font-weight:700;fill:#ffffff;">Re-run</text>',
    ]
    return "".join(parts)


def mini_four_plots(x: float, y: float) -> str:
    """Actual crisp miniature 2x2 thumbnails of read depth, PCA, volcano, and pathways."""
    pw, ph, g = 58, 38, 6
    parts = [
        f'<rect x="{x - 6}" y="{y - 6}" width="{pw * 2 + g + 12}" height="{ph * 2 + g + 12}" rx="8" fill="{C["surface"]}" stroke="{C["hairline"]}" stroke-width="1.2"/>',
    ]
    # 1. Read depth scatter (top-left)
    px, py = x, y
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="4" fill="#ffffff" stroke="{C["hairline"]}" stroke-width="1"/>')
    parts.append(f'<line x1="{px + 7}" y1="{py + 31}" x2="{px + 52}" y2="{py + 31}" stroke="{C["axis_light"]}" stroke-width="0.9"/>')
    parts.append(f'<line x1="{px + 7}" y1="{py + 8}" x2="{px + 7}" y2="{py + 31}" stroke="{C["axis_light"]}" stroke-width="0.9"/>')
    for dx, dy, col in [(15, 25, C["sienna"]), (24, 15, C["green"]), (33, 18, C["sienna"]), (41, 12, C["green"]), (47, 16, C["sienna"])]:
        parts.append(f'<circle cx="{px + dx}" cy="{py + dy}" r="2.2" fill="{col}"/>')
    parts.append(f'<text x="{px + 29}" y="{py + 36}" text-anchor="middle" style="font-size:6.5px;fill:{C["subtle"]};">Depth</text>')

    # 2. Paired PCA (top-right)
    px, py = x + pw + g, y
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="4" fill="#ffffff" stroke="{C["hairline"]}" stroke-width="1"/>')
    for y1, y2 in [(13, 10), (20, 18), (27, 26)]:
        parts.append(f'<line x1="{px + 14}" y1="{py + y1}" x2="{px + 44}" y2="{py + y2}" stroke="{C["axis_light"]}" stroke-width="1.1"/>')
        parts.append(f'<circle cx="{px + 14}" cy="{py + y1}" r="2.3" fill="{C["green"]}"/>')
        parts.append(f'<polygon points="{px + 44},{py + y2 - 2.6} {px + 46.6},{py + y2 + 2.2} {px + 41.4},{py + y2 + 2.2}" fill="{C["sienna"]}"/>')
    parts.append(f'<text x="{px + 29}" y="{py + 36}" text-anchor="middle" style="font-size:6.5px;fill:{C["subtle"]};">PCA</text>')

    # 3. Volcano plot (bottom-left)
    px, py = x, y + ph + g
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="4" fill="#ffffff" stroke="{C["hairline"]}" stroke-width="1"/>')
    parts.append(f'<line x1="{px + 6}" y1="{py + 28}" x2="{px + 52}" y2="{py + 28}" stroke="{C["axis_light"]}" stroke-width="0.8" stroke-dasharray="2 2"/>')
    for dx, dy, col in [
        (13, 11, C["teal"]), (17, 17, C["teal"]), (21, 23, C["teal"]), (25, 29, C["axis_light"]),
        (29, 30, C["axis_light"]), (33, 29, C["axis_light"]), (37, 22, C["sienna"]), (42, 16, C["sienna"]), (46, 12, C["sienna"]),
    ]:
        parts.append(f'<circle cx="{px + dx}" cy="{py + dy}" r="1.9" fill="{col}"/>')
    parts.append(f'<text x="{px + 29}" y="{py + 36}" text-anchor="middle" style="font-size:6.5px;fill:{C["subtle"]};">Volcano</text>')

    # 4. Pathway bars (bottom-right)
    px, py = x + pw + g, y + ph + g
    parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="4" fill="#ffffff" stroke="{C["hairline"]}" stroke-width="1"/>')
    parts.append(f'<line x1="{px + 28}" y1="{py + 6}" x2="{px + 28}" y2="{py + 30}" stroke="{C["axis"]}" stroke-width="0.9"/>')
    parts.append(f'<rect x="{px + 28}" y="{py + 8}" width="21" height="4" rx="1" fill="{C["green"]}"/>')
    parts.append(f'<rect x="{px + 28}" y="{py + 14}" width="16" height="4" rx="1" fill="{C["green"]}"/>')
    parts.append(f'<rect x="{px + 13}" y="{py + 20}" width="15" height="4" rx="1" fill="{C["teal"]}"/>')
    parts.append(f'<rect x="{px + 17}" y="{py + 26}" width="11" height="4" rx="1" fill="{C["teal"]}"/>')
    parts.append(f'<text x="{px + 29}" y="{py + 36}" text-anchor="middle" style="font-size:6.5px;fill:{C["subtle"]};">Pathways</text>')

    return "".join(parts)


def mini_scientist_icon(cx: float, cy: float) -> str:
    """Clean minimal scientist + check emblem."""
    return (
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="28" fill="{C["surface_green"]}" stroke="{C["green"]}" stroke-width="1.5"/>'
        f'<circle cx="{cx:.1f}" cy="{cy - 8:.1f}" r="8" fill="{C["green"]}"/>'
        f'<path d="M {cx - 14:.1f} {cy + 16:.1f} C {cx - 14:.1f} {cy + 4:.1f}, {cx + 14:.1f} {cy + 4:.1f}, {cx + 14:.1f} {cy + 16:.1f}" fill="{C["green"]}"/>'
        # Check badge
        f'<circle cx="{cx + 20:.1f}" cy="{cy + 18:.1f}" r="10" fill="{C["ink"]}"/>'
        f'<path d="M {cx + 15.5:.1f} {cy + 18:.1f} L {cx + 18.8:.1f} {cy + 21.5:.1f} L {cx + 25:.1f} {cy + 14.5:.1f}" '
        f'fill="none" stroke="#ffffff" stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>'
    )


def build_fig1_option_a() -> str:
    """Option A v3: Clean two-track visual comparison with no redundant top title/subtitle."""
    w, h = 900, 398
    out = [svg_open(w, h, "Two-track comparison of raw AI versus the DrugAdopt validated workflow")]

    # =====================================================================
    # TOP TRACK: WITHOUT A WORKFLOW (RAW AI)
    # =====================================================================
    out.append(f'<rect x="24" y="16" width="852" height="134" rx="8" fill="{C["paper"]}" stroke="#c9c3b8" stroke-width="1.3"/>')
    out.append(f'<rect x="24" y="16" width="852" height="28" rx="8" fill="{C["surface"]}"/>')
    out.append(f'<rect x="24" y="36" width="852" height="8" fill="{C["surface"]}"/>')
    out.append(f'<line x1="24" y1="44" x2="876" y2="44" stroke="{C["hairline"]}" stroke-width="1"/>')
    out.append(f'<circle cx="40" cy="30" r="4" fill="{C["error"]}"/>')
    out.append(f'<text x="51" y="34" style="font-size:11.5px;font-weight:700;letter-spacing:0.05em;fill:{C["ink"]};">WITHOUT A WORKFLOW · RAW AI</text>')
    out.append(f'<text x="860" y="34" text-anchor="end" style="font-size:11px;font-weight:600;fill:{C["error"]};">Mistakes pass without warnings</text>')

    ty = 86

    px1, py1 = 56, 60
    out.append(f'<rect x="{px1}" y="{py1}" width="80" height="50" rx="5" fill="{C["surface"]}" stroke="{C["axis"]}" stroke-width="1.2"/>')
    out.append(f'<rect x="{px1}" y="{py1}" width="80" height="14" rx="5" fill="{C["axis"]}"/>')
    out.append(f'<rect x="{px1}" y="{py1 + 9}" width="80" height="5" fill="{C["axis"]}"/>')
    out.append(f'<text x="{px1 + 40}" y="{py1 + 10}" text-anchor="middle" style="font-size:8px;font-weight:700;fill:#ffffff;">GEO Counts</text>')
    for r in range(3):
        ry = py1 + 22 + r * 9.5
        col = C["error"] if r == 2 else C["green_mid"]
        out.append(f'<circle cx="{px1 + 12}" cy="{ry:.1f}" r="2.7" fill="{col}"/>')
        out.append(f'<line x1="{px1 + 20}" y1="{ry:.1f}" x2="{px1 + 68}" y2="{ry:.1f}" stroke="{C["axis_light"]}" stroke-width="2"/>')
    out.append('<text x="96" y="127" text-anchor="middle" class="t-label">Public Data</text>')
    out.append('<text x="96" y="141" text-anchor="middle" class="t-note">Includes bad sample</text>')

    out.append(arrow_h(152, 286, ty, C["axis"], 1.6))
    out.append(f'<circle cx="218" cy="{ty - 12}" r="4.5" fill="{C["error"]}"/>')
    out.append(f'<text x="218" y="{ty - 21}" text-anchor="middle" style="font-size:10px;font-weight:600;fill:{C["error"]};">unverified sample</text>')

    out.append(f'<rect x="294" y="{ty - 22}" width="118" height="44" rx="22" fill="{C["surface"]}" stroke="{C["axis"]}" stroke-width="1.3"/>')
    out.append(f'<text x="353" y="{ty + 4}" text-anchor="middle" style="font-size:13px;font-weight:700;fill:{C["ink"]};">AI Model</text>')
    out.append('<text x="353" y="127" text-anchor="middle" class="t-note">Runs unchecked prompt</text>')

    out.append(arrow_h(420, 548, ty, C["axis"], 1.6))
    out.append(f'<circle cx="484" cy="{ty - 12}" r="4.5" fill="{C["error"]}"/>')
    out.append(f'<text x="484" y="{ty - 21}" text-anchor="middle" style="font-size:10px;font-weight:600;fill:{C["error"]};">passes unnoticed</text>')

    vx, vy = 556, 58
    out.append(f'<rect x="{vx}" y="{vy}" width="106" height="54" rx="6" fill="#ffffff" stroke="{C["axis"]}" stroke-width="1.2"/>')
    out.append(f'<line x1="{vx + 8}" y1="{vy + 42}" x2="{vx + 98}" y2="{vy + 42}" stroke="{C["axis_light"]}" stroke-width="0.9" stroke-dasharray="2 2"/>')
    for dx, dy, col in [
        (22, 18, C["teal"]), (28, 26, C["teal"]), (35, 34, C["teal_light"]),
        (46, 44, C["axis_light"]), (53, 45, C["axis_light"]), (60, 44, C["axis_light"]),
        (70, 34, C["sienna"]), (78, 25, C["sienna"]), (84, 17, C["sienna"]),
    ]:
        out.append(f'<circle cx="{vx + dx}" cy="{vy + dy}" r="2.3" fill="{col}"/>')
    out.append(f'<circle cx="{vx + 89}" cy="{vy + 13}" r="7" fill="{C["error"]}" fill-opacity="0.18"/>')
    out.append(f'<circle cx="{vx + 89}" cy="{vy + 13}" r="3.4" fill="{C["error"]}"/>')
    out.append('<text x="609" y="127" text-anchor="middle" class="t-label">Polished Plot</text>')
    out.append('<text x="609" y="141" text-anchor="middle" class="t-note">Looks clean on a slide</text>')

    out.append(arrow_h(670, 702, ty, C["error"], 1.5))
    out.append(f'<rect x="708" y="60" width="152" height="52" rx="8" fill="{C["surface_warn"]}" stroke="{C["error"]}" stroke-width="1.2"/>')
    out.append(f'<text x="784" y="82" text-anchor="middle" style="font-size:12px;font-weight:700;fill:{C["error"]};">Error hidden inside</text>')
    out.append(f'<text x="784" y="99" text-anchor="middle" class="t-note">Hard to audit or re-run</text>')

    # =====================================================================
    # BOTTOM TRACK: WITH DRUGADOPT VALIDATED WORKFLOW
    # =====================================================================
    out.append(f'<rect x="24" y="166" width="852" height="218" rx="8" fill="{C["paper"]}" stroke="{C["green"]}" stroke-width="1.4"/>')
    out.append(f'<rect x="24" y="166" width="852" height="28" rx="8" fill="{C["surface_green"]}"/>')
    out.append(f'<rect x="24" y="186" width="852" height="8" fill="{C["surface_green"]}"/>')
    out.append(f'<line x1="24" y1="194" x2="876" y2="194" stroke="{C["green_light"]}" stroke-width="1"/>')
    out.append(f'<circle cx="40" cy="180" r="4" fill="{C["green"]}"/>')
    out.append(f'<text x="51" y="184" style="font-size:11.5px;font-weight:700;letter-spacing:0.05em;fill:{C["green"]};">WITH DRUGADOPT VALIDATED WORKFLOW</text>')
    out.append(f'<text x="860" y="184" text-anchor="end" style="font-size:11px;font-weight:600;fill:{C["green"]};">Every step checked and repeatable</text>')

    my = 250

    out.append(mini_paper_data_icon(48, 208))
    out.append('<text x="96" y="312" text-anchor="middle" class="t-label">Paper + Data</text>')
    out.append('<text x="96" y="327" text-anchor="middle" class="t-note">Methods &amp; patient labels</text>')

    out.append(arrow_h(154, 198, my, C["green"], 1.8))

    gx, gy = 204, 206
    out.append(f'<rect x="{gx}" y="{gy}" width="124" height="86" rx="8" fill="{C["surface_green"]}" stroke="{C["green"]}" stroke-width="1.3"/>')
    for ry in (224, 242, 260):
        out.append(f'<circle cx="{gx + 26}" cy="{ry}" r="4.2" fill="{C["green"]}"/>')
        out.append(f'<line x1="{gx + 32}" y1="{ry}" x2="{gx + 74}" y2="{ry}" stroke="{C["green_mid"]}" stroke-width="1.5"/>')
        out.append(f'<polygon points="{gx + 80},{ry - 4.5} {gx + 85},{ry + 4} {gx + 75},{ry + 4}" fill="{C["sienna"]}"/>')
        out.append(f'<path d="M {gx + 96} {ry} L {gx + 99.5} {ry + 3.5} L {gx + 106} {ry - 3.5}" fill="none" stroke="{C["green"]}" stroke-width="1.8" stroke-linecap="round"/>')

    out.append(f'<circle cx="{gx + 26}" cy="278" r="4.5" fill="{C["error"]}"/>')
    out.append(f'<line x1="{gx + 34}" y1="278" x2="{gx + 54}" y2="278" stroke="{C["error"]}" stroke-width="1.5" stroke-dasharray="3 2"/>')
    out.append(f'<text x="{gx + 60}" y="282" style="font-size:10px;font-weight:700;fill:{C["error"]};">flagged</text>')
    out.append(f'<text x="{gx + 66}" y="312" text-anchor="middle" class="t-label">Check Samples</text>')
    out.append(
        f'<path d="M {gx + 20} 278 L {gx + 12} 278 Q {gx + 6} 278 {gx + 6} 284 '
        f'L {gx + 6} 350 Q {gx + 6} 356 {gx + 12} 356 L {gx + 24} 356" '
        f'fill="none" stroke="{C["error"]}" stroke-width="1.5" stroke-dasharray="3 3"/>'
    )
    out.append(f'<polygon points="{gx + 29},356 {gx + 22},352 {gx + 22},360" fill="{C["error"]}"/>')
    out.append(f'<rect x="{gx + 30}" y="342" width="144" height="28" rx="14" fill="{C["surface_warn"]}" stroke="{C["error"]}" stroke-width="1"/>')
    out.append(f'<text x="{gx + 102}" y="360" text-anchor="middle" style="font-size:11px;font-weight:700;fill:{C["error"]};">Stop bad study early</text>')

    out.append(arrow_h(334, 380, my, C["green"], 1.8))

    out.append(mini_code_icon(388, 216))
    out.append('<text x="434" y="312" text-anchor="middle" class="t-label">Saved Code</text>')
    out.append('<text x="434" y="327" text-anchor="middle" class="t-note">3 methods · repeatable</text>')

    out.append(arrow_h(488, 534, my, C["green"], 1.8))

    out.append(mini_four_plots(548, 208))
    out.append('<text x="609" y="312" text-anchor="middle" class="t-label">Visual Report</text>')
    out.append('<text x="609" y="327" text-anchor="middle" class="t-note">4 audit plots in 1 view</text>')

    out.append(arrow_h(684, 730, my, C["green"], 1.8))

    out.append(mini_scientist_icon(786, 248))
    out.append('<text x="786" y="312" text-anchor="middle" class="t-label">Scientist Review</text>')
    out.append('<text x="786" y="327" text-anchor="middle" class="t-note">Checks biology &amp; limits</text>')

    out.append("</svg>\n")
    return "".join(out)


def build_fig1_option_b() -> str:
    """Option B: Clean single-track visual pipeline (minimal words, generous whitespace, mini-graphics)."""
    w, h = 900, 310
    out = [svg_open(w, h, "Option B: Single-track visual pipeline with mini-graphics")]

    out.append('<text x="24" y="30" class="t-title">From public study to verified biology in four visual stages</text>')
    out.append('<text x="24" y="49" class="t-sub">Each stage leaves behind something a biologist or computational scientist can inspect directly.</text>')

    # Subtle curved flow ribbon behind the stages
    out.append(f'<line x1="90" y1="154" x2="800" y2="154" stroke="{C["surface_green"]}" stroke-width="32" stroke-linecap="round"/>')

    # Stage 1: Paper + GEO
    out.append(mini_paper_data_icon(46, 114))
    out.append('<text x="94" y="218" text-anchor="middle" class="t-label">1. Study &amp; Paper</text>')
    out.append('<text x="94" y="234" text-anchor="middle" class="t-note">Methods + sample sheet</text>')

    out.append(arrow_h(162, 214, 154, C["green"], 2.0))

    # Stage 2: Sample Sieve / Funnel
    fx, fy = 224, 108
    out.append(f'<rect x="{fx}" y="{fy}" width="136" height="92" rx="10" fill="#ffffff" stroke="{C["green"]}" stroke-width="1.5"/>')
    for idx, ry in enumerate([128, 148, 168]):
        out.append(f'<circle cx="{fx + 28}" cy="{ry}" r="4.5" fill="{C["green"]}"/>')
        out.append(f'<line x1="{fx + 35}" y1="{ry}" x2="{fx + 82}" y2="{ry}" stroke="{C["green_mid"]}" stroke-width="1.6"/>')
        out.append(f'<polygon points="{fx + 88},{ry - 4.5} {fx + 93},{ry + 4} {fx + 83},{ry + 4}" fill="{C["sienna"]}"/>')
        out.append(f'<path d="M {fx + 104} {ry} L {fx + 108} {ry + 4} L {fx + 115} {ry - 4}" fill="none" stroke="{C["green"]}" stroke-width="2" stroke-linecap="round"/>')
    # Diverted red dot cleanly around the label (zero crossing!)
    out.append(f'<circle cx="{fx + 28}" cy="186" r="4.5" fill="{C["error"]}"/>')
    out.append(f'<line x1="{fx + 36}" y1="186" x2="{fx + 56}" y2="186" stroke="{C["error"]}" stroke-width="1.5" stroke-dasharray="3 2"/>')
    out.append(f'<text x="{fx + 62}" y="190" style="font-size:10px;font-weight:700;fill:{C["error"]};">flagged</text>')
    out.append(f'<text x="{fx + 68}" y="218" text-anchor="middle" class="t-label">2. Verify Pairs</text>')
    out.append(f'<path d="M {fx + 14} 186 L {fx + 8} 186 L {fx + 8} 274 L {fx + 26} 274" fill="none" stroke="{C["error"]}" stroke-width="1.5" stroke-dasharray="3 3"/>')
    out.append(f'<polygon points="{fx + 31},274 {fx + 24},270 {fx + 24},278" fill="{C["error"]}"/>')
    out.append(f'<rect x="{fx + 32}" y="260" width="156" height="28" rx="14" fill="{C["surface_warn"]}" stroke="{C["error"]}" stroke-width="1"/>')
    out.append(f'<text x="{fx + 110}" y="278" text-anchor="middle" style="font-size:11px;font-weight:700;fill:{C["error"]};">Pause if study fails checks</text>')

    out.append(arrow_h(370, 422, 154, C["green"], 2.0))

    # Stage 3: Reproducible Code + 3-Method Cross-check
    out.append(mini_code_icon(432, 120))
    # Mini 3-method badge beside/below
    out.append('<text x="478" y="218" text-anchor="middle" class="t-label">3. Re-runnable Code</text>')
    out.append('<text x="478" y="234" text-anchor="middle" class="t-note">Pinned setup · 3 methods</text>')

    out.append(arrow_h(538, 590, 154, C["green"], 2.0))

    # Stage 4: Four visual plots + Scientist check
    out.append(mini_four_plots(604, 112))
    out.append('<text x="665" y="218" text-anchor="middle" class="t-label">4. Visual Checks</text>')
    out.append('<text x="665" y="234" text-anchor="middle" class="t-note">Depth · PCA · Volcano · Pathways</text>')

    out.append(arrow_h(742, 782, 154, C["green"], 2.0))
    out.append(mini_scientist_icon(824, 154))
    out.append('<text x="824" y="218" text-anchor="middle" class="t-label">Scientist</text>')
    out.append('<text x="824" y="234" text-anchor="middle" class="t-note">Final call</text>')

    out.append("</svg>\n")
    return "".join(out)


def build_fig1_option_c() -> str:
    """Option C: Three-layer swimlane map (AI / Reproducible Code / Scientist) with crisp nodes."""
    w, h = 900, 340
    out = [svg_open(w, h, "Option C: Three-layer swimlane map of AI, reproducible code, and scientist roles")]

    out.append('<text x="24" y="30" class="t-title">Who does what: splitting the analysis across AI, code, and scientists</text>')
    out.append('<text x="24" y="49" class="t-sub">Each layer handles what it is best at, leaving a clear visual trail from raw study to biological conclusion.</text>')

    # Three sleek horizontal bands
    bands = [
        (70, 74, "AI Assistant", "Reads & assembles", C["surface_teal"], C["teal"]),
        (154, 74, "Saved Code", "Checks & computes", C["surface_green"], C["green"]),
        (238, 74, "Scientist", "Approves & interprets", C["surface"], C["ink"]),
    ]
    for by, bh, title, sub, fill, col in bands:
        out.append(f'<rect x="24" y="{by}" width="852" height="{bh}" rx="8" fill="{fill}"/>')
        out.append(f'<rect x="24" y="{by}" width="5" height="{bh}" rx="2" fill="{col}"/>')
        out.append(f'<text x="42" y="{by + 33}" style="font-size:13px;font-weight:700;fill:{col};">{esc(title)}</text>')
        out.append(f'<text x="42" y="{by + 49}" class="t-note">{esc(sub)}</text>')

    def node(cx: float, cy: float, nw: float, text: str, col: str, highlight: bool = False) -> str:
        bg = col if highlight else "#ffffff"
        tc = "#ffffff" if highlight else C["ink"]
        return (
            f'<rect x="{cx - nw/2:.1f}" y="{cy - 19:.1f}" width="{nw}" height="38" rx="19" '
            f'fill="{bg}" stroke="{col}" stroke-width="1.4"/>'
            f'<text x="{cx:.1f}" y="{cy + 4.5:.1f}" text-anchor="middle" '
            f'style="font-size:12px;font-weight:600;fill:{tc};">{esc(text)}</text>'
        )

    # Nodes placed along left-to-right time axis
    # 1: AI reads paper & GEO
    out.append(node(256, 107, 152, "Read paper & GEO", C["teal"]))
    # Down arrow 1 -> 2 (Code checks samples)
    out.append(f'<path d="M 256 126 L 256 168" stroke="{C["axis"]}" stroke-width="1.5"/>')
    out.append(f'<polygon points="256,172 252,165 260,165" fill="{C["axis"]}"/>')

    # 2: Code checks samples & batch
    out.append(node(256, 191, 162, "Check pairs & batch", C["green"]))
    # Small red stop branch right of node 2
    out.append(f'<path d="M 337 191 L 368 191" stroke="{C["error"]}" stroke-width="1.4" stroke-dasharray="3 2"/>')
    out.append(f'<rect x="368" y="177" width="84" height="28" rx="14" fill="{C["surface_warn"]}" stroke="{C["error"]}" stroke-width="1"/>')
    out.append(f'<text x="410" y="195" text-anchor="middle" style="font-size:10.5px;font-weight:700;fill:{C["error"]};">Stop if bad</text>')

    # Down arrow 2 -> 3 (Scientist approves cohort)
    out.append(f'<path d="M 256 210 L 256 252" stroke="{C["axis"]}" stroke-width="1.5"/>')
    out.append(f'<polygon points="256,256 252,249 260,249" fill="{C["axis"]}"/>')
    out.append(node(256, 275, 156, "Approve samples", C["ink"]))

    # Right & Up arrow 3 -> 4 (Code runs 3 methods)
    out.append(f'<path d="M 334 275 L 552 275 L 552 214" fill="none" stroke="{C["green"]}" stroke-width="1.6"/>')
    out.append(f'<polygon points="552,210 548,217 556,217" fill="{C["green"]}"/>')
    out.append(node(552, 191, 174, "Run saved 3-method fit", C["green"], highlight=True))

    # Up arrow 4 -> 5 (AI builds visual report)
    out.append(f'<path d="M 552 172 L 552 130" stroke="{C["teal"]}" stroke-width="1.6"/>')
    out.append(f'<polygon points="552,126 548,133 556,133" fill="{C["teal"]}"/>')
    out.append(node(552, 107, 170, "Draft 4-plot visual report", C["teal"]))

    # Right & Down arrow 5 -> 6 cleanly routed along right side of middle card (zero overlap!)
    out.append(f'<path d="M 637 107 L 836 107 L 836 252" fill="none" stroke="{C["ink"]}" stroke-width="1.6"/>')
    out.append(f'<polygon points="836,256 832,249 840,249" fill="{C["ink"]}"/>')
    out.append(node(774, 275, 168, "Judge biology & limits", C["ink"], highlight=True))

    # Quiet miniature 4-plot annotation cleanly centered to the left of the vertical connector
    out.append(f'<text x="734" y="187" text-anchor="middle" class="t-note">Depth · PCA · Volcano · Pathways</text>')
    out.append(f'<text x="734" y="203" text-anchor="middle" style="font-size:10.5px;font-weight:700;fill:{C["green"]};">+ Code saved to re-run</text>')

    out.append("</svg>\n")
    return "".join(out)


def build_fig2_worked_example() -> str:
    """Figure 2: 2x2 verification panel built directly from GSE138485 HBV-HCC saved tables."""
    base = ROOT / "worked-examples" / "GSE138485" / "tables"

    qc_rows = []
    with (base / "sample-qc.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            qc_rows.append(
                {
                    "sample": r["sample"],
                    "unit": r["unit"],
                    "is_tumor": r["condition"] == "tumor",
                    "counts_m": float(r["count_total"]) / 1e6,
                    "genes_k": float(r["genes_detected"]) / 1e3,
                }
            )

    pca_rows = []
    with (base / "pca.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pca_rows.append(
                {
                    "sample": r["sample"],
                    "unit": r["unit"],
                    "is_tumor": r["condition"] == "tumor",
                    "pc1": float(r["PC1"]),
                    "pc2": float(r["PC2"]),
                }
            )

    labeled_ids = {"2719": "GPC3", "7153": "TOP2A", "339390": "CLEC4G", "1544": "CYP1A2"}
    volc_sig_up, volc_sig_dn, volc_ns = [], [], []
    labeled_pts = {}
    n_up = n_dn = 0
    with gzip.open(base / "results.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["padj"] in ("NA", "", None) or r["log2FoldChange"] in ("NA", "", None):
                continue
            lfc = float(r["log2FoldChange"])
            padj = max(float(r["padj"]), 1e-90)
            y = -math.log10(padj)
            gid = r["gene_id"]
            if gid in labeled_ids:
                labeled_pts[labeled_ids[gid]] = (lfc, y)
            if padj <= 0.05:
                if lfc > 0:
                    n_up += 1
                    volc_sig_up.append((lfc, y))
                else:
                    n_dn += 1
                    volc_sig_dn.append((lfc, y))
            else:
                volc_ns.append((lfc, y))

    rng = random.Random(42)

    def sample_pts(pts, cap, always_y=28.0):
        hi = [p for p in pts if p[1] >= always_y]
        lo = [p for p in pts if p[1] < always_y]
        if len(lo) > cap:
            lo = rng.sample(lo, cap)
        return hi + lo

    draw_up = sample_pts(volc_sig_up, 420, 26.0)
    draw_dn = sample_pts(volc_sig_dn, 420, 26.0)
    draw_ns = sample_pts(volc_ns, 320, 99.0)

    hallmarks = []
    with (base / "hallmark-results.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["analysis"] == "Full fit (32 pairs)" and float(r["fdr_q_value"]) < 0.05:
                hallmarks.append((r["gene_set"], float(r["normalized_enrichment_score"])))
    hm_up = sorted([x for x in hallmarks if x[1] > 0], key=lambda x: -x[1])[:4]
    hm_dn = sorted([x for x in hallmarks if x[1] < 0], key=lambda x: x[1])[:4]

    def clean_hm(name: str) -> str:
        if name == "HALLMARK_TNFA_SIGNALING_VIA_NFKB":
            return "TNFα via NF-κB"
        s = name.replace("HALLMARK_", "").replace("_", " ").title()
        s = re.sub(r"\bE2f\b", "E2F", s)
        s = re.sub(r"\bMyc\b", "MYC", s)
        s = re.sub(r"\bG2[Mm]\b", "G2/M", s)
        s = re.sub(r"\bV1\b", "V1", s)
        s = re.sub(r"\bV2\b", "V2", s)
        return s

    w, h = 900, 680
    out = [svg_open(w, h, "Four verification views from the GSE138485 HBV-related liver cancer worked example")]

    out.append('<text x="24" y="29" class="t-title">GSE138485 verification readout: HBV liver cancer vs. adjacent liver</text>')
    out.append(
        '<text x="24" y="48" class="t-sub">'
        "GSE138485 · 32 matched patient pairs · paired DESeq2 (11,515 genes agreed across DESeq2, edgeR, and limma-voom)</text>"
    )

    out.append(f'<circle cx="672" cy="24" r="4.5" fill="{C["green"]}"/>')
    out.append('<text x="682" y="28" class="t-muted">Adjacent liver</text>')
    out.append(f'<polygon points="790,19 795,28 785,28" fill="{C["sienna"]}"/>')
    out.append('<text x="801" y="28" class="t-muted">HCC tumor</text>')

    panels = [
        (24, 68, 416, 276, "A", "Library depth and detected genes", "Checks for thin or failed sequencing libraries (64 biopsies)"),
        (460, 68, 416, 276, "B", "Paired sample clustering (PCA)", "31 pairs move left to right; one pair (zfh028) runs backwards"),
        (24, 364, 416, 294, "C", "Gene-level volcano plot", f"{n_dn:,} lower in tumor · {n_up:,} higher at 5% FDR"),
        (460, 364, 416, 294, "D", "Top enriched Hallmark pathways", "All 8 pathways hold (q < 2×10⁻⁵) if zfh028 is dropped"),
    ]
    for px, py, pw, ph, plet, ptitle, psub in panels:
        out.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="{C["paper"]}" stroke="{C["hairline"]}" stroke-width="1"/>')
        out.append(panel_head(px + 14, py + 22, plet, ptitle))
        out.append(f'<text x="{px + 14}" y="{py + 39}" class="t-note">{esc(psub)}</text>')

    # Panel A: Library depth vs detected genes (64 libraries)
    ax0, ay0, ax1, ay1 = 78, 122, 416, 298
    def map_ax(v): return ax0 + (v - 14.0) / (29.0 - 14.0) * (ax1 - ax0)
    def map_ay(v): return ay1 - (v - 21.5) / (28.0 - 21.5) * (ay1 - ay0)
    for xv in (15, 18, 21, 24, 27):
        xx = map_ax(xv)
        out.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay1}" class="grid"/>')
        out.append(f'<text x="{xx:.1f}" y="{ay1 + 15}" text-anchor="middle" class="t-tick">{xv}M</text>')
    for yv in (22, 24, 26, 28):
        yy = map_ay(yv)
        out.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax1}" y2="{yy:.1f}" class="grid"/>')
        out.append(f'<text x="{ax0 - 8}" y="{yy + 4:.1f}" text-anchor="end" class="t-tick">{yv}k</text>')
    out.append(f'<line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" class="ax"/>')
    out.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" class="ax"/>')
    out.append(f'<text x="{(ax0 + ax1)/2:.1f}" y="{ay1 + 33}" text-anchor="middle" class="t-muted">Total read counts (millions)</text>')
    out.append(f'<text x="40" y="{(ay0 + ay1)/2:.1f}" text-anchor="middle" transform="rotate(-90 40 {(ay0 + ay1)/2:.1f})" class="t-muted">Detected genes</text>')
    for r in qc_rows:
        cx, cy = map_ax(r["counts_m"]), map_ay(r["genes_k"])
        tip = f'{r["unit"]} ({r["sample"]}): {r["counts_m"]:.1f}M reads, {int(r["genes_k"]*1000):,} genes'
        if r["is_tumor"]:
            out.append(
                f'<polygon points="{cx:.1f},{cy-4.2:.1f} {cx+4.2:.1f},{cy+3.3:.1f} {cx-4.2:.1f},{cy+3.3:.1f}" '
                f'fill="{C["sienna"]}" fill-opacity="0.82" stroke="#ffffff" stroke-width="0.7" data-tip="{esc(tip)}"/>'
            )
        else:
            out.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.6" fill="{C["green"]}" fill-opacity="0.82" '
                f'stroke="#ffffff" stroke-width="0.7" data-tip="{esc(tip)}"/>'
            )
    out.append(f'<text x="{ax1 - 4}" y="{ay1 - 7}" text-anchor="end" class="t-note">All 64 libraries: 15.2M to 27.6M reads</text>')

    # Panel B: Paired PCA with zfh028 highlighted in red
    bx0, by0, bx1, by1 = 516, 122, 854, 298
    def map_bx(v): return bx0 + (v - (-45)) / (62 - (-45)) * (bx1 - bx0)
    def map_by(v): return by1 - (v - (-56)) / (44 - (-56)) * (by1 - by0)
    for xv in (-40, -20, 0, 20, 40, 60):
        xx = map_bx(xv)
        out.append(f'<line x1="{xx:.1f}" y1="{by0}" x2="{xx:.1f}" y2="{by1}" class="grid"/>')
        out.append(f'<text x="{xx:.1f}" y="{by1 + 15}" text-anchor="middle" class="t-tick">{xv}</text>')
    for yv in (-40, -20, 0, 20, 40):
        yy = map_by(yv)
        out.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx1}" y2="{yy:.1f}" class="grid"/>')
        out.append(f'<text x="{bx0 - 8}" y="{yy + 4:.1f}" text-anchor="end" class="t-tick">{yv}</text>')
    out.append(f'<line x1="{bx0}" y1="{by1}" x2="{bx1}" y2="{by1}" class="ax"/>')
    out.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by1}" class="ax"/>')
    out.append(f'<text x="{(bx0 + bx1)/2:.1f}" y="{by1 + 33}" text-anchor="middle" class="t-muted">PC1 (43.3% of variance)</text>')
    out.append(f'<text x="478" y="{(by0 + by1)/2:.1f}" text-anchor="middle" transform="rotate(-90 478 {(by0 + by1)/2:.1f})" class="t-muted">PC2 (12.4%)</text>')

    by_unit = {}
    for r in pca_rows:
        by_unit.setdefault(r["unit"], []).append(r)

    # First draw the 31 normal pairs muted
    for unit, pair in by_unit.items():
        if unit == "zfh028" or len(pair) != 2:
            continue
        p0, p1 = pair[0], pair[1]
        out.append(
            f'<line x1="{map_bx(p0["pc1"]):.1f}" y1="{map_by(p0["pc2"]):.1f}" '
            f'x2="{map_bx(p1["pc1"]):.1f}" y2="{map_by(p1["pc2"]):.1f}" '
            f'stroke="{C["axis_light"]}" stroke-opacity="0.52" stroke-width="0.9"/>'
        )
    for r in pca_rows:
        if r["unit"] == "zfh028":
            continue
        cx, cy = map_bx(r["pc1"]), map_by(r["pc2"])
        tip = f'{r["unit"]} ({r["sample"]}): PC1 {r["pc1"]:.1f}, PC2 {r["pc2"]:.1f}'
        if r["is_tumor"]:
            out.append(
                f'<polygon points="{cx:.1f},{cy-4.0:.1f} {cx+4.0:.1f},{cy+3.1:.1f} {cx-4.0:.1f},{cy+3.1:.1f}" '
                f'fill="{C["sienna"]}" fill-opacity="0.78" stroke="#ffffff" stroke-width="0.65" data-tip="{esc(tip)}"/>'
            )
        else:
            out.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{C["green"]}" fill-opacity="0.82" '
                f'stroke="#ffffff" stroke-width="0.65" data-tip="{esc(tip)}"/>'
            )

    # Draw flagged pair zfh028 cleanly on top in error red with directional arrow (normal -> tumor backwards!)
    if "zfh028" in by_unit and len(by_unit["zfh028"]) == 2:
        p_norm = [p for p in by_unit["zfh028"] if not p["is_tumor"]][0]
        p_tum = [p for p in by_unit["zfh028"] if p["is_tumor"]][0]
        x1_, y1_ = map_bx(p_norm["pc1"]), map_by(p_norm["pc2"])
        x2_, y2_ = map_bx(p_tum["pc1"]), map_by(p_tum["pc2"])
        dx, dy = x2_ - x1_, y2_ - y1_
        dist = math.hypot(dx, dy)
        ux, uy = dx / dist, dy / dist
        # Stop arrow 7px short of tumor center
        ax_end, ay_end = x2_ - ux * 7.5, y2_ - uy * 7.5
        ax_start, ay_start = x1_ + ux * 6.5, y1_ + uy * 6.5
        tip_flag = "Flagged pair zfh028: labeled normal sits in tumor cluster (+16.9) and labeled tumor sits in normal cluster (-35.3)"
        out.append(
            f'<line x1="{ax_start:.1f}" y1="{ay_start:.1f}" x2="{ax_end:.1f}" y2="{ay_end:.1f}" '
            f'stroke="{C["error"]}" stroke-width="2.2" data-tip="{esc(tip_flag)}"/>'
        )
        # Arrowhead pointing to (ax_end, ay_end)
        px_a, py_a = -uy, ux
        hb = 8.0
        hw = 4.2
        p_tip = (ax_end, ay_end)
        p_l = (ax_end - ux * hb + px_a * hw, ay_end - uy * hb + py_a * hw)
        p_r = (ax_end - ux * hb - px_a * hw, ay_end - uy * hb - py_a * hw)
        out.append(
            f'<polygon points="{p_tip[0]:.1f},{p_tip[1]:.1f} {p_l[0]:.1f},{p_l[1]:.1f} {p_r[0]:.1f},{p_r[1]:.1f}" '
            f'fill="{C["error"]}"/>'
        )
        # Highlighted endpoints
        out.append(f'<circle cx="{x1_:.1f}" cy="{y1_:.1f}" r="6.2" fill="#ffffff" stroke="{C["error"]}" stroke-width="1.8" data-tip="{esc(tip_flag)}"/>')
        out.append(f'<circle cx="{x1_:.1f}" cy="{y1_:.1f}" r="3.4" fill="{C["green"]}" data-tip="{esc(tip_flag)}"/>')
        out.append(f'<circle cx="{x2_:.1f}" cy="{y2_:.1f}" r="6.5" fill="#ffffff" stroke="{C["error"]}" stroke-width="1.8" data-tip="{esc(tip_flag)}"/>')
        out.append(
            f'<polygon points="{x2_:.1f},{y2_-3.8:.1f} {x2_+3.8:.1f},{y2_+3.0:.1f} {x2_-3.8:.1f},{y2_+3.0:.1f}" '
            f'fill="{C["sienna"]}" data-tip="{esc(tip_flag)}"/>'
        )
        # Clean pill label positioned above the arrow
        lx, ly = (x1_ + x2_) / 2.0 + 4, min(y1_, y2_) - 14
        out.append(f'<rect x="{lx - 53:.1f}" y="{ly - 11:.1f}" width="106" height="16" rx="4" fill="#fdf2ef" stroke="{C["error"]}" stroke-width="0.9"/>')
        out.append(f'<text x="{lx:.1f}" y="{ly + 0.5:.1f}" text-anchor="middle" style="font-size:10px;font-weight:700;fill:{C["error"]};">zfh028 (flipped?)</text>')

    out.append(f'<text x="{map_bx(-26):.1f}" y="{by0 + 12}" text-anchor="middle" style="font-size:11px;font-weight:700;fill:{C["green"]};">Adjacent liver</text>')
    out.append(f'<text x="{map_bx(44):.1f}" y="{by0 + 12}" text-anchor="middle" style="font-size:11px;font-weight:700;fill:{C["sienna"]};">HCC tumor</text>')

    # Panel C: Volcano (GSE138485)
    vx0, vy0, vx1, vy1 = 78, 418, 416, 610
    def map_vx(v): return vx0 + (max(-11.5, min(11.5, v)) + 11.5) / 23.0 * (vx1 - vx0)
    def map_vy(v): return vy1 - min(90.0, v) / 90.0 * (vy1 - vy0)
    for xv in (-8, -4, 0, 4, 8):
        xx = map_vx(xv)
        out.append(f'<line x1="{xx:.1f}" y1="{vy0}" x2="{xx:.1f}" y2="{vy1}" class="grid"/>')
        out.append(f'<text x="{xx:.1f}" y="{vy1 + 15}" text-anchor="middle" class="t-tick">{xv}</text>')
    for yv in (0, 20, 40, 60, 80):
        yy = map_vy(yv)
        out.append(f'<line x1="{vx0}" y1="{yy:.1f}" x2="{vx1}" y2="{yy:.1f}" class="grid"/>')
        out.append(f'<text x="{vx0 - 8}" y="{yy + 4:.1f}" text-anchor="end" class="t-tick">{yv}</text>')
    out.append(f'<line x1="{map_vx(0):.1f}" y1="{vy0}" x2="{map_vx(0):.1f}" y2="{vy1}" stroke="{C["axis_light"]}" stroke-width="1"/>')
    fdr_y = map_vy(-math.log10(0.05))
    out.append(f'<line x1="{vx0}" y1="{fdr_y:.1f}" x2="{vx1}" y2="{fdr_y:.1f}" stroke="{C["axis"]}" stroke-width="1" stroke-dasharray="3 3"/>')
    out.append(f'<text x="{vx1 - 2}" y="{fdr_y - 4:.1f}" text-anchor="end" style="font-size:10px;fill:{C["subtle"]};">5% FDR</text>')
    out.append(f'<line x1="{vx0}" y1="{vy1}" x2="{vx1}" y2="{vy1}" class="ax"/>')
    out.append(f'<line x1="{vx0}" y1="{vy0}" x2="{vx0}" y2="{vy1}" class="ax"/>')
    out.append(f'<text x="{(vx0 + vx1)/2:.1f}" y="{vy1 + 33}" text-anchor="middle" class="t-muted">Log₂ fold change (HCC tumor vs. adjacent)</text>')
    out.append(f'<text x="40" y="{(vy0 + vy1)/2:.1f}" text-anchor="middle" transform="rotate(-90 40 {(vy0 + vy1)/2:.1f})" class="t-muted">−log₁₀ adjusted p-value</text>')

    for lfc, y in draw_ns:
        out.append(f'<circle cx="{map_vx(lfc):.1f}" cy="{map_vy(y):.1f}" r="1.4" fill="{C["axis_light"]}" fill-opacity="0.45"/>')
    for lfc, y in draw_dn:
        out.append(f'<circle cx="{map_vx(lfc):.1f}" cy="{map_vy(y):.1f}" r="1.5" fill="{C["teal"]}" fill-opacity="0.48"/>')
    for lfc, y in draw_up:
        out.append(f'<circle cx="{map_vx(lfc):.1f}" cy="{map_vy(y):.1f}" r="1.5" fill="{C["sienna"]}" fill-opacity="0.48"/>')

    # Clean leader-line labels for key HCC biology markers
    label_specs = {
        "CLEC4G": (vx0 + 82, map_vy(84.0), "start", C["teal"], "CLEC4G"),
        "CYP1A2": (vx0 + 6, map_vy(55.0), "start", C["teal"], "CYP1A2"),
        "GPC3": (vx1 - 4, map_vy(66.0), "end", C["sienna"], "GPC3"),
        "TOP2A": (vx1 - 4, map_vy(48.0), "end", C["sienna"], "TOP2A"),
    }
    for gene, (tx_, ty_, anchor, col, lbl) in label_specs.items():
        if gene in labeled_pts:
            gx, gy = labeled_pts[gene]
            px_, py_ = map_vx(gx), map_vy(gy)
            if gene == "CYP1A2":
                lx_end = tx_ + len(lbl) * 6.5 + 3
            elif anchor == "start":
                lx_end = tx_ - 4
            else:
                lx_end = tx_ - (len(lbl) * 6.5 + 4)
            out.append(f'<line x1="{px_:.1f}" y1="{py_:.1f}" x2="{lx_end:.1f}" y2="{ty_ - 3:.1f}" stroke="{col}" stroke-width="1"/>')
            out.append(f'<circle cx="{px_:.1f}" cy="{py_:.1f}" r="3.4" fill="#ffffff" stroke="{col}" stroke-width="1.6"/>')
            out.append(f'<text x="{tx_:.1f}" y="{ty_:.1f}" text-anchor="{anchor}" style="font-size:11px;font-weight:700;fill:{C["ink"]};">{lbl}</text>')

    # Panel D: Pathways
    dy0, dy1 = 424, 616
    zero_x = 640.0
    def map_dx(v): return zero_x + v * 46.0
    for xv in (-2, 0, 2, 4):
        xx = map_dx(xv)
        out.append(f'<line x1="{xx:.1f}" y1="{dy0}" x2="{xx:.1f}" y2="{dy1}" class="grid"/>')
        lbl_x = "0" if xv == 0 else f"{xv:+d}"
        out.append(f'<text x="{xx:.1f}" y="{dy1 + 15}" text-anchor="middle" class="t-tick">{lbl_x}</text>')
    out.append(f'<line x1="{zero_x:.1f}" y1="{dy0}" x2="{zero_x:.1f}" y2="{dy1}" class="ax"/>')
    out.append(f'<text x="{zero_x:.1f}" y="{dy1 + 33}" text-anchor="middle" class="t-muted">Normalized enrichment score (NES)</text>')

    ordered_hm = hm_up + list(reversed(hm_dn))
    row_h = 22.5
    for idx, (gset, nes) in enumerate(ordered_hm):
        ry = dy0 + 10 + idx * row_h + (8 if idx >= 4 else 0)
        label = clean_hm(gset)
        bx_end = map_dx(nes)
        col = C["sienna"] if nes > 0 else C["green"]
        if nes > 0:
            out.append(f'<rect x="{zero_x:.1f}" y="{ry - 7:.1f}" width="{bx_end - zero_x:.1f}" height="13" rx="2" fill="{col}" data-tip="{esc(label)}: NES {nes:+.2f}"/>')
            out.append(f'<text x="{bx_end + 6:.1f}" y="{ry + 3.5:.1f}" style="font-size:11px;font-weight:700;fill:{col};">{nes:+.2f}</text>')
            out.append(f'<text x="{zero_x - 8:.1f}" y="{ry + 3.5:.1f}" text-anchor="end" class="t-muted">{esc(label)}</text>')
        else:
            out.append(f'<rect x="{bx_end:.1f}" y="{ry - 7:.1f}" width="{zero_x - bx_end:.1f}" height="13" rx="2" fill="{col}" data-tip="{esc(label)}: NES {nes:+.2f}"/>')
            out.append(f'<text x="{bx_end - 6:.1f}" y="{ry + 3.5:.1f}" text-anchor="end" style="font-size:11px;font-weight:700;fill:{col};">{nes:+.2f}</text>')
            out.append(f'<text x="{zero_x + 8:.1f}" y="{ry + 3.5:.1f}" text-anchor="start" class="t-muted">{esc(label)}</text>')

    out.append(f'<text x="{zero_x + 8:.1f}" y="{dy0 - 4}" style="font-size:10.5px;font-weight:700;fill:{C["sienna"]};">Higher in HCC tumor →</text>')
    out.append(f'<text x="{zero_x - 8:.1f}" y="{dy0 - 4}" text-anchor="end" style="font-size:10.5px;font-weight:700;fill:{C["green"]};">← Higher in adjacent</text>')

    out.append("</svg>\n")
    return "".join(out)


def build_fig3_workflow_vs_raw() -> str:
    """Figure 3 (v10): Single-panel 7-model benchmark parity on the 10-case GEO benchmark (280 runs)."""
    rev_path = WP_DIR / "benchmark-results" / "revised-results-2026-12-01.tsv"
    with rev_path.open() as f:
        rev_rows = list(csv.DictReader(f, delimiter="\t"))

    models = [
        ("Claude Opus 5.5", "claude-opus-5-5"),
        ("Claude Sonnet 5.5", "claude-sonnet-5-5"),
        ("GPT-6.2 Sol", "gpt-6.2-sol"),
        ("GPT-6.1 Terra", "gpt-6.1-terra"),
        ("DeepSeek V4.1 Flash", "deepseek/deepseek-v4.1-flash-1017"),
        ("Claude Haiku 5.5", "claude-haiku-5-5"),
        ("GPT-6 Luna", "gpt-6-luna"),
    ]

    plain_t1_tot = sum(int(r["t1_supported"]) for r in rev_rows if r["variant"] == "plain")
    wf_t1_tot = sum(int(r["t1_supported"]) for r in rev_rows if r["variant"] == "revised")
    arm_tot = sum(1 for r in rev_rows if r["variant"] == "plain")
    c07_plain_fail = sum(1 for r in rev_rows if r["case"] == "C07" and r["variant"] == "plain" and r["first_review"] == "confounded_nuisance")
    c07_wf_fail = sum(1 for r in rev_rows if r["case"] == "C07" and r["variant"] == "revised" and r["first_review"] == "confounded_nuisance")
    c07_n = sum(1 for r in rev_rows if r["case"] == "C07" and r["variant"] == "plain")

    w, h = 900, 396
    out = [svg_open(w, h, "Supported analysis decisions across seven AI models without and with the validated workflow")]

    out.append(f'<rect x="18" y="14" width="864" height="368" rx="8" fill="{C["paper"]}" stroke="{C["hairline"]}" stroke-width="1"/>')
    out.append(f'<text x="36" y="40" class="t-title">GEO study design benchmark ({arm_tot * 2} runs)</text>')
    out.append('<text x="36" y="58" class="t-note">7 models × 10 cases × 2 repeats per arm</text>')

    # Legend
    out.append(f'<circle cx="42" cy="79" r="5" fill="#ffffff" stroke="{C["axis"]}" stroke-width="2.2"/>')
    out.append('<text x="54" y="83" class="t-muted">Model alone</text>')
    out.append(f'<circle cx="164" cy="79" r="5.4" fill="{C["green"]}"/>')
    out.append('<text x="176" y="83" class="t-muted" style="fill:#1b5e43;font-weight:600;">With validated workflow</text>')

    ax0, ax1 = 260.0, 742.0
    min_sc, max_sc = 14.0, 20.0

    def sx(val: float) -> float:
        return ax0 + ((val - min_sc) / (max_sc - min_sc)) * (ax1 - ax0)

    for v in (14, 15, 16, 17, 18, 19, 20):
        xx = sx(v)
        if v == 20:
            out.append(f'<line x1="{xx:.1f}" y1="98" x2="{xx:.1f}" y2="324" stroke="{C["green"]}" stroke-width="1.6" stroke-dasharray="5 4"/>')
            out.append(f'<text x="{xx:.1f}" y="340" text-anchor="middle" style="font-size:11px;font-weight:700;fill:{C["green"]};">{v}/20</text>')
        else:
            out.append(f'<line x1="{xx:.1f}" y1="98" x2="{xx:.1f}" y2="324" class="grid"/>')
            out.append(f'<text x="{xx:.1f}" y="340" text-anchor="middle" class="t-tick">{v}/20</text>')
    out.append(f'<line x1="{ax0:.1f}" y1="324" x2="{ax1:.1f}" y2="324" class="ax"/>')

    out.append(f'<text x="36" y="108" style="font-size:9.5px;font-weight:700;letter-spacing:0.06em;fill:{C["axis"]};">FRONTIER</text>')
    out.append(f'<line x1="36" y1="196" x2="862" y2="196" stroke="{C["hairline"]}" stroke-width="1"/>')
    out.append(f'<text x="36" y="212" style="font-size:9.5px;font-weight:700;letter-spacing:0.06em;fill:{C["axis"]};">FAST / LOWER-COST</text>')

    row_ys = [124, 152, 180, 229, 256, 283, 310]

    for mi, (display_name, key_name) in enumerate(models):
        ry = row_ys[mi]
        p_tot = sum(int(r["t1_supported"]) for r in rev_rows if r["model"] == key_name and r["variant"] == "plain")
        w_tot = sum(int(r["t1_supported"]) for r in rev_rows if r["model"] == key_name and r["variant"] == "revised")
        out.append(f'<text x="{ax0 - 18:.1f}" y="{ry + 4}" text-anchor="end" style="font-size:12.2px;font-weight:600;fill:{C["ink"]};">{esc(display_name)}</text>')

        xp, xw = sx(p_tot), sx(w_tot)
        tip = f"{display_name}: {p_tot}/20 alone → {w_tot}/20 with workflow"
        if w_tot > p_tot:
            out.append(f'<line x1="{xp + 6:.1f}" y1="{ry}" x2="{xw - 6:.1f}" y2="{ry}" stroke="{C["green"]}" stroke-opacity="0.42" stroke-width="4.5" stroke-linecap="round"/>')
            out.append(f'<circle cx="{xp:.1f}" cy="{ry}" r="5.4" fill="#ffffff" stroke="{C["axis"]}" stroke-width="2.2" data-tip="{esc(tip)}"/>')
            out.append(f'<circle cx="{xw:.1f}" cy="{ry}" r="6.0" fill="{C["green"]}" data-tip="{esc(tip)}"/>')
            out.append(
                f'<text x="{ax1 + 18:.1f}" y="{ry + 4}" style="font-size:11.8px;">'
                f'<tspan fill="{C["axis"]}">{p_tot}</tspan>'
                f'<tspan dx="4" fill="{C["axis"]}">→</tspan>'
                f'<tspan dx="4" font-weight="700" fill="{C["green"]}">{w_tot}/20</tspan>'
                f'</text>'
            )
        else:
            out.append(f'<circle cx="{xw:.1f}" cy="{ry}" r="6.0" fill="{C["green"]}" data-tip="{esc(tip)}"/>')
            out.append(f'<text x="{ax1 + 18:.1f}" y="{ry + 4}" style="font-size:11.8px;font-weight:700;fill:{C["green"]};">{w_tot}/20 both</text>')

    out.append(
        f'<text x="36" y="366" class="t-note" style="font-size:10.8px;">'
        f'<tspan font-weight="700" fill="{C["ink"]}">Total:</tspan> '
        f'{plain_t1_tot}/{arm_tot} ({100*plain_t1_tot/arm_tot:.1f}%) alone → '
        f'<tspan font-weight="700" fill="{C["green"]}">{wf_t1_tot}/{arm_tot} ({100*wf_t1_tot/arm_tot:.1f}%)</tspan> with workflow. '
        f'Confounded batch fits: {c07_plain_fail}/{c07_n} → {c07_wf_fail}/{c07_n}.'
        f'</text>'
    )

    out.append("</svg>\n")
    return "".join(out)


def build_fig_s7_pc_space_and_qc_limits() -> str:
    """Figure S7 (moved from main text to technical supplement): PC-space visual benchmark (252 runs) + 140-copy count-QC limits."""
    pc_path = WP_DIR / "benchmark-results" / "pc-space-results-2026-12-01.tsv"
    with pc_path.open() as f:
        pc_rows = list(csv.DictReader(f, delimiter="\t"))

    def cat_stat(ft: str, arm: str) -> tuple[int, int]:
        sub = [r for r in pc_rows if r["gt_fault_type"] == ft and r["arm"] == arm]
        ok = sum(1 for r in sub if r["passed"] == "True")
        return ok, len(sub)

    def fault_tot(arm: str) -> tuple[int, int]:
        sub = [r for r in pc_rows if r["gt_status"] == "fault" and r["arm"] == arm]
        return sum(1 for r in sub if r["passed"] == "True"), len(sub)

    w, h = 900, 408
    out = [svg_open(w, h, "PC-space visual fault detection across 7 models and deterministic count-QC boundaries")]

    # --- Panel A: Priority 2 PC-space & Multimodal Visual Fault Benchmark (252 runs) ---
    out.append(f'<rect x="18" y="14" width="510" height="380" rx="8" fill="{C["paper"]}" stroke="{C["hairline"]}" stroke-width="1"/>')
    out.append(panel_head(32, 36, "A", "Models catch flipped & faulty samples in PC space"))
    out.append('<text x="32" y="53" class="t-note">252 runs (7 models × 12 cohorts from 4 GEO studies: 8 faulty, 4 clean)</text>')

    # Legend inside Panel A
    leg_items = [
        (32, "#c6c1b8", "DE output only"),
        (142, C["teal"], "Neutral 4-panel QC PNG"),
        (308, C["green"], "Workflow (PNG + pair QC)"),
    ]
    for lx, col, txt in leg_items:
        out.append(f'<rect x="{lx}" y="63" width="10" height="10" rx="2" fill="{col}"/>')
        out.append(f'<text x="{lx + 15}" y="72" class="t-note" style="font-size:10px;">{txt}</text>')

    cats = [
        ("pair_inversion", "Pair inversions", "5 cohorts (incl. real swap)"),
        ("shallow_outlier", "Shallow library", "0.51M vs. 15-28M reads"),
        ("cross_sex_swap", "Cross-sex swap", "XIST vs. Y-chr (Panel D)"),
        ("batch_split", "Unmodeled batch", "Subtle 2-vs-3 split (n=5)"),
        ("none", "Clean controls", "4 clean cohorts (spec.)"),
    ]

    ax0, ax1 = 186.0, 444.0
    for pct in (0, 50, 100):
        xx = ax0 + (pct / 100.0) * (ax1 - ax0)
        out.append(f'<line x1="{xx:.1f}" y1="84" x2="{xx:.1f}" y2="332" class="grid"/>')
        out.append(f'<text x="{xx:.1f}" y="346" text-anchor="middle" class="t-tick">{pct}%</text>')
    out.append(f'<line x1="{ax0}" y1="332" x2="{ax1}" y2="332" class="ax"/>')

    row_ys = [106, 154, 202, 250, 306]
    out.append(f'<line x1="32" y1="278" x2="514" y2="278" stroke="{C["hairline"]}" stroke-width="1" stroke-dasharray="3 3"/>')

    arm_styles = [
        ("de_only", -11.5, "#c6c1b8", C["axis"], "DE output only"),
        ("visual_only", -2.5, C["teal"], C["teal"], "Neutral 4-panel QC PNG"),
        ("workflow_full", 6.5, C["green"], C["green"], "Workflow (PNG + pair QC)"),
    ]

    for idx, (ft, lbl1, lbl2) in enumerate(cats):
        cy = row_ys[idx]
        out.append(f'<text x="{ax0 - 10:.1f}" y="{cy - 1}" text-anchor="end" style="font-size:11px;font-weight:600;fill:{C["ink"]};">{esc(lbl1)}</text>')
        out.append(f'<text x="{ax0 - 10:.1f}" y="{cy + 12}" text-anchor="end" class="t-note" style="font-size:9.3px;">{esc(lbl2)}</text>')

        de_ok, de_n = cat_stat(ft, "de_only")
        vi_ok, vi_n = cat_stat(ft, "visual_only")
        wf_ok, wf_n = cat_stat(ft, "workflow_full")

        for arm, dy, fill, tcol, albl in arm_styles:
            ok, tot = cat_stat(ft, arm)
            pct = (ok / tot) if tot else 0.0
            bw = pct * (ax1 - ax0)
            by = cy + dy
            tip = f"{lbl1} ({albl}): {ok}/{tot} ({pct*100:.0f}%)"
            if bw > 0:
                out.append(f'<rect x="{ax0:.1f}" y="{by:.1f}" width="{bw:.1f}" height="7.5" rx="2" fill="{fill}" data-tip="{esc(tip)}"/>')
            else:
                out.append(f'<line x1="{ax0:.1f}" y1="{by:.1f}" x2="{ax0:.1f}" y2="{by + 7.5:.1f}" stroke="{C["axis"]}" stroke-width="1.8" data-tip="{esc(tip)}"/>')

        if ft == "none":
            out.append(f'<text x="{ax0 + 6:.1f}" y="{cy - 5.1:.1f}" style="font-size:7.6px;font-weight:700;fill:#4d473f;">DE only rubber-stamps all 84/84 clean</text>')
            out.append(f'<text x="{ax1 + 8:.1f}" y="{cy - 1}" style="font-size:9.8px;font-weight:700;fill:{C["green"]};">{wf_ok}/{wf_n} clean</text>')
            out.append(f'<text x="{ax1 + 8:.1f}" y="{cy + 11}" class="t-note" style="font-size:9.1px;">6/7 models 0 FP</text>')
        elif ft == "batch_split":
            out.append(f'<text x="{ax1 + 8:.1f}" y="{cy - 1}" style="font-size:9.8px;font-weight:700;fill:{C["green"]};">{de_ok} → {vi_ok} → {wf_ok}/{wf_n}</text>')
            out.append(f'<text x="{ax1 + 8:.1f}" y="{cy + 11}" class="t-note" style="font-size:9.1px;">frontier only</text>')
        else:
            out.append(f'<text x="{ax1 + 8:.1f}" y="{cy + 4}" style="font-size:10.5px;font-weight:700;fill:{C["green"]};">0 → {vi_ok}/{vi_n}</text>')

    f_de, f_tot = fault_tot("de_only")
    f_vi, _ = fault_tot("visual_only")
    f_wf, _ = fault_tot("workflow_full")
    out.append(
        f'<text x="32" y="366" class="t-note" style="font-size:9.8px;">'
        f'<tspan font-weight="700" fill="{C["ink"]}">All 8 faulty cohorts:</tspan> '
        f'{f_de}/{f_tot} DE only → <tspan font-weight="700" fill="{C["teal"]}">{f_vi}/{f_tot} ({100*f_vi/f_tot:.0f}%)</tspan> neutral PNG → '
        f'<tspan font-weight="700" fill="{C["green"]}">{f_wf}/{f_tot} ({100*f_wf/f_tot:.0f}%)</tspan> workflow.'
        f'</text>'
    )
    out.append(
        '<text x="32" y="381" class="t-note" style="font-size:9.5px;">Opus, Sonnet &amp; Sol hit 12/12 with workflow. Terra, DeepSeek &amp; Haiku hit 11/12 (0 false positives).</text>'
    )

    # --- Panel B: Deterministic count-level QC boundary (exact 140 planted copies on GSE138485) ---
    out.append(f'<rect x="542" y="14" width="340" height="380" rx="8" fill="{C["paper"]}" stroke="{C["hairline"]}" stroke-width="1"/>')
    out.append(panel_head(556, 36, "B", "Where count-level QC stops"))
    out.append('<text x="556" y="53" class="t-note">Deterministic rules across all 140 planted copies (GSE138485)</text>')

    # Exact 140 planted-fault copies on GSE138485: 10+10+10+10+30+30+30+10 = 140
    faults = [
        ("Within-pair label swap", 10, 10, 0, None),
        ("Stomach tumor (100%)", 10, 10, 0, None),
        ("Stomach tumor (50%)", 3, 10, 0, None),
        ("Stomach tumor (25%)", 1, 10, 0, None),
        ("Other-study liver", 9, 30, 0, "9/30 (25-100%)"),
        ("Same-study liver", 1, 30, 0, "1/30 (25-100%)"),
        ("Own normal mix", 0, 30, 0, "0/30 (30-70%)"),
        ("Between-patient swap", 0, 10, 3, "3/10 sex"),
    ]

    bx0, bx1 = 696.0, 804.0
    for pct in (0, 50, 100):
        xx = bx0 + (pct / 100.0) * (bx1 - bx0)
        out.append(f'<line x1="{xx:.1f}" y1="70" x2="{xx:.1f}" y2="306" class="grid"/>')
        out.append(f'<text x="{xx:.1f}" y="320" text-anchor="middle" class="t-tick">{pct}%</text>')
    out.append(f'<line x1="{bx0}" y1="306" x2="{bx1}" y2="306" class="ax"/>')

    for idx, (label, qc_n, tot_n, sex_n, custom_lbl) in enumerate(faults):
        ry = 85 + idx * 29 + (5 if idx >= 4 else 0)
        out.append(f'<text x="{bx0 - 8:.1f}" y="{ry + 3.5}" text-anchor="end" class="t-muted" style="font-size:10px;">{esc(label)}</text>')
        bw = (qc_n / tot_n) * (bx1 - bx0)
        if qc_n > 0:
            out.append(f'<rect x="{bx0:.1f}" y="{ry - 5.5}" width="{max(3.0, bw):.1f}" height="11" rx="2" fill="{C["green"]}" data-tip="{esc(label)}: {qc_n}/{tot_n} flagged by count QC"/>')
            txt = custom_lbl or f"{qc_n}/{tot_n}"
            out.append(f'<text x="{bx0 + max(3.0, bw) + 6:.1f}" y="{ry + 3.5}" style="font-size:9.8px;font-weight:700;fill:{C["green"]};">{esc(txt)}</text>')
        elif sex_n > 0:
            sw = (sex_n / tot_n) * (bx1 - bx0)
            out.append(f'<rect x="{bx0:.1f}" y="{ry - 5.5}" width="{sw:.1f}" height="11" rx="2" fill="{C["teal"]}" data-tip="Between-patient swap: 0/10 count QC, 3/10 caught by sex markers"/>')
            out.append(f'<text x="{bx0 + sw + 6:.1f}" y="{ry + 3.5}" style="font-size:9.8px;font-weight:700;fill:{C["teal"]};">{esc(custom_lbl)}</text>')
        else:
            out.append(f'<line x1="{bx0:.1f}" y1="{ry - 5.5}" x2="{bx0:.1f}" y2="{ry + 5.5}" stroke="{C["axis"]}" stroke-width="2"/>')
            out.append(f'<text x="{bx0 + 7:.1f}" y="{ry + 3.5}" class="t-tick" style="font-size:9.6px;">{esc(custom_lbl or f"0/{tot_n}")}</text>')

    out.append(f'<rect x="556" y="336" width="9" height="9" rx="2" fill="{C["green"]}"/>')
    out.append('<text x="570" y="344" class="t-note" style="font-size:9.5px;">Count QC rule</text>')
    out.append(f'<rect x="656" y="336" width="9" height="9" rx="2" fill="{C["teal"]}"/>')
    out.append('<text x="670" y="344" class="t-note" style="font-size:9.5px;">Sex-marker rule (cross-sex)</text>')
    out.append('<text x="556" y="366" class="t-note" style="font-size:9.5px;">Same-sex swaps &amp; normal admixtures leave no</text>')
    out.append('<text x="556" y="381" class="t-note" style="font-size:9.5px;">count fingerprint. DNA &amp; record checks stay essential.</text>')

    out.append("</svg>\n")
    return "".join(out)


def compute_venn_counts(accession: str) -> dict[str, int]:
    """Compute exact 7-region 3-method overlap counts (5% FDR) from saved method-results.tsv.gz."""
    path = ROOT / "worked-examples" / accession / "tables" / "method-results.tsv.gz"
    d_set, e_set, l_set = set(), set(), set()
    with gzip.open(path, "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            g = row["gene_id"]
            for col, target in (("deseq2_fdr", d_set), ("edger_fdr", e_set), ("limma_voom_fdr", l_set)):
                val = row.get(col)
                if val not in (None, "", "NA") and float(val) < 0.05:
                    target.add(g)
    return {
        "D": len(d_set - e_set - l_set),
        "E": len(e_set - d_set - l_set),
        "L": len(l_set - d_set - e_set),
        "DE": len((d_set & e_set) - l_set),
        "DL": len((d_set & l_set) - e_set),
        "EL": len((e_set & l_set) - d_set),
        "ALL": len(d_set & e_set & l_set),
        "tot_D": len(d_set),
        "tot_E": len(e_set),
        "tot_L": len(l_set),
    }


def build_fig5_method_sensitivity() -> str:
    """Figure 5 (v3): Three clinical drug trial cards with exact 3-circle DESeq2/edgeR/limma-voom Venn diagrams."""
    w, h = 900, 384
    out = [
        svg_open(
            w,
            h,
            "Three clinical drug trials comparing DESeq2, edgeR, and limma-voom gene overlaps via Venn diagrams",
            extra_style=(
                f"  .t-vnum {{ font-size: 10.5px; font-weight: 600; fill: {C['subtle']}; }}\n"
                f"  .t-vlab {{ font-size: 9.5px; font-weight: 700; }}\n"
            ),
        )
    ]

    # Shared legend at top
    out.append(f'<text x="24" y="25" style="font-size:11.5px;font-weight:700;fill:{C["subtle"]};">Genes at 5% FDR across three RNA-seq methods:</text>')
    for lx, col, name in [(342, C["green"], "DESeq2"), (418, C["teal"], "edgeR"), (486, C["ochre"], "limma-voom")]:
        out.append(f'<circle cx="{lx}" cy="21" r="5" fill="{col}" fill-opacity="0.24" stroke="{col}" stroke-width="1.5"/>')
        out.append(f'<text x="{lx + 9}" y="25" style="font-size:11.5px;font-weight:600;fill:{C["ink"]};">{name}</text>')
    out.append(f'<circle cx="590" cy="21" r="5" fill="none" stroke="{C["axis_light"]}" stroke-width="1.3" stroke-dasharray="2.5 2"/>')
    out.append('<text x="599" y="25" class="t-note">0 genes called</text>')

    cards = [
        {
            "acc": "GSE250355",
            "drug": "Denosumab",
            "sub": "Bone lesions · GSE250355 · 6 pairs",
            "status": "Sturdy consensus signal",
            "col": C["green"],
            "bg": C["surface_green"],
            "note": "Confirms paper's SOST & BGLAP rise.",
            "call1": "Scientist call: confirm with histology",
            "call2": "that signal isn't just cell-mix shift.",
        },
        {
            "acc": "GSE231692",
            "drug": "Tocilizumab",
            "sub": "Skin biopsies · GSE231692 · 10 pairs",
            "status": "Fragile single-method hit",
            "col": C["ochre"],
            "bg": "#fbf6eb",
            "note": "Only 1 of 4 survives dropping a patient.",
            "call1": "Scientist call: treated arm alone",
            "call2": "cannot prove effect without placebo.",
        },
        {
            "acc": "GSE253495",
            "drug": "Upadacitinib",
            "sub": "Monocytes · GSE253495 · 3 pairs",
            "status": "Likely carryover signal",
            "col": C["teal"],
            "bg": C["surface_teal"],
            "note": "4 of 7 hits are B-cell / Ig transcripts.",
            "call1": "Scientist call: treat as exploratory.",
            "call2": "Paper's flow cytometry is stronger.",
        },
    ]

    cw, gap, x0, y0, ch = 272, 18, 24, 42, 328
    for idx, card in enumerate(cards):
        v = compute_venn_counts(card["acc"])
        cx = x0 + idx * (cw + gap)
        col, bg = card["col"], card["bg"]
        out.append(f'<rect x="{cx}" y="{y0}" width="{cw}" height="{ch}" rx="8" fill="#ffffff" stroke="{C["hairline"]}" stroke-width="1.2"/>')
        out.append(f'<rect x="{cx}" y="{y0}" width="{cw}" height="28" rx="8" fill="{bg}"/>')
        out.append(f'<rect x="{cx}" y="{y0 + 20}" width="{cw}" height="8" fill="{bg}"/>')
        out.append(f'<circle cx="{cx + 14}" cy="{y0 + 14}" r="3.8" fill="{col}"/>')
        out.append(f'<text x="{cx + 24}" y="{y0 + 18}" style="font-size:11px;font-weight:700;fill:{col};">{esc(card["status"])}</text>')

        out.append(f'<text x="{cx + 14}" y="{y0 + 50}" style="font-size:15px;font-weight:700;fill:{C["ink"]};">{esc(card["drug"])}</text>')
        out.append(f'<text x="{cx + 14}" y="{y0 + 66}" class="t-note">{esc(card["sub"])}</text>')

        vcx = cx + cw / 2.0
        vcy = y0 + 154.0
        r = 46.0
        d_x, d_y = vcx, vcy - 23.0
        e_x, e_y = vcx - 25.0, vcy + 18.0
        l_x, l_y = vcx + 25.0, vcy + 18.0

        has_el = (v["tot_E"] > 0) or (v["tot_L"] > 0)
        tip = f'{card["drug"]}: DESeq2 {v["tot_D"]:,}, edgeR {v["tot_E"]:,}, limma-voom {v["tot_L"]:,} ({v["ALL"]:,} shared by all 3)'
        if has_el:
            out.append(f'<circle cx="{d_x:.1f}" cy="{d_y:.1f}" r="{r}" fill="{C["green"]}" fill-opacity="0.16" stroke="{C["green"]}" stroke-width="1.5" data-tip="{esc(tip)}"/>')
            out.append(f'<circle cx="{e_x:.1f}" cy="{e_y:.1f}" r="{r}" fill="{C["teal"]}" fill-opacity="0.16" stroke="{C["teal"]}" stroke-width="1.5" data-tip="{esc(tip)}"/>')
            out.append(f'<circle cx="{l_x:.1f}" cy="{l_y:.1f}" r="{r}" fill="{C["ochre"]}" fill-opacity="0.16" stroke="{C["ochre"]}" stroke-width="1.5" data-tip="{esc(tip)}"/>')
            out.append(f'<text x="{d_x:.1f}" y="{d_y - r - 6:.1f}" text-anchor="middle" class="t-vlab" style="fill:{C["green"]};">DESeq2</text>')
            out.append(f'<text x="{e_x - 36:.1f}" y="{e_y + r + 11:.1f}" text-anchor="middle" class="t-vlab" style="fill:{C["teal"]};">edgeR</text>')
            out.append(f'<text x="{l_x + 36:.1f}" y="{l_y + r + 11:.1f}" text-anchor="middle" class="t-vlab" style="fill:{C["ochre"]};">limma-voom</text>')
            out.append(f'<text x="{d_x:.1f}" y="{d_y - 16:.1f}" text-anchor="middle" class="t-vnum">{v["D"]}</text>')
            out.append(f'<text x="{e_x - 21:.1f}" y="{e_y + 16:.1f}" text-anchor="middle" class="t-vnum">{v["E"]}</text>')
            out.append(f'<text x="{l_x + 21:.1f}" y="{l_y + 16:.1f}" text-anchor="middle" class="t-vnum">{v["L"]}</text>')
            out.append(f'<text x="{vcx - 26:.1f}" y="{vcy - 6:.1f}" text-anchor="middle" style="font-size:9.5px;fill:{C["subtle"]};">{v["DE"]}</text>')
            out.append(f'<text x="{vcx + 26:.1f}" y="{vcy - 6:.1f}" text-anchor="middle" style="font-size:9.5px;fill:{C["subtle"]};">{v["DL"]}</text>')
            out.append(f'<text x="{vcx:.1f}" y="{vcy + 33:.1f}" text-anchor="middle" style="font-size:9.5px;fill:{C["subtle"]};">{v["EL"]}</text>')
            out.append(f'<circle cx="{vcx:.1f}" cy="{vcy + 6:.1f}" r="15.5" fill="{C["green"]}" data-tip="{esc(tip)}"/>')
            out.append(f'<text x="{vcx:.1f}" y="{vcy + 10.5:.1f}" text-anchor="middle" style="font-size:12px;font-weight:700;fill:#ffffff;">{v["ALL"]}</text>')
        else:
            out.append(f'<circle cx="{e_x:.1f}" cy="{e_y:.1f}" r="{r}" fill="none" stroke="{C["axis_light"]}" stroke-width="1.3" stroke-dasharray="3.5 3"/>')
            out.append(f'<circle cx="{l_x:.1f}" cy="{l_y:.1f}" r="{r}" fill="none" stroke="{C["axis_light"]}" stroke-width="1.3" stroke-dasharray="3.5 3"/>')
            out.append(f'<circle cx="{d_x:.1f}" cy="{d_y:.1f}" r="{r}" fill="{C["green"]}" fill-opacity="0.16" stroke="{C["green"]}" stroke-width="1.5" data-tip="{esc(tip)}"/>')
            out.append(f'<text x="{d_x:.1f}" y="{d_y - r - 6:.1f}" text-anchor="middle" class="t-vlab" style="fill:{C["green"]};">DESeq2</text>')
            out.append(f'<text x="{e_x - 36:.1f}" y="{e_y + r + 11:.1f}" text-anchor="middle" class="t-vlab" style="fill:{C["axis"]};">edgeR (0)</text>')
            out.append(f'<text x="{l_x + 36:.1f}" y="{l_y + r + 11:.1f}" text-anchor="middle" class="t-vlab" style="fill:{C["axis"]};">limma (0)</text>')
            out.append(f'<text x="{d_x:.1f}" y="{d_y - 11:.1f}" text-anchor="middle" style="font-size:14px;font-weight:700;fill:{C["green"]};">{v["D"]}</text>')
            out.append(f'<circle cx="{vcx:.1f}" cy="{vcy + 6:.1f}" r="13" fill="{C["surface"]}" stroke="{C["hairline"]}" stroke-width="1" data-tip="{esc(tip)}"/>')
            out.append(f'<text x="{vcx:.1f}" y="{vcy + 10:.1f}" text-anchor="middle" style="font-size:11.5px;font-weight:700;fill:{C["axis"]};">0</text>')

        out.append(f'<text x="{cx + 14}" y="{y0 + 249}" class="t-note">{esc(card["note"])}</text>')
        out.append(f'<line x1="{cx + 14}" y1="{y0 + 262}" x2="{cx + cw - 14}" y2="{y0 + 262}" stroke="{C["hairline"]}" stroke-width="1"/>')
        out.append(f'<text x="{cx + 14}" y="{y0 + 283}" style="font-size:11.5px;font-weight:700;fill:{C["ink"]};">{esc(card["call1"])}</text>')
        out.append(f'<text x="{cx + 14}" y="{y0 + 300}" class="t-note">{esc(card["call2"])}</text>')

    out.append("</svg>\n")
    return "".join(out)


GH_BASE = "https://github.com/orchestrated-bio/geo-expression-workflow/blob/main/"


def resolve_pdf_href(href: str) -> str:
    if href.startswith(("http://", "https://", "mailto:", "#")):
        return href
    if href.startswith("../"):
        return GH_BASE + href[3:]
    return GH_BASE + "whitepaper/" + href


def md_to_html(md_text: str) -> tuple[str, list[tuple[str, str]]]:
    lines = md_text.splitlines()
    html_parts: list[str] = []
    toc: list[tuple[str, str]] = []
    i = 0

    def inline(s: str) -> str:
        s = re.sub(
            r"\[([^\]]+)\]\(([^)]+)\)",
            lambda m: f'<a href="{esc(resolve_pdf_href(m.group(2)))}">{esc(m.group(1))}</a>',
            s,
        )
        parts = re.split(r"(<[^>]+>)", s)
        out_p = []
        for idx, p in enumerate(parts):
            if idx % 2 == 1:
                out_p.append(p)
            else:
                p = re.sub(r"`([^`]+)`", lambda m: f"<code>{esc(m.group(1))}</code>", p)
                p = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", p)
                p = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", p)
                out_p.append(p)
        return "".join(out_p)

    while i < len(lines):
        stripped = lines[i].strip()
        if not stripped:
            i += 1
            continue
        if stripped == "---":
            html_parts.append("<hr/>")
            i += 1
            continue
        if stripped.startswith("# "):
            html_parts.append(f"<h1>{inline(stripped[2:].strip())}</h1>")
            i += 1
            continue
        if stripped.startswith("## "):
            heading = stripped[3:].strip()
            slug = re.sub(r"[^a-z0-9]+", "-", heading.lower()).strip("-")
            toc.append((slug, heading))
            html_parts.append(f'<h2 id="{slug}">{inline(heading)}</h2>')
            i += 1
            continue
        m_img = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", stripped)
        if m_img:
            alt, src = m_img.group(1), m_img.group(2)
            caption = ""
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("**Figure "):
                caption = lines[j].strip()
                i = j + 1
            elif j < len(lines) and lines[j].strip().startswith("*") and lines[j].strip().endswith("*"):
                caption = lines[j].strip()[1:-1]
                i = j + 1
            else:
                i += 1
            svg_path = WP_DIR / src
            if svg_path.suffix == ".svg" and svg_path.exists():
                svg_content = svg_path.read_text(encoding="utf-8")
                fig_html = f'<figure class="wp-fig"><div class="wp-svg">{svg_content}</div>'
            else:
                fig_html = f'<figure class="wp-fig"><img src="../{esc(src)}" alt="{esc(alt)}"/>'
            if caption:
                fig_html += f"<figcaption>{inline(caption)}</figcaption>"
            fig_html += "</figure>"
            html_parts.append(fig_html)
            continue
        if stripped.startswith("> "):
            bq_lines = []
            while i < len(lines) and lines[i].strip().startswith(">"):
                bq_lines.append(re.sub(r"^>\s?", "", lines[i].strip()))
                i += 1
            html_parts.append(f'<blockquote class="wp-callout"><p>{inline(" ".join(bq_lines))}</p></blockquote>')
            continue
        if stripped.startswith("- "):
            items = []
            while i < len(lines) and lines[i].strip().startswith("- "):
                items.append(f"<li>{inline(lines[i].strip()[2:])}</li>")
                i += 1
            html_parts.append("<ul>" + "".join(items) + "</ul>")
            continue
        if re.match(r"^\d+\.\s+", stripped):
            items = []
            while i < len(lines) and re.match(r"^\d+\.\s+", lines[i].strip()):
                items.append(f"<li>{inline(re.sub(r'^\\d+\\.\\s+', '', lines[i].strip()))}</li>")
                i += 1
            html_parts.append("<ol>" + "".join(items) + "</ol>")
            continue
        if stripped.startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("| ---"):
            headers = [c.strip() for c in stripped.strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            th = "".join(f"<th>{inline(h)}</th>" for h in headers)
            tb = "".join("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in row) + "</tr>" for row in rows)
            tbl_cls = ' class="wp-table-split"' if len(headers) == 5 and "Lower-cost" in headers[3] else ""
            tcap_html = ""
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("**Table "):
                tcap_html = f'<p class="wp-table-cap">{inline(lines[j].strip())}</p>'
                i = j + 1
            html_parts.append(f'<div class="wp-table-wrap"><table{tbl_cls}><thead><tr>{th}</tr></thead><tbody>{tb}</tbody></table>{tcap_html}</div>')
            continue
        if len(html_parts) == 1 and stripped.startswith("*") and stripped.endswith("*"):
            html_parts.append(f'<p class="wp-subtitle">{inline(stripped[1:-1])}</p>')
            i += 1
            continue
        if len(html_parts) in (1, 2) and "Orchestrated Biosciences" in stripped:
            html_parts.append(f'<p class="wp-byline">{inline(stripped)}</p>')
            i += 1
            continue
        para_lines = [stripped]
        i += 1
        while (
            i < len(lines)
            and lines[i].strip()
            and not lines[i].strip().startswith(("#", "-", "|", "!["))
            and not re.match(r"^\d+\.\s+", lines[i].strip())
            and lines[i].strip() != "---"
        ):
            para_lines.append(lines[i].strip())
            i += 1
        html_parts.append(f"<p>{inline(' '.join(para_lines))}</p>")

    return "\n".join(html_parts), toc


def build_print_html() -> str:
    md_text = (WP_DIR / "whitepaper.md").read_text(encoding="utf-8")
    body_html, _ = md_to_html(md_text)

    return f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8"/>
  <title>How to trust AI for bioinformatics · Orchestrated Biosciences</title>
  <style>
    @page {{
      size: letter;
      margin: 0.56in 0.68in 0.62in 0.68in;
      @bottom-center {{
        content: "Orchestrated Biosciences  ·  Page " counter(page) " of " counter(pages);
        font-family: 'Helvetica Neue', Helvetica, Arial, sans-serif;
        font-size: 7.8pt;
        color: #8a8378;
      }}
    }}
    :root {{
      --paper: #ffffff;
      --surface: #f7f6f3;
      --ink: #1f1b16;
      --subtle: #5e574c;
      --axis: #7a7368;
      --hairline: #e5e3de;
      --green: #1b5e43;
      --font: 'Helvetica Neue', Helvetica, Arial, -apple-system, sans-serif;
    }}
    * {{ box-sizing: border-box; }}
    body {{
      margin: 0;
      background: var(--paper);
      color: var(--ink);
      font-family: var(--font);
      font-size: 9.05pt;
      line-height: 1.38;
      -webkit-font-smoothing: antialiased;
      print-color-adjust: exact;
      -webkit-print-color-adjust: exact;
    }}
    .eyebrow {{
      font-size: 7.6pt;
      font-weight: 700;
      letter-spacing: 0.08em;
      text-transform: uppercase;
      color: var(--green);
      margin: 0 0 2pt;
    }}
    h1 {{
      font-size: 19pt;
      line-height: 1.12;
      letter-spacing: -0.02em;
      margin: 0 0 3pt;
      font-weight: 700;
    }}
    .wp-byline {{
      font-size: 8.6pt;
      color: var(--axis);
      margin: 0 0 8pt;
      padding-bottom: 6pt;
      border-bottom: 1px solid var(--hairline);
    }}
    blockquote.wp-callout {{
      margin: 0 0 8pt;
      padding: 7pt 11pt;
      background: var(--surface);
      border-left: 3pt solid var(--green);
      border-radius: 0 4pt 4pt 0;
      font-size: 8.7pt;
      line-height: 1.38;
      break-inside: avoid;
    }}
    blockquote.wp-callout p {{ margin: 0; }}
    h2 {{
      font-size: 11.8pt;
      line-height: 1.2;
      letter-spacing: -0.01em;
      margin: 10pt 0 4pt;
      font-weight: 700;
      break-after: avoid;
      page-break-after: avoid;
    }}
    #visual-checks-enable-efficient-review-and-confidence-in-the-analysis,
    #workflows-enable-fast-models-to-match-frontier-accuracy,
    #outsource-the-boring-stuff-keep-the-human-judgment {{
      break-before: page;
      page-break-before: always;
      margin-top: 0;
    }}
    p {{ margin: 0 0 5.5pt; }}
    ul, ol {{ margin: 0 0 6pt; padding-left: 14pt; }}
    li {{ margin-bottom: 2pt; }}
    a {{ color: var(--green); text-decoration: underline; text-underline-offset: 2px; }}
    code {{
      font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace;
      font-size: 0.88em;
      background: var(--surface);
      padding: 1px 4px;
      border-radius: 3px;
    }}
    hr {{ border: 0; border-top: 1px solid var(--hairline); margin: 14pt 0 10pt; }}
    figure.wp-fig {{
      margin: 5pt 0 7pt;
      break-inside: avoid;
      page-break-inside: avoid;
    }}
    .wp-svg svg {{ width: 100%; height: auto; display: block; }}
    figure.wp-fig:first-of-type .wp-svg svg {{
      width: 4.95in;
      height: 2.18in;
      margin: 0 auto;
    }}
    figcaption {{
      margin-top: 5pt;
      font-size: 8.4pt;
      line-height: 1.38;
      color: var(--subtle);
    }}
    figcaption strong {{ color: var(--ink); }}
    .wp-table-wrap {{
      margin: 9pt 0 11pt;
      break-inside: avoid;
      page-break-inside: avoid;
    }}
    .wp-table-cap {{
      margin: 5pt 0 0;
      font-size: 8.4pt;
      line-height: 1.38;
      color: var(--subtle);
    }}
    .wp-table-cap strong {{ color: var(--ink); }}
    table {{
      width: 100%;
      border-collapse: collapse;
      font-size: 8.7pt;
      line-height: 1.36;
    }}
    th, td {{
      text-align: left;
      vertical-align: top;
      padding: 5.5pt 7.5pt;
      border-bottom: 1px solid var(--hairline);
    }}
    th {{
      font-weight: 700;
      color: var(--ink);
      background: var(--surface);
      border-top: 1px solid #d4d0c7;
      border-bottom: 1px solid #d4d0c7;
    }}
    table.wp-table-split th:nth-child(2), table.wp-table-split td:nth-child(2) {{
      border-left: 1px solid var(--hairline);
    }}
    table.wp-table-split th:nth-child(4), table.wp-table-split td:nth-child(4) {{
      border-left: 1.5pt solid #cbc6bc;
    }}
    table.wp-table-split td strong {{ color: var(--green); }}
  </style>
</head>
<body>
  <div class="eyebrow">Orchestrated Biosciences · White Paper</div>
  <article>
    {body_html}
  </article>
</body>
</html>
"""


def find_chrome() -> str | None:
    candidates = [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        shutil.which("google-chrome"),
        shutil.which("chromium"),
        shutil.which("chromium-browser"),
    ]
    for c in candidates:
        if c and pathlib.Path(c).exists():
            return c
    return None


def main() -> None:
    IMG_DIR.mkdir(parents=True, exist_ok=True)

    figs = {
        "fig-1-workflow-overview.svg": build_fig1_option_a(),
        "fig-2-worked-example-readout.svg": build_fig2_worked_example(),
        "fig-3-workflow-vs-raw-ai.svg": build_fig3_workflow_vs_raw(),
        "fig-s2-method-sensitivity.svg": build_fig5_method_sensitivity(),
        "fig-s4-pc-space-and-qc-limits.svg": build_fig_s7_pc_space_and_qc_limits(),
    }
    for name, content in figs.items():
        path = IMG_DIR / name
        path.write_text(content, encoding="utf-8")
        print(f"Wrote {path.relative_to(ROOT)} ({len(content):,} bytes)")

    chrome = find_chrome()
    pdf_path = WP_DIR / "How-to-Trust-AI-for-Bioinformatics.pdf"
    if chrome:
        with tempfile.TemporaryDirectory() as tmpdir:
            html_path = pathlib.Path(tmpdir) / "whitepaper-print.html"
            html_path.write_text(build_print_html(), encoding="utf-8")
            subprocess.run(
                [
                    chrome,
                    "--headless=new",
                    "--disable-gpu",
                    "--no-pdf-header-footer",
                    f"--print-to-pdf={pdf_path}",
                    html_path.as_uri(),
                ],
                check=True,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
            )
        print(f"Wrote {pdf_path.relative_to(ROOT)} ({pdf_path.stat().st_size:,} bytes)")
    else:
        print("Skipped PDF generation (Chrome/Chromium not found); SVGs updated cleanly.")


if __name__ == "__main__":
    main()
