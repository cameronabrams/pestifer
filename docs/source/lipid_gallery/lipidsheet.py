"""Draw a gallery contact sheet as SVG: one tile per conformer, sticks colored by element.

Replaces a VMD + ImageMagick pipeline that wrote PNGs.  The view is the one ``lipidsnap.tcl``
used -- the membrane normal up the page, turned 15 degrees about it -- and so is the scale rule:
every conformer of an entry shares one scale, so a folded conformer is not silently zoomed up to
fill its tile and read as normal.

Hydrogens bonded to carbon are not drawn; hydrogens on O and N are, since they say where the
head group's donors are.  Sticks are painted far to near, each with a thin dark outline, so a
chain passing behind another stays readable without lighting.
"""
from __future__ import annotations

import math

import numpy as np

STICK_RADIUS = 0.28            # A, VMD Licorice 0.28 as lipidsnap.tcl drew it
P_RADIUS = 0.55                # A, the phosphorus marker
OUTLINE_PX = 1.2
COLORS = {'C': '#b3b3b3', 'O': '#e00000', 'N': '#2040ff', 'P': '#b38f5c', 'S': '#e6c619',
          'H': '#ffffff'}
OUTLINE = '#404040'


def element_of(name: str) -> str:
    """CHARMM atom name -> element: the first letter.  Lipid topologies use only C, H, O, N, P
    and S, and two-letter matching reads a cardiolipin's CA16 as calcium."""
    for ch in name:
        if ch.isalpha():
            return ch.upper()
    return 'C'


def psf_bonds(psf) -> list[tuple[int, int]]:
    """Zero-based bonded pairs from a PSF's !NBOND section."""
    lines = open(psf).read().splitlines()
    for k, ln in enumerate(lines):
        if '!NBOND' in ln:
            n = int(ln.split()[0])
            vals = []
            for row in lines[k + 1:]:
                if not row.strip():
                    break
                vals += [int(v) for v in row.split()]
            if len(vals) != 2 * n:
                raise ValueError(f'{psf}: !NBOND says {n}, read {len(vals) // 2}')
            return [(vals[i] - 1, vals[i + 1] - 1) for i in range(0, len(vals), 2)]
    raise ValueError(f'{psf}: no !NBOND section')


def drawn_atoms(names, bonds) -> np.ndarray:
    """Mask of the atoms drawn: every heavy atom, and every hydrogen not bonded to carbon."""
    elem = [element_of(n) for n in names]
    keep = np.array([e != 'H' for e in elem])
    for i, j in bonds:
        for h, x in ((i, j), (j, i)):
            if elem[h] == 'H' and elem[x] in ('O', 'N', 'S'):
                keep[h] = True
    return keep


def project(xyz, tilt):
    """Screen x, screen y (up) and depth (toward the viewer) for VMD's ``rotate x by -90;
    rotate y by <tilt>``: the conformer's z is up the page."""
    c, s = math.cos(tilt), math.sin(tilt)
    return np.column_stack([xyz[:, 0] * c - xyz[:, 1] * s, xyz[:, 2], -xyz[:, 0] * s - xyz[:, 1] * c])


def tile_elements(names, xyz, bonds, keep, px_per_a, tilt, x0, y0, tile_w, tile_h):
    """SVG elements for one conformer, centered on the mean of its drawn atoms, painted far to
    near.  Returns the elements and the drawn bounding box in sheet pixels."""
    elem = [element_of(n) for n in names]
    scr = project(xyz - xyz[keep].mean(axis=0), tilt)
    px = np.column_stack([x0 + tile_w / 2 + scr[:, 0] * px_per_a, y0 + tile_h / 2 - scr[:, 1] * px_per_a])
    w = 2 * STICK_RADIUS * px_per_a
    items = []                                      # (depth, svg)
    for i, j in bonds:
        if not (keep[i] and keep[j]):
            continue
        (xi, yi), (xj, yj) = px[i], px[j]
        depth = (scr[i, 2] + scr[j, 2]) / 2
        seg = [f'<path class="o" d="M{xi:.1f} {yi:.1f}L{xj:.1f} {yj:.1f}"/>']
        if elem[i] == elem[j]:
            seg.append(f'<path class="{elem[i]}" d="M{xi:.1f} {yi:.1f}L{xj:.1f} {yj:.1f}"/>')
        else:
            xm, ym = (xi + xj) / 2, (yi + yj) / 2
            seg.append(f'<path class="{elem[i]}" d="M{xi:.1f} {yi:.1f}L{xm:.1f} {ym:.1f}"/>')
            seg.append(f'<path class="{elem[j]}" d="M{xm:.1f} {ym:.1f}L{xj:.1f} {yj:.1f}"/>')
        items.append((depth, ''.join(seg)))
    r = P_RADIUS * px_per_a
    for k, e in enumerate(elem):
        if e == 'P':
            items.append((scr[k, 2] + 1e-3, f'<circle class="p" cx="{px[k, 0]:.1f}" cy="{px[k, 1]:.1f}" r="{r:.1f}"/>'))
    items.sort(key=lambda t: t[0])
    pad = max(w / 2, r) + OUTLINE_PX
    d = px[keep]
    box = (d[:, 0].min() - pad, d[:, 1].min() - pad, d[:, 0].max() + pad, d[:, 1].max() + pad)
    return [s for _, s in items], box, w


def write_sheet(conformers, bonds, px_per_a, tilt, tile_w, tile_h, columns, out_svg):
    """``conformers``: list of (atom names, xyz).  Writes the sheet and checks every tile drew
    something and stays inside its own tile."""
    n = len(conformers)
    cols = min(columns, n)
    rows = math.ceil(n / cols)
    body, width = [], None
    for k, (names, xyz) in enumerate(conformers):
        keep = drawn_atoms(names, bonds)
        x0, y0 = (k % cols) * tile_w, (k // cols) * tile_h
        els, box, width = tile_elements(names, xyz, bonds, keep, px_per_a, tilt, x0, y0, tile_w, tile_h)
        if len(els) < 5:
            raise RuntimeError(f'{out_svg}: tile {k} drew {len(els)} element(s)')
        if box[0] < x0 or box[1] < y0 or box[2] > x0 + tile_w or box[3] > y0 + tile_h:
            raise RuntimeError(f'{out_svg}: tile {k} reaches past the edge of its tile')
        body += els
    style = (f'path{{stroke-linecap:round;fill:none}}'
             f'.o{{stroke:{OUTLINE};stroke-width:{width + 2 * OUTLINE_PX:.2f}px}}'
             + ''.join(f'.{e}{{stroke:{c};stroke-width:{width:.2f}px}}' for e, c in COLORS.items())
             + f'.p{{fill:{COLORS["P"]};stroke:{OUTLINE};stroke-width:{OUTLINE_PX}px}}')
    W, H = cols * tile_w, rows * tile_h
    with open(out_svg, 'w') as fh:
        fh.write(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
                 f'viewBox="0 0 {W} {H}"><style>{style}</style>'
                 f'<rect width="{W}" height="{H}" fill="#ffffff"/>')
        fh.write('\n'.join(body))
        fh.write('</svg>\n')
