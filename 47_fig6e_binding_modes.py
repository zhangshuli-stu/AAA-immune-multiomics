#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig. 6e (formerly FigS11, script 36): ligand-binding modes in seven public X-ray structures (pdb/*.pdb), ray-traced with open-source PyMOL.
Structures are drawn from deposited coordinates; every distance on the figure is measured here. Non-hydrogen atoms only;
where alternative conformations exist (5D2B ligand) only conformer A is used. All text is live Arial over a raster image.
Target groups carry the names and colours of Fig. 6b-d (bar beside each title, as in 6d). Blue and red are also the N and O atom
colours, so all ligand carbons share one colour and never encode the group.
Needs: pymol-open-source-whl, numpy, matplotlib.   Usage: python 47_fig6e_binding_modes.py <work_dir> [out_dir] [--compose]"""
import json, math, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np

PROJ = Path(__file__).resolve().parents[1]
WORK = Path(sys.argv[1]); WORK.mkdir(parents=True, exist_ok=True)
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else PROJ / "figures_CNS"

# file suffix (no panel letters are drawn), protein, ligand label, PDB, CCD id, chain of the ligand copy drawn, resolution, axis
CPX = [("a", "PLA2G7", "darapladib", "5I9I", "5HV", "A", "2.70", "germ"),
       ("b", "MMP12", "RXP470 analogue", "5D2B", "56O", "A", "1.20", "germ"),
       ("c", "PLAU", "BB2-50F", "5ZA9", "50I", "U", "1.62", "germ"),
       ("d", "HMGCR", "atorvastatin", "1HWK", "117", "A", "2.22", "germ"),
       ("e", "CDK6", "palbociclib", "5L2I", "LQQ", "A", "2.75", "germ"),
       ("f", "CCR5", "maraviroc", "4MBS", "MRV", "A", "2.71", "adapt"),
       ("g", "JAK2", "ruxolitinib", "9T1U", "RXT", "A", "1.65", "adapt")]
AX = {"germ": "#2A9D8F", "adapt": "#2A9D8F"}                       # ligand carbon: one colour for all ligands
GRP = {"germ": ("#2E5A88", "Tier-1 GWAS target"), "adapt": ("#C0392B", "Not GWAS-prioritized")}   # same as TIER in script 18
EL = {"N": "#2E5A88", "O": "#C0392B", "S": "#E3B23A", "F": "#8CC152", "CL": "#4B8B3B"}
RESC, HYDC, CART, ZNC = "#A9A08F", "#CFCBC2", "#DCE1E6", "#6F7C8A"
PW, PH = 44.5, 43.0                                                 # image size on the page, mm
DPI = 600
N_POLAR, N_HYD = 4, 3
HYDRO = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "TYR", "PRO", "CYS"}   # drawn only if a side-chain carbon makes the contact


def rgb(h):
    return [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]


def read(pdb, ccd, ch):
    prot, lig, zn = [], [], []
    for s in open(PROJ / "pdb" / f"{pdb}.pdb"):
        r = s[:6].strip()
        if r not in ("ATOM", "HETATM"):
            continue
        e, al = s[76:78].strip().upper(), s[16].strip()
        if e in ("H", "D") or al not in ("", "A"):
            continue
        a = dict(ch=s[21], resn=s[17:20].strip(), resi=s[22:26].strip(), name=s[12:16].strip(), e=e,
                 x=np.array([float(s[30:38]), float(s[38:46]), float(s[46:54])]))
        if r == "ATOM":
            prot.append(a)
        elif a["resn"] == ccd and a["ch"] == ch:
            lig.append(a)
        elif e == "ZN":
            zn.append(a)
    return prot, lig, zn


def contacts(prot, lig, zn):
    """nearest N/O...N/O/F pair (<=3.5 A) and nearest C...C pair (<=4 A) per residue; metal bonds (<2.8 A) kept apart"""
    zn = [z for z in zn if min(np.linalg.norm(z["x"] - b["x"]) for b in lig) < 2.8]
    metal = [(float(np.linalg.norm(z["x"] - b["x"])), z, b) for z in zn for b in lig
             if b["e"] in "NO" and np.linalg.norm(z["x"] - b["x"]) < 2.8]
    zres = {(a["ch"], a["resi"]) for a in prot for z in zn if a["e"] in "NOS" and np.linalg.norm(a["x"] - z["x"]) < 2.6}
    pol, hyd = {}, {}
    for a in prot:
        k = (a["ch"], a["resi"])
        for b in lig:
            d = float(np.linalg.norm(a["x"] - b["x"]))
            if d <= 3.5 and a["e"] in ("N", "O") and b["e"] in ("N", "O", "F") and k not in zres:
                if k not in pol or d < pol[k][0]:
                    pol[k] = (d, a, b)
            elif d <= 4.0 and a["e"] == b["e"] == "C" and k not in zres and a["resn"] in HYDRO and a["name"] not in ("C", "CA"):
                if k not in hyd or d < hyd[k][0]:
                    hyd[k] = (d, a, b)
    P = sorted(pol.values(), key=lambda t: t[0])[:N_POLAR]
    H = sorted((v for k, v in hyd.items() if k not in pol), key=lambda t: t[0])[:N_HYD]
    return P, H, metal, zres


def best_rotation(lig, P, H, metal, shown):
    """orientation with the ligand spread out, contacts seen side-on, and no shown residue in front of the ligand"""
    L = np.array([b["x"] for b in lig]); c = L.mean(0)
    _, _, V = np.linalg.svd(L - c)
    if np.linalg.det(V) < 0:
        V[2] *= -1
    R = np.array([a["x"] for a in shown]); rng = np.random.default_rng(1)
    pairs = [(a["x"], b["x"]) for _, a, b in P] + [(z["x"], b["x"]) for _, z, b in metal[:1]]
    tips = np.array([a["x"] for _, a, _ in P] + [a["x"] for _, a, _ in H])
    best = (-1e9, None)
    iu = np.triu_indices(len(L), 1)
    for _ in range(4000):
        tx, ty = rng.uniform(-75, 75) * math.pi / 180, rng.uniform(-35, 35) * math.pi / 180
        Rx = np.array([[1, 0, 0], [0, math.cos(tx), -math.sin(tx)], [0, math.sin(tx), math.cos(tx)]])
        Ry = np.array([[math.cos(ty), 0, math.sin(ty)], [0, 1, 0], [-math.sin(ty), 0, math.cos(ty)]])
        flip = np.diag([1, 1, 1]) if rng.random() < .5 else np.diag([1, -1, -1])
        M = flip @ Rx @ Ry @ V
        l, r, t = (L - c) @ M.T, (R - c) @ M.T, (tips - c) @ M.T
        dl = np.linalg.norm(l[iu[0], :2] - l[iu[1], :2], axis=1)
        s = -1.0 * np.sum(np.clip(0.9 - dl, 0, None))
        for a, b in pairs:
            v = M @ (a - b); s += 5.0 * np.linalg.norm(v[:2]) / np.linalg.norm(v)
        sg = [((M @ (a - c))[:2], (M @ (b - c))[:2]) for a, b in pairs]
        side = lambda p, q, o: (q[0] - p[0]) * (o[1] - p[1]) - (q[1] - p[1]) * (o[0] - p[0])
        for i in range(len(sg)):          # contact lines must not cross
            for j in range(i):
                (p1, p2), (p3, p4) = sg[i], sg[j]
                if np.allclose(p2, p4):   # same ligand atom: the lines meet there by construction
                    continue
                if side(p1, p2, p3) * side(p1, p2, p4) < 0 and side(p3, p4, p1) * side(p3, p4, p2) < 0:
                    s -= 8
                s -= 1.5 * max(0, 2.5 - np.linalg.norm((p1 + p2 - p3 - p4) / 2))
        d2 = np.linalg.norm(r[:, None, :2] - l[None, :, :2], axis=2)
        front = r[:, None, 2] > l[None, :, 2]
        s -= 0.7 * np.sum(np.clip(1.3 - d2, 0, None) * np.where(front, 1.0, 0.45))
        dt = np.linalg.norm(t[:, None, :2] - t[None, :, :2], axis=2)[np.triu_indices(len(t), 1)]
        s -= 1.0 * np.sum(np.clip(3.5 - dt, 0, None))
        if metal:                         # keep the metal clear of every ligand atom except the ones it binds
            z = (metal[0][1]["x"] - c) @ M.T; far = [i for i, b in enumerate(lig) if all(b is not m[2] for m in metal)]
            s -= 4.0 * np.sum(np.clip(2.2 - np.linalg.norm(l[far, :2] - z[:2], axis=1), 0, None))
        allp = np.vstack([l, r]); s -= 0.35 * np.ptp(allp[:, 1]) + 0.12 * np.ptp(allp[:, 0])
        if s > best[0]:
            best = (s, M)
    return best[1], c


def render(cp):
    tag, prot_nm, lig_nm, pdb, ccd, ch, res, axis = cp
    prot, lig, zn = read(pdb, ccd, ch)
    P, H, metal, zres = contacts(prot, lig, zn)
    pk = {(a["ch"], a["resi"]) for _, a, _ in P}; hk = {(a["ch"], a["resi"]) for _, a, _ in H}
    BB = {"N", "C", "O"}
    def keep(a):                          # side chain, plus the backbone only where the backbone makes the contact
        k = (a["ch"], a["resi"])
        if k in pk:
            bb = any(q["name"] in BB for _, q, _ in P if (q["ch"], q["resi"]) == k)
            return (a["name"] in BB | {"CA"}) if bb else a["name"] not in BB
        return (k in hk or k in zres) and a["name"] not in BB
    shown = [a for a in prot if keep(a)]
    M, c = best_rotation(lig, P, H, metal, shown)
    # frame: ligand + contact atoms + shown sticks, room for labels
    X = np.array([b["x"] for b in lig] + [a["x"] for a in shown] + [m[1]["x"] for m in metal]); q = (X - c) @ M.T
    lo, hi = q[:, :2].min(0), q[:, :2].max(0); mid = np.append((lo + hi) / 2, 0); c2 = c + M.T @ mid
    h = max(hi[1] - lo[1] + 4.2, (hi[0] - lo[0] + 5.0) * PH / PW)      # visible height, A

    import pymol2
    with pymol2.PyMOL() as pm:
        cmd = pm.cmd
        cmd.set("max_threads", 2); cmd.feedback("disable", "all", "everything")
        cmd.load(str(PROJ / "pdb" / f"{pdb}.pdb"), "m"); cmd.remove("solvent or hydro or not (alt ''+A)"); cmd.hide("everything")
        for n, col in [("ligc", AX[axis]), ("resc", RESC), ("hydc", HYDC), ("cart", CART), ("znc", ZNC)] + [("e" + k, v) for k, v in EL.items()]:
            cmd.set_color(n, rgb(col))
        def sel(ks):
            return " or ".join(f"(chain {k[0]} and resi {k[1]})" for k in ks) or "none"
        cmd.select("lig", f"resn {ccd} and chain {ch}")
        near = f"byres (polymer within 14 of lig)"
        cmd.show("cartoon", near); cmd.color("cart", "polymer"); cmd.set("cartoon_transparency", 0.45)
        cmd.set("cartoon_fancy_helices", 1); cmd.set("cartoon_side_chain_helper", 0)
        cmd.show("sticks", "lig"); cmd.set_bond("stick_radius", 0.20, "lig"); cmd.color("ligc", "lig")
        cmd.show("spheres", "lig"); cmd.set("sphere_scale", 0.17, "lig")
        for a in shown:
            s = f"chain {a['ch']} and resi {a['resi']} and name {a['name']} and polymer"
            cmd.show("sticks", s); cmd.color("hydc" if (a["ch"], a["resi"]) in hk else "resc", s)
        cmd.set_bond("stick_radius", 0.13, "polymer"); cmd.set("valence", 0)
        for e in EL:
            cmd.color("e" + e, f"(lig or (polymer and rep sticks)) and elem {e.title()}")
        cmd.color("cart", "polymer and not rep sticks"); cmd.set("cartoon_color", "cart")
        for i, (_, z, _) in enumerate(metal[:1]):
            z_s = f"resn ZN and chain {z['ch']} and resi {z['resi']}"
            cmd.show("spheres", z_s); cmd.set("sphere_scale", 0.42, z_s); cmd.color("znc", z_s)
        for k, v in dict(orthoscopic=1, ray_shadows=0, ambient=0.42, direct=0.45, reflect=0.35, spec_reflect=0.25, specular=0.3, spec_power=120,
                         ray_trace_mode=1, ray_trace_color=1, ray_trace_gain=0.06, antialias=2, depth_cue=1, fog_start=0.42, ray_trace_fog=1,
                         ray_opaque_background=0, stick_ball=0, cartoon_loop_radius=0.16, cartoon_oval_length=1.0, cartoon_rect_length=1.1).items():
            cmd.set(k, v)
        cmd.set_color("edge", [0.25, 0.27, 0.30]); cmd.set("ray_trace_color", "edge"); cmd.bg_color("white")
        fov = float(cmd.get("field_of_view")); D = h / (2 * math.tan(math.radians(fov) / 2))
        cmd.set("ray_interior_color", "cart")
        zf = float(((np.array([a["x"] for a in shown] + [b["x"] for b in lig]) - c2) @ M.T)[:, 2].max()) + 2.0   # cut cartoon in front of the pocket
        w = round(PW / 25.4 * DPI); hh = round(PH / 25.4 * DPI)
        # two layers: cartoon behind (cut just in front of the ligand plane), sticks on top, so the ribbon never hides the ligand
        def shot(front, name):
            cmd.set_view(list(M.T.flatten()) + [0, 0, -D] + list(c2) + [D - front, D + 16, 1])
            cmd.ray(w, hh); cmd.png(str(WORK / f"{pdb}_{name}.png"), dpi=DPI)
        cmd.hide("cartoon"); cmd.set("depth_cue", 0); shot(zf + 6, "top")
        cmd.hide("everything"); cmd.show("cartoon", near); cmd.set("cartoon_transparency", 0.0); cmd.set("depth_cue", 1); shot(3.0, "bg")

    def uv(x):                            # panel coordinates in mm from the image centre
        p = M @ (np.asarray(x) - c2); return [float(p[0] * PH / h), float(p[1] * PH / h)]
    def lab(a):
        return a["resn"].title() + a["resi"]
    def cen(a):
        k = (a["ch"], a["resi"]); return uv(np.mean([s["x"] for s in shown if (s["ch"], s["resi"]) == k], 0))
    J = dict(scale=PH / h, atoms=[uv(b["x"]) for b in lig], res=[uv(a["x"] + (b["x"] - a["x"]) * t) for i, a in enumerate(shown) for b in shown[i:] if a["ch"] == b["ch"] and a["resi"] == b["resi"] and np.linalg.norm(a["x"] - b["x"]) < 1.95 for t in (0, .33, .67)],
             polar=[dict(lab=lab(a), ch=a["ch"], d=d, p=uv(a["x"]), l=uv(b["x"]), cen=cen(a), pair=f"{a['name']}-{b['name']}") for d, a, b in P],
             hyd=[dict(lab=lab(a), d=d, p=uv(a["x"]), cen=cen(a)) for d, a, b in H],
             metal=[dict(d=d, p=uv(z["x"]), l=uv(b["x"])) for d, z, b in metal],
             zres=[dict(lab=lab(a), cen=cen(a)) for a in shown if (a["ch"], a["resi"]) in zres and a["name"] == "CB"])
    (WORK / f"{pdb}.json").write_text(json.dumps(J))
    return f"{pdb}: " + "; ".join(f"{p['lab']}({p['ch']}) {p['pair']} {p['d']:.2f}" for p in J["polar"]) + " | " + ", ".join(x["lab"] for x in J["hyd"])


# ------------------------------------------------------------------ page composition (mm)
def compose():
    import csv
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager as fm
    from matplotlib.patches import Circle
    from matplotlib.textpath import TextPath
    from PIL import Image
    for f in ("Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf"):
        fm.fontManager.addfont("/System/Library/Fonts/Supplemental/" + f)
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "axes.linewidth": 0})
    INK, SUB = "#222222", "#6B6B6B"
    HEAD = 7.2; GAP = 1.6
    fpr, fpb = fm.FontProperties(family="Arial"), fm.FontProperties(family="Arial", weight="bold")
    def wd(t, size, fp=fpr):
        return TextPath((0, 0), t, size=size, prop=fp).get_extents().x1 * 25.4 / 72

    def panel(ax, cp, x0, y0):            # (x0, y0): lower-left corner of the image
        tag, prot, lig, pdb, _, _, res, axis = cp
        J = json.loads((WORK / f"{pdb}.json").read_text())
        im = Image.open(WORK / f"{pdb}_bg.png").convert("RGBA")
        page = Image.new("RGBA", im.size, "white"); page.alpha_composite(im)
        page = Image.blend(Image.new("RGBA", im.size, "white"), page, 0.60)
        gy, gx = np.ogrid[:im.size[1], :im.size[0]]                   # fade the ribbon out over the outer 3.5 mm
        edge = np.minimum(np.minimum(gx, im.size[0] - 1 - gx), np.minimum(gy, im.size[1] - 1 - gy)) / (3.5 / 25.4 * DPI)
        f = np.clip(edge, 0, 1)[..., None]; f = f * f * (3 - 2 * f)
        page = Image.fromarray(np.uint8(np.asarray(page) * f + 255 * (1 - f)), "RGBA")
        page.alpha_composite(Image.open(WORK / f"{pdb}_top.png").convert("RGBA"))
        ax.imshow(np.asarray(page.convert("RGB")), extent=(x0, x0 + PW, y0, y0 + PH), interpolation="none", zorder=1)
        cx, cy = x0 + PW / 2, y0 + PH / 2
        at = lambda p: np.array([cx + p[0], cy + p[1]])
        obst = [(at(p), 0.95) for p in J["atoms"]] + [(at(p), 0.45) for p in J["res"]] + [(at(m["p"]), 1.6) for m in J["metal"][:1]]
        lines = [(at(d["l"]), at(d["p"])) for d in J["polar"]]
        for a, b in lines:
            obst += [(a + (b - a) * t, 0.35) for t in np.linspace(0, 1, 7)]
        boxes = []
        def cost(c, w, h):
            x, y = c; k = 0.0
            for q, rad in obst:
                dx, dy = max(abs(q[0] - x) - w / 2, 0), max(abs(q[1] - y) - h / 2, 0)
                k += 9 * max(0, rad + 0.25 - math.hypot(dx, dy))
            for bx, by, bw, bh in boxes:
                ox, oy = (w + bw) / 2 + 0.5 - abs(x - bx), (h + bh) / 2 + 0.35 - abs(y - by)
                if ox > 0 and oy > 0:
                    k += 40 * min(ox, oy)
            k += 60 * (max(0, x0 + .4 + w / 2 - x) + max(0, x + w / 2 - x0 - PW + .4) + max(0, y0 + .4 + h / 2 - y) + max(0, y + h / 2 - y0 - PH + .4))
            return k
        def put(txt, anchor, size, fp, col, rmin, rmax, w_d, key=None):
            w, h = wd(txt, size, fp), size * 0.78 * 25.4 / 72
            best = min(((cost(anchor + np.array([r * math.cos(t), r * math.sin(t)]), w, h) + w_d * r, r, t)
                        for r in np.arange(rmin, rmax, 0.35) for t in np.linspace(0, 2 * math.pi, 48, endpoint=False)), key=lambda v: v[0])
            c = anchor + np.array([best[1] * math.cos(best[2]), best[1] * math.sin(best[2])])
            boxes.append((c[0], c[1], w, h))
            ax.text(c[0], c[1], txt, fontproperties=fp, fontsize=size, color=col, ha="center", va="center_baseline", zorder=9)
            return c
        for a, b in lines:
            ax.plot(*zip(a, b), color=INK, lw=0.75, ls=(0, (2.2, 1.5)), zorder=6, solid_capstyle="butt")
        for m in J["metal"]:
            ax.plot(*zip(at(m["l"]), at(m["p"])), color=ZNC, lw=0.8, zorder=0.5 + 5)
        for d, (a, b) in zip(J["polar"], lines):
            put(f"{d['d']:.1f} Å", (a + b) / 2, 5, fpr, INK, 0.6, 6, 1.6)
        if J["metal"]:
            put("Zn", at(J["metal"][0]["p"]), 5.5, fpb, "#55616E", 1.6, 5, 0.8)
        for d in J["polar"]:
            put(d["lab"], at(d["cen"]), 5.5, fpb, INK, 0.8, 8, 0.8)
        for d in J["hyd"]:
            put(d["lab"], at(d["cen"]), 5, fpr, SUB, 0.8, 8, 0.8)
        for d in J["zres"]:
            put(d["lab"], at(d["cen"]), 5, fpr, "#55616E", 0.8, 8, 0.8)
        ty = y0 + PH + HEAD
        ax.plot([x0 + 0.9] * 2, [ty - 0.7, ty - 5.6], color=GRP[axis][0], lw=1.6, solid_capstyle="butt", zorder=9)
        ax.text(x0 + 2.0, ty - 0.45, f"{prot} · {lig}", fontproperties=fpb, fontsize=6.5, color=INK, ha="left", va="top")
        ax.text(x0 + 2.0, ty - 3.65, f"PDB {pdb}, {res} Å", fontproperties=fpr, fontsize=5.5, color=SUB, ha="left", va="top")
        return J

    def key(ax, x0, y0):
        y = y0 + PH + HEAD - 2.2; X = x0 + 5; T = X + 9
        def txt(x, y, s, fp=fpr, c=INK, size=5.5):
            ax.text(x, y, s, fontproperties=fp, fontsize=size, color=c, ha="left", va="center_baseline")
        def stick(y, col, lw, r=0):
            ax.plot([X + .6, X + 6.4], [y, y], color=col, lw=lw, solid_capstyle="round", zorder=3)
            for x in ((X + .6, X + 6.4) if r else ()):
                ax.add_patch(Circle((x, y), r, fc=col, ec="none", zorder=4))
        def head(s):
            nonlocal y
            txt(X, y, s, fpb, size=6); y -= 3.8
        head("Target")
        for a in ("germ", "adapt"):
            ax.plot([X + 0.4] * 2, [y - 1.25, y + 1.25], color=GRP[a][0], lw=1.6, solid_capstyle="butt"); txt(X + 1.8, y, GRP[a][1]); y -= 3.5
        y -= 1.1; head("Atoms")
        stick(y, AX["germ"], 2.6, 0.75); txt(T, y, "Ligand carbon"); y -= 3.5
        for i, (e, s) in enumerate((("N", "N"), ("O", "O"), ("S", "S"), ("F", "F"), ("CL", "Cl"))):
            ax.add_patch(Circle((X + 0.9 + i * 6.2, y), 0.9, fc=EL[e], ec="none")); txt(X + 2.4 + i * 6.2, y, s)
        y -= 3.5; ax.add_patch(Circle((X + 0.9, y), 1.15, fc=ZNC, ec="none")); txt(X + 2.9, y, "Catalytic zinc"); y -= 4.6
        head("Protein residues")
        stick(y, RESC, 1.9); txt(T, y, "Polar contact", fpb); y -= 3.5
        stick(y, HYDC, 1.9); txt(T, y, "Hydrophobic contact, ≤ 4.0 Å", c=SUB); y -= 4.6
        head("Distances")
        ax.plot([X, X + 7], [y, y], color=INK, lw=0.75, ls=(0, (2.2, 1.5))); txt(T, y, "Polar contact, ≤ 3.5 Å"); y -= 3.5
        ax.plot([X, X + 7], [y, y], color=ZNC, lw=0.9); txt(T, y, "Zinc coordination")

    def canvas(w, h):
        fig = plt.figure(figsize=(w / 25.4, h / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_facecolor("white")
        return fig, ax
    def finish(fig, ax, w, h, stem, png=False):
        ax.set_xlim(0, w); ax.set_ylim(0, h); ax.set_aspect("equal"); ax.axis("off")
        fig.savefig(f"{stem}.pdf", dpi=DPI, facecolor="white")
        if png:
            fig.savefig(f"{stem}.png", dpi=450, facecolor="white")
        plt.close(fig)

    pd_ = OUT / "panels" / "Fig6"; pd_.mkdir(parents=True, exist_ok=True)
    W, H = 183, 2 * (PH + HEAD) + 3.5 + 1
    fig, ax = canvas(W, H); rows = []
    for i, cp in enumerate(CPX):
        J = panel(ax, cp, 0.2 + (i % 4) * (PW + GAP), 0.5 + (1 - i // 4) * (PH + HEAD + 3.5))
        for k in ("polar", "metal", "hyd"):
            for d in J[k]:
                rows.append([cp[1], cp[2], cp[3], {"polar": "polar", "metal": "zinc coordination", "hyd": "hydrophobic"}[k],
                             d.get("lab", "Zn"), d.get("ch", ""), d.get("pair", ""), f"{d['d']:.2f}"])
    key(ax, 0.2 + 3 * (PW + GAP), 0.5)
    finish(fig, ax, W, H, pd_ / "Fig6e")
    with open(OUT / "Fig6e_contact_distances.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["protein", "ligand", "pdb", "contact", "residue", "chain", "atoms_protein_ligand", "distance_A"]); w.writerows(rows)


if __name__ == "__main__":
    if "--compose" not in sys.argv:
        with Pool(4) as pool:
            for m in pool.imap(render, CPX):
                print(m, flush=True)
    compose()
