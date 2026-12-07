# -*- coding: utf-8 -*-
# Hinh ban huong y te (vi | en). Chay: python3 ban_thao_yte/hinh/ve_hinh_yte.py
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap, LogNorm

OD = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(OD, "..", ".."))
plt.rcParams.update({"font.family": "Times New Roman", "font.size": 9, "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "mathtext.fontset": "stix"})
GRID = "#e6e6e6"; INK = "#191919"; COL = {"null": "#257de0", "uoc_luong": "#f47230", "gap_doi": "#00b894"}; LS = {"null": "-", "uoc_luong": "--", "gap_doi": "-."}
rd = lambda p: list(csv.DictReader(open(p, encoding="utf-8")))
nut = rd(os.path.join(OD, "mang_nut.csv")); canh = rd(os.path.join(OD, "mang_canh.csv"))
pl = np.array([float(r["posi"]) for r in rd(os.path.join(OD, "hoan_vi_S1.csv"))])
q = {r["k"]: float(r["v"]) for r in rd(os.path.join(OD, "quan_sat_S1.csv"))}
mcf = os.path.join(ROOT, "kiem_dinh/ket_qua_mc_hieu_chinh_yte_W_flow_raw.csv"); mc = rd(mcf) if os.path.exists(mcf) else None
GN = {"vi": {"Noi": "Nội", "Ngoai": "Ngoại", "Ung buou-huyet hoc": "Ung bướu–huyết học", "Hoi suc": "Hồi sức", "Chuyen khoa le": "Chuyên khoa lẻ"},
      "en": {"Noi": "Medical", "Ngoai": "Surgical", "Ung buou-huyet hoc": "Oncology–haematology", "Hoi suc": "Intensive care", "Chuyen khoa le": "Other specialties"}}
T = {"vi": dict(cb="Giá trị lan tỏa của giường $\\psi$ (thang log)", px="PoSI dưới mạng hoán vị", py="Số mạng hoán vị", obs="PoSI quan sát",
                ex="Giá trị $p$ của phép thử hoán vị", ey="Tỷ lệ lần lặp có $p \\leq$ giá trị", pobs="$p$ quan sát", cobs="Quan sát", cx="PoSI kiểm tra chéo (trung bình hai chiều)", cy="Tỷ lệ lần lặp $\\leq$ giá trị",
                sc={"null": "Không lan tỏa", "uoc_luong": "Lan tỏa bằng ước lượng", "gap_doi": "$\\theta$ gấp đôi"}, d=","),
     "en": dict(cb="Spillover value of beds $\\psi$ (log scale)", px="PoSI under permuted networks", py="Number of permuted networks", obs="Observed PoSI",
                ex="Permutation-test $p$-value", ey="Share of replications with $p \\leq$ value", pobs="observed $p$", cobs="Observed", cx="Cross-fitted PoSI (mean of both directions)", cy="Share of replications $\\leq$ value",
                sc={"null": "No spillover", "uoc_luong": "Spillover as estimated", "gap_doi": "$\\theta$ doubled"}, d=".")}
f = lambda v, k, d: f"{v:.{k}f}".replace(".", d)
cmap = LinearSegmentedColormap.from_list("b", ["#dceafb", "#84b9f3", "#257de0", "#0b3d78"])
n = len(nut); ang = np.pi / 2 - 2 * np.pi * np.arange(n) / n; pos = {int(r["nut"]): (np.cos(a), np.sin(a)) for r, a in zip(nut, ang)}
psi = np.array([max(float(r["psi"]), 1e-5) for r in nut]); norm = LogNorm(psi.min(), psi.max())
for lg, t in T.items():
    fig, ax = plt.subplots(figsize=(6.2, 5.6)); ax.set_aspect("equal"); ax.axis("off")
    mx = max(int(c["luot"]) for c in canh)
    for c in canh:
        a, b = pos[int(c["gui"])], pos[int(c["nhan"])]
        ax.add_patch(FancyArrowPatch(a, b, connectionstyle="arc3,rad=0.18", arrowstyle="-|>", mutation_scale=6, lw=.3 + 2.2 * np.log1p(int(c["luot"])) / np.log1p(mx),
                                     color="#7a7a7a", alpha=.55, shrinkA=6, shrinkB=6, zorder=1))
    for r, ps in zip(nut, psi):
        x, y = pos[int(r["nut"])]
        ax.scatter(x, y, s=12 + 2.2 * float(r["giuong"]), c=[cmap(norm(ps))], edgecolors="white", linewidths=1.2, zorder=3)
    gs = [r["nhom"] for r in nut]
    for g in dict.fromkeys(gs):
        idx = [i for i, h in enumerate(gs) if h == g]; a = np.mean(ang[idx]); rr = 1.27
        ax.text(rr * np.cos(a), rr * np.sin(a), GN[lg][g], ha="center", va="center", fontsize=9, color=INK, fontweight="bold")
        ax.plot(1.1 * np.cos(np.linspace(ang[idx[0]] + .05, ang[idx[-1]] - .05, 30)), 1.1 * np.sin(np.linspace(ang[idx[0]] + .05, ang[idx[-1]] - .05, 30)), color="#999999", lw=1)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap); cb = fig.colorbar(sm, ax=ax, shrink=.55, pad=.02); cb.set_label(t["cb"]); cb.outline.set_visible(False)
    ax.set_xlim(-1.45, 1.45); ax.set_ylim(-1.4, 1.4); fig.tight_layout(); fig.savefig(os.path.join(OD, f"hinh_mang_{lg}.pdf")); plt.close(fig)
    # phan phoi hoan vi
    fig, ax = plt.subplots(figsize=(4.6, 2.9)); o, p = q["posi"], q["p"]
    br = np.linspace(min(pl.min(), 0) - 1e-4, max(pl.max(), o) + 3e-4, 26)
    ax.hist(pl, bins=br, color="#84b9f3", rwidth=.88, zorder=2); ax.axvline(o, color="#f47230", lw=2, zorder=3); ax.grid(axis="y", color=GRID, lw=.6, zorder=0)
    ax.text(o - (br[1] - br[0]) * .6, ax.get_ylim()[1] * .93, f"{t['obs']} {f(o, 4, t['d'])}\n$p$ = {f(p, 3, t['d'])}", ha="right", va="top", fontsize=8, color=INK)
    ax.set_xlabel(t["px"]); ax.set_ylabel(t["py"]); ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f(v, 3, t["d"])))
    fig.tight_layout(); fig.savefig(os.path.join(OD, f"hinh_hoan_vi_{lg}.pdf")); plt.close(fig)
    if mc:
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 3.1)); cfo = (q["cf1"] + q["cf2"]) / 2; pob = q["p"]
        for ax in (a1, a2): ax.grid(color=GRID, lw=.6, zorder=0)
        for s in ("null", "uoc_luong", "gap_doi"):
            v = np.sort([float(r["cf"]) for r in mc if r["kich_ban"] == s and r["cf"] not in ("", "NA")])
            a1.step(np.r_[v[0], v], np.r_[0, np.arange(1, len(v) + 1) / len(v)], where="post", color=COL[s], ls=LS[s], lw=1.8, label=t["sc"][s], zorder=3)
            v = np.sort([float(r["p"]) for r in mc if r["kich_ban"] == s])
            a2.step(np.r_[0, v, 1], np.r_[0, np.arange(1, len(v) + 1) / len(v), 1], where="post", color=COL[s], ls=LS[s], lw=1.8, zorder=3)
        a1.axvline(cfo, color=INK, lw=.9); a1.text(cfo - .0004, .42, f"{t['cobs']}\n{f(cfo, 4, t['d'])}", fontsize=8, ha="right")
        a1.set_xlabel(t["cx"]); a1.set_ylabel(t["cy"]); a1.set_ylim(0, 1); a1.legend(frameon=False, fontsize=7.5, loc="upper left")
        a1.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f(v, 3, t["d"])))
        a2.plot([0, 1], [0, 1], color="#999999", lw=.8, ls=":", zorder=1); a2.axvline(pob, color=INK, lw=.9)
        a2.text(pob + .015, .9, f"{t['pobs']} = {f(pob, 3, t['d'])}", fontsize=8)
        a2.set_xlim(0, 1); a2.set_ylim(0, 1); a2.set_xlabel(t["ex"]); a2.set_ylabel(t["ey"])
        a1.set_title("(a)", fontsize=9, loc="left"); a2.set_title("(b)", fontsize=9, loc="left")
        fig.tight_layout(); fig.savefig(os.path.join(OD, f"hinh_mc_{lg}.pdf")); plt.close(fig)
print("ok", "mc" if mc else "khong co mc")
