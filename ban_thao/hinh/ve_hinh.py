# -*- coding: utf-8 -*-
# Ve hinh bai bao G6 (vi | en). Chay: python3 ban_thao/hinh/ve_hinh.py
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OD = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(OD, "..", ".."))
plt.rcParams.update({"font.family": "Times New Roman", "font.size": 9, "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "mathtext.fontset": "stix"})
COL = {"null": "#257de0", "uoc_luong": "#f47230", "gap_doi": "#00b894"}
LS = {"null": "-", "uoc_luong": "--", "gap_doi": "-."}
GRID = "#e6e6e6"; INK = "#191919"

def rd(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f))

pl = rd(os.path.join(OD, "hoan_vi_that.csv"))
obs = {r["W"]: (float(r["obs"]), float(r["p"])) for r in rd(os.path.join(OD, "quan_sat.csv"))}
mc = {w: rd(os.path.join(ROOT, f"kiem_dinh/ket_qua_mc_hieu_chinh_bv_{w}_raw.csv")) for w in ("W_bn", "W_icd")}

T = {"vi": dict(pl_x="PoSI dưới mạng hoán vị", pl_y="Số mạng hoán vị", obs="PoSI quan sát",
                Wn={"W_bn": "(a) $W$ bệnh nhân dùng chung", "W_icd": "(b) $W$ tương đồng cơ cấu ICD"},
                ex="Giá trị $p$ của phép thử hoán vị", ey="Tỷ lệ lần lặp có $p \\leq$ giá trị",
                sc={"null": "Không lan tỏa", "uoc_luong": "Lan tỏa bằng ước lượng", "gap_doi": "$\\theta$ gấp đôi"}, pobs="$p$ quan sát", dec=","),
     "en": dict(pl_x="PoSI under permuted networks", pl_y="Number of permuted networks", obs="Observed PoSI",
                Wn={"W_bn": "(a) $W$ shared patients", "W_icd": "(b) $W$ ICD-mix similarity"},
                ex="Permutation-test $p$-value", ey="Share of replications with $p \\leq$ value",
                sc={"null": "No spillover", "uoc_luong": "Spillover as estimated", "gap_doi": "$\\theta$ doubled"}, pobs="observed $p$", dec=".")}

def f(v, k, d):
    return f"{v:.{k}f}".replace(".", d)

def fmt_axis(ax, k, d, which="both"):
    from matplotlib.ticker import FuncFormatter
    fn = FuncFormatter(lambda v, _: f(v, k, d))
    if which in ("x", "both"): ax.xaxis.set_major_formatter(fn)
    if which in ("y", "both"): ax.yaxis.set_major_formatter(fn)

for lg, t in T.items():
    # Hinh: phan phoi hoan vi tren du lieu that
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9))
    for ax, w in zip(axs, ("W_bn", "W_icd")):
        v = np.array([float(r["pl"]) for r in pl if r["W"] == w]); o, p = obs[w]
        br = np.linspace(min(v.min(), 0) - 1e-4, max(v.max(), o) + 3e-4, 26)
        ax.hist(v, bins=br, color="#84b9f3", rwidth=.88, zorder=2)
        ax.axvline(o, color="#f47230", lw=2, zorder=3)
        ax.grid(axis="y", color=GRID, lw=.6, zorder=0)
        ymax = ax.get_ylim()[1]
        right = o > br.mean()
        ax.text(o + (-1 if right else 1) * (br[1] - br[0]) * .6, ymax * .93, f"{t['obs']} {f(o, 4, t['dec'])}\n$p$ = {f(p, 3, t['dec'])}",
                ha="right" if right else "left", va="top", color=INK, fontsize=8)
        ax.set_xlabel(t["pl_x"]); ax.set_ylabel(t["pl_y"]); ax.set_title(t["Wn"][w], loc="left", fontsize=9, fontweight="bold")
        fmt_axis(ax, 3, t["dec"], "x")
    fig.tight_layout(); fig.savefig(os.path.join(OD, f"hinh_hoan_vi_{lg}.pdf")); plt.close(fig)

    # Hinh: ECDF cua p trong Monte Carlo hieu chinh
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3))
    for ax, w in zip(axs, ("W_bn", "W_icd")):
        pob = obs[w][1]
        ax.grid(color=GRID, lw=.6, zorder=0); ax.plot([0, 1], [0, 1], color="#999999", lw=.8, ls=":", zorder=1)
        for s in ("null", "uoc_luong", "gap_doi"):
            p = np.sort([float(r["p"]) for r in mc[w] if r["kich_ban"] == s])
            ax.step(np.r_[0, p, 1], np.r_[0, np.arange(1, len(p) + 1) / len(p), 1], where="post", color=COL[s], ls=LS[s], lw=1.8, label=t["sc"][s], zorder=3)
        ax.axvline(pob, color=INK, lw=.9, zorder=2)
        ax.text(pob + .015, .03, f"{t['pobs']} = {f(pob, 3, t['dec'])}", fontsize=8, color=INK)
        for s in ("null", "uoc_luong"):
            fr = np.mean([float(r["p"]) <= pob for r in mc[w] if r["kich_ban"] == s])
            ax.plot(pob, fr, "o", ms=6, mfc=COL[s], mec="white", mew=1.2, zorder=4)
            ax.annotate(f(fr, 2, t["dec"]), (pob, fr), xytext=(6 if s == "null" else -6, 0), textcoords="offset points",
                        ha="left" if s == "null" else "right", va="center", fontsize=8, color=INK)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1.0); ax.set_xlabel(t["ex"]); ax.set_ylabel(t["ey"])
        ax.set_title(t["Wn"][w], loc="left", fontsize=9, fontweight="bold"); fmt_axis(ax, 2, t["dec"])
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, frameon=False, fontsize=8.5)
    fig.tight_layout(rect=(0, 0, 1, .92)); fig.savefig(os.path.join(OD, f"hinh_mc_p_{lg}.pdf")); plt.close(fig)
print("ok")
