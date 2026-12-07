# Replication code

**Paper:** Centralized resource allocation when one unit's inputs shift another unit's technology: the price of ignoring spillovers and how to tell it from estimation noise (Bui Viet Hung, Nguyen Bich Phuong, Do Minh Trung, Pham Anh Tuan; manuscript under review; the full reference will be added on publication).

This repository holds the R code for the model, the Monte Carlo experiments and the hospital application, together with the stored simulation outputs and the aggregate application outputs behind every table and figure.

## Data availability

The application uses de-identified inpatient health-insurance claims of the 108 Military Central Hospital (Hanoi), March 2022 to August 2025. The data are owned by the hospital and are not publicly available; they are not included here. The study was approved by the Ethics Committee in Biomedical Research of the 108 Military Central Hospital (certificate No. 9283/GCN-BV). All Monte Carlo experiments in `kiem_dinh/` except `mc_hieu_chinh_bv.R` run without the claims data.

## Contents

| Folder | Content |
|---|---|
| `code/R/` | Core functions: DEA directional distance (`01_dea_ddf.R`), panel spatial Durbin model with fixed or interactive effects and factor selection (`02_sdm_panel.R`), spillover operator, centralized allocation LP, plan evaluation and PoSI interval (`03_allocation.R`), LP back-end (`00b_lp_backend.R`) |
| `kiem_dinh/` | Monte Carlo experiments and theory checks, with stored outputs (`ket_qua_*.txt`, `*_raw.csv`) |
| `benh_vien_thu/` | Hospital application: panel construction, G6 runs, and stored aggregate outputs in `ket_qua_v2/` |
| `ban_thao/hinh/` | Figure scripts and the data behind the figures |

## Software

R 4.6 with `data.table`, `Matrix`, `highs` (LP solver; `Rglpk`, `lpSolve` or `slam` are optional back-ends), `readxl`; `parallel` for multicore runs. Python 3.9 with `numpy` and `matplotlib` for the figures.

## Environment variables

| Variable | Meaning | Default |
|---|---|---|
| `G6_ROOT` | Path to this repository | `.` |
| `G6_CLAIMS` | Path to the claims extract (`analysis.rds`; not distributed) | `data/analysis.rds` |
| `G6_RLIB` | Optional extra R library path | none |
| `RMAX` | Maximum number of common factors in IC_p2 selection | `4` |

Run scripts from the repository root unless stated.

## Manuscript items

| Manuscript | Script | Stored result |
|---|---|---|
| Table 1 (estimated vs true PoSI) | `kiem_dinh/mc_final.R`, `kiem_dinh/mc_factor.R` | `kiem_dinh/ket_qua_mc.txt`, `kiem_dinh/ket_qua_mc_factor.txt` |
| Bootstrap coverage of rho | `kiem_dinh/mc_boot.R` | `kiem_dinh/ket_qua_mc_boot.txt` |
| PoSI interval width, regret vs 2E | `kiem_dinh/mc_vertex.R`, `Rscript kiem_dinh/theory_tests.R > kiem_dinh/ket_qua_theory_tests.txt` | `kiem_dinh/ket_qua_mc_vertex.txt`, `kiem_dinh/ket_qua_theory_tests.txt` |
| Table 2 (size and power of the permutation test) | `kiem_dinh/mc_placebo.R` | `kiem_dinh/ket_qua_mc_placebo.txt` |
| Table 3, Figure 2 (Monte Carlo calibrated to the hospital) | `Rscript kiem_dinh/mc_hieu_chinh_bv.R 150 99 <cores> W_bn` and `... W_icd` (needs the claims data) | `kiem_dinh/ket_qua_mc_hieu_chinh_bv_W_*.txt`, `*_raw.csv` |
| Table 4 (application) | from `benh_vien_thu/`: `01_dung_panel_khoa.R` (monthly panel), `04_panel_giuong.R` (adds bed counts), then `SDMX=BD Rscript 05_chay_G6_giuong.R` | `benh_vien_thu/ket_qua_v2/M0_BD_tai_lap.txt` |
| Robustness (factors, period, beds) | `RMAX=6` / `RMAX=8` with the call above; `benh_vien_thu/06_chay_tat_ca.sh` | `benh_vien_thu/ket_qua_v2/M0_BD_rmax*.txt`, `M1`–`M4c_*.txt` |
| Figure 3 (permutation distribution) | `ban_thao/hinh/du_lieu_hinh.R` (needs the claims data) | `ban_thao/hinh/hoan_vi_that.csv`, `quan_sat.csv` |
| Figures 2 and 3 (drawing) | `python3 ban_thao/hinh/ve_hinh.py` (uses the stored CSV files only) | `ban_thao/hinh/hinh_*_en.pdf` |

Figure 1 is a diagram drawn in the manuscript. Seeds are fixed in each script. Bed counts (`03_doc_giuong.R`, `04_panel_giuong.R`) and the department crosswalk come from hospital records that are not distributed.

## Health-services version (38 departments, staff inputs)

A second manuscript applies the method to bed allocation for a health-services readership (directed patient-flow network, physicians and nurses as DEA inputs, intensive care beds held fixed). Its analysis plan with dated amendments is `benh_vien_thu/KE_HOACH_YTE_20261207.md`.

| Manuscript item | Script | Stored result |
|---|---|---|
| Panel, patient-flow network, department groups | from `benh_vien_thu/`: `Rscript 07_panel_yte.R` (needs the claims data and the bed panel) | `benh_vien_thu/panel_yte.rds` (not distributed) |
| Physicians and nurses by department | `Rscript 07b_nhan_luc.R` (needs the hospital personnel file, not distributed) | adds staff columns to `panel_yte.rds` |
| Main results, allocation by group, permutation test, cross-fitting | `G6_ROOT=.. TAG=S1 BOOT=199 Rscript 08_chay_yte.R` | `benh_vien_thu/ket_qua_yte/S1.txt`, `S1_hoan_vi.csv` |
| Sensitivity analyses | `sh 09_do_ben_yte.sh` | `benh_vien_thu/ket_qua_yte/R*.txt`, `R*_hoan_vi.csv` |
| Simulation calibrated to the hospital | `Rscript kiem_dinh/mc_hieu_chinh_yte.R 150 99 <cores> W_flow` (from the repository root) | `kiem_dinh/ket_qua_mc_hieu_chinh_yte_W_flow.txt`, `*_raw.csv` |
| Figures (network, permutation distribution, simulation) | `python3 ban_thao_yte/hinh/ve_hinh_yte.py` (uses the stored CSV files only) | `ban_thao_yte/hinh/hinh_*_en.pdf` |

The network figure data (`mang_nut.csv`, `mang_canh.csv`) use anonymous node numbers and department groups only. `code/R/03_allocation.R` accepts two optional settings used by this version: `options(g6.lock = <logical n-vector>)` keeps the reallocated inputs of the flagged units fixed, and `options(g6.peer = <logical n x n matrix>)` restricts DEA peers.

## License

MIT (see `LICENSE`).
