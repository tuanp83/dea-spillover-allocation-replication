#!/bin/zsh
# Chay toan bo dac ta v2 (thu tu da chot trong BAO_CAO_v2.md muc 2). Can G6_RLIB tro toi thu vien co highs.
cd "$(dirname "$0")"; O=ket_qua_v2
run() { local name=$1; shift; env "$@" Rscript 05_chay_G6_giuong.R > $O/$name.txt 2>&1; echo "xong $name"; }
run M1_GCT            SDMX=GCT
run M2_GTK            SDMX=GTK
run M3_SDM_BD_DEA_GCT SDMX=BD DEAX=GCT
run M3b_SDM_BD_DEA_GTK SDMX=BD DEAX=GTK
run M4_GCT_T21        SDMX=GCT TU=2023-12-01
run M4b_GTK_T21       SDMX=GTK TU=2023-12-01
run M4c_BD_T21        SDMX=BD TU=2023-12-01
# Do nhay ghep (chi W_bn; placebo 199, bootstrap tat)
for spec in "M1 SDMX=GCT" "M2 SDMX=GTK" "M3 SDMX=BD DEAX=GCT"; do
  set -- ${=spec}; tag=$1; shift
  run S_${tag}_hoan_K10   "$@" WS=W_bn BOOT=0 SWAP=K10.2:K10.5
  run S_${tag}_hoan_K22   "$@" WS=W_bn BOOT=0 SWAP=K22.1:K22.2
  run S_${tag}_hoan_K24   "$@" WS=W_bn BOOT=0 SWAP=K24.1:K24.3,K24.2:K24.4
  run S_${tag}_K50_A12    "$@" WS=W_bn BOOT=0 PANEL=ghep_thay_the/panel_k50_a12.rds
  run S_${tag}_K101_A10   "$@" WS=W_bn BOOT=0 PANEL=ghep_thay_the/panel_k101_a10.rds
  run S_${tag}_K20_B4     "$@" WS=W_bn BOOT=0 PANEL=ghep_thay_the/panel_k20_b4.rds
done
