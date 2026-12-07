#!/bin/sh
# Do ben ban huong y te (KE_HOACH_YTE_20261207.md), dac ta chinh S1 (co bac si, dieu duong). Chay tu benh_vien_thu/. Phep thu hoan vi 199 lan, khong bootstrap.
export LC_ALL=en_US.UTF-8 BOOT=0 NPL=${NPL:-199} G6_ROOT=${G6_ROOT:-..}
run() { env "$@" Rscript 08_chay_yte.R > /dev/null 2>&1; }
env TAG=S1 BOOT=199 Rscript 08_chay_yte.R > ket_qua_yte/S1.log 2>&1
run TAG=R1_y_khong_trong_so YV=Y_raw
run TAG=R2_trong_so_cung_ky YV=Y_cur
run TAG=R3_W_dong_ra WN=W_flow_t
run TAG=R5_W_icd WN=W_icd
run TAG=R6_khoa_Noi "LOCK=Hoi suc,Noi"
run TAG=R6_khoa_Ngoai "LOCK=Hoi suc,Ngoai"
run TAG=R6_khoa_UngBuou "LOCK=Hoi suc,Ung buou-huyet hoc"
run TAG=R6_khoa_CKL "LOCK=Hoi suc,Chuyen khoa le"
run TAG=R6_khong_khoa LOCK=none
run TAG=R7_bien_theo_nhom PEER=1
run TAG=R8_sau_cua_so_W TU=2023-03-01
run TAG=R9_dac_ta_thay_the YV=Y_cur WN=W_bn DEAX=BD RVX=BD,TV LOCK=none
run TAG=R10_delta_005 DELTA=0.05
run TAG=R11_khong_nhan_luc STAFF=0
run TAG=R12_phan_bo_ca_nhan_luc RVX=GCT,BSI,DDU
