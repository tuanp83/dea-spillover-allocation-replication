# Panel cho ban huong y te (ke hoach chot truoc: KE_HOACH_YTE_20261207.md).
# Them vao panel_khoa_thang_giuong.rds: y theo trong so giai doan truoc mau, y khong trong so,
# cac ma tran W (luong nguoi benh co huong, ...), nhom khoa, mo ta chat luong, so lieu so do chon mau.
suppressMessages(library(data.table))
CLAIMS <- Sys.getenv("G6_CLAIMS", "data/analysis.rds")
L <- readRDS("panel_khoa_thang_giuong.rds"); P <- as.data.table(L$P)
# Bo don vi phau thuat theo yeu cau (K19.1): khong co trong so lieu nhan luc theo don vi -> mau 38 khoa
BO <- strsplit(Sys.getenv("BO_KHOA", "K19.1"), ",")[[1]]; giu <- !(as.character(L$khoa) %in% BO)
kk <- as.character(L$khoa)[giu]; n <- length(kk); L$S <- L$S[giu, giu]; L$Sp <- L$Sp[giu, giu]; L$khoa <- kk
P <- P[as.character(ma_khoa) %in% kk][, id := match(as.character(ma_khoa), kk)]; cat("So khoa:", n, "; bo:", BO, "\n")
x <- as.data.table(readRDS(CLAIMS)); x[, thang := as.Date(thang)]
x[, tot := ket_qua %in% c("Khỏi", "Đỡ/giảm")]
T0 <- as.Date("2022-03-01"); T1 <- as.Date("2025-08-01")
# --- trong so case-mix ---
cw_cur <- x[, .(w_cur = mean(chi_thuc)), by = icd3][, w_cur := w_cur / mean(x$chi_thuc)]           # cung ky (dac ta cu)
pre <- x[thang < T0]
cw_pre <- pre[, .(w_pre = mean(chi_thuc) / mean(pre$chi_thuc)), by = icd3]
ch_pre <- pre[, .(w_ch = mean(chi_thuc) / mean(pre$chi_thuc)), by = chuong]
x <- cw_cur[x, on = "icd3"]; x <- cw_pre[x, on = "icd3"]; x <- ch_pre[x, on = "chuong"]
x[, nguon_w := fifelse(!is.na(w_pre), "icd3", fifelse(!is.na(w_ch), "chuong", "mac_dinh"))]
x[is.na(w_pre), w_pre := w_ch]; x[is.na(w_pre), w_pre := 1]
s <- x[thang >= T0 & thang <= T1]
cat("Trong so giai doan truoc:", format(min(pre$thang)), "-", format(max(pre$thang)), ";", nrow(pre), "dot\n")
print(round(prop.table(table(s[ma_khoa %in% kk, nguon_w])), 4))
Q <- s[ma_khoa %in% kk, .(Y_pre = sum(w_pre * tot), Y_raw = sum(tot), Y_cur = sum(w_cur * tot)), by = .(ma_khoa = as.character(ma_khoa), thang)]
P <- merge(P[, ma_khoa := as.character(ma_khoa)], Q, by = c("ma_khoa", "thang"), all.x = TRUE); stopifnot(!anyNA(P$Y_pre))
cat("Kiem tra Y_cur = Y cu: max lech tuong doi", signif(max(abs(P$Y_cur / P$Y - 1)), 3), "\n")
cat("Tuong quan ln Y_pre voi ln Y_cur:", round(cor(log(P$Y_pre), log(P$Y_cur)), 4), "\n")
setorder(P, thang, ma_khoa)
# --- W luong nguoi benh co huong: ra vien o s -> lan nhap vien ke tiep ra vien o r (<=365 ngay), 01/2021-02/2023 ---
setorder(x, ma_bn, ngay_vao); x[, `:=`(nv = shift(ngay_vao, -1), nk = shift(as.character(ma_khoa), -1)), by = ma_bn]
x[, gap := as.numeric(nv - ngay_ra)]
f <- x[thang < as.Date("2023-03-01") & !is.na(gap) & gap >= 0 & gap <= 365 & ma_khoa %in% kk & nk %in% kk & as.character(ma_khoa) != nk, .N, by = .(tu = as.character(ma_khoa), den = nk)]
F <- matrix(0, n, n); F[cbind(match(f$den, kk), match(f$tu, kk))] <- f$N   # dong = khoa nhan, cot = khoa gui
rs <- function(M) { r <- rowSums(M); M[r > 0, ] <- M[r > 0, ] / r[r > 0]; M }
# Uoc luong Lee-Yu can moi dong co lien ket. Quy tac bo sung (ghi trong ke hoach, truoc khi co ket qua):
#  (1) co dong vao -> ti trong dong vao; (2) khong co dong vao nhung co dong ra -> ti trong dong ra;
#  (3) khong co ca hai -> cac khoa cung khoi to chuc (vd A2-*), neu khong co thi cung khoi lon (A noi / B ngoai), trong so bang nhau.
cwk <- fread(file.path(dirname(normalizePath("panel_khoa_thang_giuong.rds")), "ghep_khoa_don_vi.csv"))[trong_panel == TRUE]
dv <- setNames(sub("\\+.*$", "", cwk$don_vi), cwk$ma_khoa)[as.character(kk)]; khoi <- sub("-.*$", "", dv); khoi_lon <- substr(dv, 1, 1)
lap <- function(F) { A <- F; nr <- which(rowSums(A) == 0)
  for (r in nr) { if (sum(F[, r]) > 0) A[r, ] <- F[, r] else { nb <- setdiff(which(khoi == khoi[r]), r); if (!length(nb)) nb <- setdiff(which(khoi_lon == khoi_lon[r]), r); A[r, nb] <- 1 } }
  attr(A, "bo_sung") <- table(factor(ifelse(rowSums(F) > 0, "dong_vao", ifelse(colSums(F) > 0, "dong_ra", "khoi")), c("dong_vao", "dong_ra", "khoi"))); A }
Fa <- lap(F); Ft <- lap(t(F)); cat("W_flow quy tac bo sung:", paste(names(attr(Fa, "bo_sung")), attr(Fa, "bo_sung"), collapse = " "), "\n")
cat("  khoa dung quy tac (3):", paste(kk[rowSums(F) == 0 & colSums(F) == 0], khoi[rowSums(F) == 0 & colSums(F) == 0], collapse = "; "), "\n")
W_flow <- rs(Fa); W_flow_t <- rs(Ft)
cat("W_flow: luot", sum(F), "; cap", sum(F > 0), "; khoa khong nhan", sum(rowSums(F) == 0), "; khoa khong gui", sum(colSums(F) == 0),
    "; ty le cap co chieu nguoc", round(mean(t(F)[F > 0] > 0), 2), "\n")
# W_bn khong noi ICD (nguoi benh dung chung nam dau panel, doi xung) va W_icd, W_bn cu (noi ICD) de so sanh
S <- L$S; W_bn0 <- rs(S)
ic <- x[thang >= T0 & thang < T0 + 365 & ma_khoa %in% kk, .N, by = .(ma_khoa = as.character(ma_khoa), icd3)]
M <- as.matrix(dcast(ic, ma_khoa ~ icd3, value.var = "N", fill = 0)[match(kk, ma_khoa), -1]); M <- M / sqrt(rowSums(M^2)); C <- M %*% t(M); diag(C) <- 0
knn <- function(C, k) { W <- matrix(0, n, n); for (i in 1:n) W[i, order(-C[i, ])[1:k]] <- C[i, order(-C[i, ])[1:k]]; W }
W_icd <- rs(knn(C, 5)); iso <- which(rowSums(S) == 0); S2 <- S; S2[iso, ] <- knn(C, 3)[iso, ]; W_bn <- rs(S2)
# --- nhom khoa (du thao) ---
nhom <- setNames(rep("Noi", n), kk)
nhom[c("K04.4", "K14.3")] <- "Hoi suc"; nhom[c("K10.1", "K10.2", "K10.4", "K10.5", "K32")] <- "Ung buou-huyet hoc"
nhom[intersect(c("K20", "K21", "K22.1", "K22.2", "K22.3", "K23.1", "K23.2", "K24.1", "K24.2", "K24.3", "K24.4"), kk)] <- "Ngoai"
nhom[c("K27", "K28", "K29.1", "K30")] <- "Chuyen khoa le"; stopifnot(all(names(nhom) == kk)); print(table(nhom))
# --- chat luong theo nhom (mo ta) ---
x[, tn30 := !is.na(gap) & gap >= 0 & gap <= 30]
q <- x[thang >= T0 & thang <= T1 & ma_khoa %in% kk & ngay_ra <= max(x$ngay_vao) - 30]
q[, nhom := nhom[as.character(ma_khoa)]]
CL <- q[, .(dot = .N, tu_vong_pct = 100 * mean(tu_vong), tai_nhap30_pct = 100 * mean(tn30), tai_nhap30_khac_khoa_pct = 100 * mean(tn30 & nk != as.character(ma_khoa)),
            charlson_tb = mean(charlson), tuoi_tb = mean(tuoi)), by = nhom]
cat("\nChat luong theo nhom (03/2022-08/2025, bo 30 ngay cuoi cho tai nhap):\n"); print(CL[order(nhom)], digits = 3)
z <- s[ma_khoa %in% kk, .(tv = sum(tu_vong)), by = .(ma_khoa, thang)]; cat("Ty le khoa-thang khong co tu vong:", round(mean(z$tv == 0), 3), "\n")
# --- so do chon mau ---
raw_n <- x[thang >= T0 & thang <= T1, .N]; khoa_all <- x[thang >= T0 & thang <= T1, uniqueN(ma_khoa)]
cat(sprintf("\nSo do chon mau: dot noi tru BHYT 03/2022-08/2025: %d, %d khoa; giu %d khoa: %d dot (%.1f%%)\n", raw_n, khoa_all, n, nrow(s[ma_khoa %in% kk]), 100 * nrow(s[ma_khoa %in% kk]) / raw_n))
saveRDS(c(L[c("S", "Sp", "khoa")], list(P = as.data.frame(P), W = list(W_flow = W_flow, W_flow_t = W_flow_t, W_bn0 = W_bn0, W_bn = W_bn, W_icd = W_icd), F = F, nhom = nhom, chat_luong = CL)), "panel_yte.rds")
