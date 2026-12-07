# Dung panel khoa x thang tu so lieu noi tru BHYT BV108 (chi doc analysis.rds; khong luu dinh danh).
# Y: so dot ra vien khoi/do, trong so case-mix theo chi phi thuc trung binh cua ICD3 (ca giai doan).
# B: chi phi nguoi benh tu tra (thuc). Ket cuc lam sang qua hiem o cap khoa-thang va tai nhap vien
#    o cac khoa dieu tri chu ky la co ke hoach, nen chi bao cao rieng (XAU).
# X: ngay giuong (tong LOS), chi thuoc + VTYT thuc, chi chan doan (xet nghiem + CDHA + tham do) thuc.
suppressMessages(library(data.table))
# KY = 'thang' (tu BAT_DAU) hoac 'quy' (ca giai doan); MIN_DOT: so dot toi thieu moi ky
KY <- Sys.getenv("KY", "thang"); BAT_DAU <- as.Date(Sys.getenv("BAT_DAU", "2022-03-01")); MIN_DOT <- as.integer(Sys.getenv("MIN_DOT", "20"))
x <- as.data.table(readRDS(Sys.getenv("G6_CLAIMS", "data/analysis.rds")))[, .(ma_bn, ngay_vao, ngay_ra, thang, ma_khoa, icd3, los, ket_qua, loai_rv, tu_vong, deflator, chi_thuc, oop_thuc,
  t_thuoc, t_vtyt, xn = xetnghiem_bntt + xetnghiem_cct + xetnghiem_bhtt, cdha = cdha_bntt + cdha_cct + cdha_bhtt, tdcn = thamdocn_bntt + thamdocn_cct + thamdocn_bhtt)]
x[, `:=`(thuoc_vt = (t_thuoc + t_vtyt) / deflator, chan_doan = (xn + cdha + tdcn) / deflator)]
setorder(x, ma_bn, ngay_vao); x[, next_vao := shift(ngay_vao, -1), by = ma_bn]; x[, tai_nhap := !is.na(next_vao) & as.numeric(next_vao - ngay_ra) >= 0 & as.numeric(next_vao - ngay_ra) <= 30]
x[, xau := as.integer(tu_vong %in% TRUE | ket_qua %in% c("Nặng hơn", "Tử vong", "Tiên lượng nặng, xin về") | loai_rv %in% 2)]
x[, tot := ket_qua %in% c("Khỏi", "Đỡ/giảm")]
cw <- x[, .(cw = mean(chi_thuc)), by = icd3]; cw[, cw := cw / mean(x$chi_thuc)]; x <- cw[x, on = "icd3"]
cat("Ty le: tot", round(mean(x$tot), 3), " xau", round(mean(x$xau), 3), " (tai nhap", round(mean(x$tai_nhap), 3), ")\n")
x[, ky := if (KY == "quy") as.Date(paste0(format(thang, "%Y"), "-", sprintf("%02d", (as.integer(format(thang, "%m")) - 1) %/% 3 * 3 + 1), "-01")) else thang]
if (KY == "thang") x <- x[thang >= BAT_DAU]
P <- x[, .(Y = sum(cw * tot), n_dot = .N, B = sum(oop_thuc), XAU = sum(xau), TAI_NHAP = sum(tai_nhap), BD = sum(pmax(los, 1)), TV = sum(thuoc_vt), CD = sum(chan_doan)), by = .(ma_khoa, thang = ky)]
thangs <- sort(unique(P$thang)); cat("so thang", length(thangs), range(as.character(thangs)), "\n")
ok <- P[, .(m = .N, minn = min(n_dot), minB = min(B), minCD = min(CD)), by = ma_khoa]
keep <- ok[m == length(thangs) & minn >= MIN_DOT & minB > 0 & minCD > 0, ma_khoa]
cat("khoa: tong", uniqueN(P$ma_khoa), "; du thang", ok[m == length(thangs), .N], "; giu (>=20 dot, >=1 ket cuc xau, co chan doan moi thang):", length(keep), "\n")
cat("ty le dot cua cac khoa giu:", round(100 * P[ma_khoa %in% keep, sum(n_dot)] / sum(P$n_dot), 1), "%\n")
P <- P[ma_khoa %in% keep]; setorder(P, thang, ma_khoa); P[, `:=`(id = match(ma_khoa, sort(keep)), year = as.integer(factor(thang)))]
print(P[, .(Y = signif(median(Y), 3), n_dot = median(n_dot), B = median(B), BD = median(BD), TV_trieu = signif(median(TV) / 1e6, 3), CD_trieu = signif(median(CD) / 1e6, 3))])
# W: so benh nhan dung chung giua hai khoa trong nam 2021 (giai doan truoc), va W theo khoi chuyen khoa (tien to ma)
k21 <- unique(x[thang < min(thang) + 365 & ma_khoa %in% keep, .(ma_bn, ma_khoa)]); kk <- sort(keep); n <- length(kk)
S <- matrix(0, n, n); m <- merge(k21, k21, by = "ma_bn", allow.cartesian = TRUE)[ma_khoa.x != ma_khoa.y, .N, by = .(ma_khoa.x, ma_khoa.y)]
S[cbind(match(m$ma_khoa.x, kk), match(m$ma_khoa.y, kk))] <- m$N
cat("W benh nhan chung nam dau cua panel: khoa khong co lien ket", sum(rowSums(S) == 0), "; mat do", round(mean(S > 0), 3), "\n")
pre <- sub("\\..*$", "", kk); Sp <- outer(pre, pre, "==") * 1; diag(Sp) <- 0; cat("W tien to: khoa khong co lien ket", sum(rowSums(Sp) == 0), "\n")
saveRDS(list(P = as.data.frame(P), S = S, Sp = Sp, khoa = kk), sprintf("panel_khoa_%s.rds", KY))
print(data.frame(khoa = kk, nhom = pre, lien_ket_W = rowSums(S > 0), dot_tb_thang = round(tapply(P$n_dot, P$id, mean)))[order(-rowSums(S > 0)), ][1:10, ])
