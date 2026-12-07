# Ghep giuong vao panel khoa x thang theo QUY TAC THOI DIEM CHOT TRUOC (ghi trong BAO_CAO_v2.md, muc 2):
#  - anh chup 20/12/2023 -> thang 12/2023-11/2024; anh 20/12/2024 -> thang 12/2024-08/2025;
#  - 03/2022-11/2023: dien nguoc tu anh 2023 (gia dinh); anh 20/12/2025 KHONG dung (sau panel).
#  - GIUONG thang = so giuong x so ngay trong thang (ngay giuong san co); tong 12 thang = cong cac thang.
#  - Do chinh: giuong chi tieu (nang luc duoc phan bo); do phu: giuong thuc ke.
suppressMessages(library(data.table))
g <- fread("giuong_20_12_theo_don_vi.csv"); cw <- fread(Sys.getenv("CW", "ghep_khoa_don_vi.csv"))[trong_panel == TRUE]
L <- readRDS("panel_khoa_thang.rds"); P <- as.data.table(L$P); P[, ma_khoa := as.character(ma_khoa)]
cw <- cw[, .(don_vi = trimws(strsplit(don_vi, "\\+")[[1]])), by = .(ma_khoa, muc_tin_cay)]
gk <- merge(cw, g[nam %in% 2023:2024, .(nam, don_vi, giuong_chi_tieu, giuong_thuc_ke)], by = "don_vi", allow.cartesian = TRUE)[, .(ct = sum(giuong_chi_tieu), tk = sum(giuong_thuc_ke)), by = .(ma_khoa, nam)]
stopifnot(gk[, .N, by = ma_khoa][, all(N == 2)], uniqueN(gk$ma_khoa) == 39)
P[, nam_anh := fifelse(thang >= as.Date("2024-12-01"), 2024L, 2023L)]
P <- merge(P, gk, by.x = c("ma_khoa", "nam_anh"), by.y = c("ma_khoa", "nam"), all.x = TRUE); stopifnot(!anyNA(P$ct))
nd <- function(d) as.integer(format(seq(d, by = "month", length.out = 2)[2] - 1, "%d"))
P[, ngay := sapply(thang, nd)]; P[, `:=`(GCT = ct * ngay, GTK = tk * ngay, CS = BD / (tk * ngay))]
setorder(P, thang, ma_khoa); P <- as.data.frame(P)
n <- length(L$khoa); tw <- function(v) { m <- matrix(log(v), n); as.vector(m - rowMeans(m) - rep(colMeans(m), each = n) + mean(m)) }
cat("SD trong (bo FE khoa + thang) cua ln:\n"); print(round(sapply(c("BD", "GCT", "GTK", "TV", "CD", "Y"), function(v) sd(tw(P[[v]]))), 4))
d <- as.data.table(P)[, .(doi_ct = uniqueN(ct) > 1, doi_tk = uniqueN(tk) > 1, ct23 = ct[nam_anh == 2023][1], ct24 = ct[nam_anh == 2024][1], tk23 = tk[nam_anh == 2023][1], tk24 = tk[nam_anh == 2024][1], cong_suat_tk = round(mean(CS), 2)), by = ma_khoa]
cat("So khoa co giuong doi giua 2 anh: chi tieu", sum(d$doi_ct), "; thuc ke", sum(d$doi_tk), "/ 39\n"); print(d[doi_ct | doi_tk]); print(summary(d$cong_suat_tk))
cat("Tuong quan cheo khoa (12 thang cuoi) ln BD voi ln GCT:", round(as.data.table(P)[thang >= as.Date("2024-09-01"), .(BD = sum(BD), G = sum(GCT), G2 = sum(GTK)), by = ma_khoa][, c(cor(log(BD), log(G)), cor(log(BD), log(G2)))], 3), "\n")
saveRDS(c(L[c("S", "Sp", "khoa")], list(P = P)), Sys.getenv("OUT", "panel_khoa_thang_giuong.rds"))
