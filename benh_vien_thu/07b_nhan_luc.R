# Nhan luc (bac si, dieu duong) theo khoa, them vao panel_yte.rds.
# Nguon: nhan_luc_goc/So luong BS-DD 2023.24.25.xlsx (khong luu dinh danh).
#  2023: so luong do don vi so lieu tinh san. 2024, 2025: dem tu cot chuc danh/phan loai:
#  bac si = "BS" (ke ca thu viec "BS TV"), dieu duong = "ĐD" (ke ca "ĐD TV"); khong tinh lanh dao khoa, ĐD truong, duoc si, KTV.
#  Quy tac nay lech it nhat so voi so 2023 tren cac don vi chung (xem ket_qua_nhan_luc.txt).
#  Ghep thang: 03/2022-12/2023 -> 2023 (2022 dien nguoc), 2024 -> 2024, 01-08/2025 -> 2025.
suppressMessages(library(data.table))
f <- Sys.getenv("NHAN_LUC", "nhan_luc_goc/Số lượng BS-ĐD 2023.24.25.xlsx")
r <- function(s) suppressMessages(as.data.table(readxl::read_excel(f, sheet = s, col_names = FALSE, .name_repair = "minimal")))
a23 <- r("Năm 2023")[-1]; setnames(a23, c("stt", "dv", "bs", "dd", "tong")); a23 <- a23[!is.na(dv)][, .(dv, nam = 2023L, bs = as.numeric(bs), dd = as.numeric(dd))]
a24 <- r("Năm 2024")[-1]; setnames(a24, c("k1", "dv", "ma", "cb", "pl")); a24 <- a24[!is.na(pl) & !grepl("^CỘNG", dv)]
b25 <- r("Năm 2025"); setnames(b25, c("x", "dv", "cv")); b25 <- b25[!is.na(cv) & grepl("-", cv) & !is.na(dv)]; b25[, pl := trimws(sub("^[^-]*-", "", cv))]
BS <- c("BS", "BS TV"); DD <- c("ĐD", "ĐD TV")
n24 <- a24[, .(nam = 2024L, bs = sum(pl %in% BS), dd = sum(pl %in% DD)), by = dv]; n25 <- b25[, .(nam = 2025L, bs = sum(pl %in% BS), dd = sum(pl %in% DD)), by = dv]
NL <- rbind(a23, n24, n25)
k <- intersect(a23[!is.na(bs)]$dv, n24$dv); m <- merge(a23, n24, by = "dv")[dv %in% k]
cat(sprintf("Kiem tra quy tac (don vi chung 2023-2024, n=%d): BS tong %d vs %d, lech TB %.2f; DD tong %d vs %d, lech TB %.2f\n", nrow(m), sum(m$bs.x), sum(m$bs.y), mean(abs(m$bs.x - m$bs.y)), sum(m$dd.x), sum(m$dd.y), mean(abs(m$dd.x - m$dd.y))))
L <- readRDS("panel_yte.rds"); kk <- as.character(L$khoa)
cw <- fread("ghep_khoa_don_vi.csv")[trong_panel == TRUE][, .(dv = trimws(strsplit(don_vi, "+", fixed = TRUE)[[1]])), by = ma_khoa]
g <- merge(cw, NL, by = "dv", all.x = TRUE, allow.cartesian = TRUE)[, .(bs = sum(bs, na.rm = TRUE), dd = sum(dd, na.rm = TRUE)), by = .(ma_khoa, nam)]
khong <- cw[!dv %in% NL$dv]; cat("Don vi khong co trong bang nhan luc (nhan luc = 0, khong dung lam tham chieu DEA):", paste(khong$ma_khoa, khong$dv), "\n")
g <- g[!is.na(nam)]; full <- CJ(ma_khoa = kk, nam = 2023:2025); g <- merge(full, g, by = c("ma_khoa", "nam"), all.x = TRUE); g[is.na(bs), `:=`(bs = 0, dd = 0)]
cat("Tong BS / DD 39 khoa theo nam:\n"); print(g[, .(bs = sum(bs), dd = sum(dd)), by = nam])
cat("Tuong quan giua cac nam (BS; DD):", round(unlist(g[, .(cor(bs[nam == 2023], bs[nam == 2025]), cor(dd[nam == 2023], dd[nam == 2025]))]), 3), "\n")
P <- as.data.table(L$P); P[, nam := pmin(pmax(as.integer(format(thang, "%Y")), 2023L), 2025L)]
P <- merge(P, g, by = c("ma_khoa", "nam"), all.x = TRUE); setnames(P, c("bs", "dd"), c("BSI", "DDU")); stopifnot(!anyNA(P$BSI))
P[, NL := BSI + DDU]; setorder(P, thang, id)
cat("Theo nhom (nam 2025): \n"); print(merge(g[nam == 2025], data.table(ma_khoa = kk, nhom = L$nhom), by = "ma_khoa")[, .(khoa = .N, bs = sum(bs), dd = sum(dd)), by = nhom])
L$P <- as.data.frame(P); L$khong_nhan_luc <- kk %in% khong$ma_khoa; saveRDS(L, "panel_yte.rds")
