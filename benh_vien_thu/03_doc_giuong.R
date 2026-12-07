# Doc 3 file bao cao quan so ngay 20/12 (2023-2025): chi lay bang tong hop theo don vi (cot 1-51), BO danh sach benh nhan co ten.
suppressMessages(library(readxl))
D <- "so_lieu_giuong_goc/Số liệu giường 2023.24.25"
out <- do.call(rbind, lapply(list.files(D, pattern = "xls$", full.names = TRUE), function(f) {
  d <- as.data.frame(read_excel(f, 1, col_names = FALSE, .name_repair = "minimal"))
  nam <- as.integer(sub(".*\\.(\\d{4})\\.xls$", "\\1", f)); end <- which(grepl("^Tổng", d[[1]]))[1]
  r <- d[7:(end - 1), ]; num <- function(j) { v <- suppressWarnings(as.numeric(r[[j]])); v[is.na(v)] <- 0; v }
  data.frame(nam = nam, don_vi = trimws(r[[1]]), giuong_chi_tieu = num(2), giuong_thuc_ke = num(3), bn_6h = num(4), qs_17h = num(21), tong = num(51),
    bhyt_quan = rowSums(sapply(38:44, num)), bh_than_nhan = num(45), te6 = num(46), bh_khac = num(47), bh_no_the = num(48), ban = num(49), dvyt = num(50),
    tong_file_chi_tieu = as.numeric(d[end, 2]), tong_file_thuc_ke = as.numeric(d[end, 3]))
}))
write.csv(out, "giuong_20_12_theo_don_vi.csv", row.names = FALSE, fileEncoding = "UTF-8")
for (y in unique(out$nam)) { o <- out[out$nam == y, ]; cat(y, ": don vi", nrow(o), "; tong chi tieu", sum(o$giuong_chi_tieu), "(file", o$tong_file_chi_tieu[1], "); thuc ke", sum(o$giuong_thuc_ke), "(file", o$tong_file_thuc_ke[1], "); kiem tra tong = cot thanh phan:", all(o$tong == o$bhyt_quan + o$bh_than_nhan + o$te6 + o$bh_khac + o$bh_no_the + o$ban + o$dvyt), "\n") }
w <- reshape(out[, c("nam", "don_vi", "giuong_chi_tieu", "giuong_thuc_ke")], idvar = "don_vi", timevar = "nam", direction = "wide"); print(w, row.names = FALSE)
