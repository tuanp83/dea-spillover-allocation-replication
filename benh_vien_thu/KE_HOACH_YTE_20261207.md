# Kế hoạch phân tích bản hướng y tế — chốt 07/12/2026, TRƯỚC khi chạy

Mọi kết quả dưới đây sẽ được báo cáo dù theo chiều nào. Đặc tả cũ (W_bn, BD+TV phân bổ lại,
trọng số chi phí cùng kỳ) chuyển thành đặc tả thay thế.

## Mẫu (không đổi)
39 khoa, 42 tháng 03/2022–08/2025, ≥20 đợt/tháng mọi tháng, 93,2% số đợt.

## Đặc tả chính (S0)
- y: số đợt ra viện khỏi/đỡ, trọng số case-mix = chi phí thực trung bình theo ICD-10 3 ký tự tính trên
  giai đoạn TRƯỚC mẫu 01/2021–02/2022 (chuẩn hóa trung bình 1 trên giai đoạn đó); mã không có ở giai đoạn trước
  → trung bình chương ICD; vẫn thiếu → 1. Không có trọng số chuẩn bên ngoài được công bố để kiểm chứng,
  nên mô tả đúng là trọng số của chính bệnh viện, tách thời gian khỏi đầu vào.
  (Kiểm tra trước: phủ 98,6% đợt trong mẫu; tương quan log trọng số trước/trong kỳ 0,92.)
- b: chi phí người bệnh tự trả, giá thực (góc bảo vệ tài chính). Thuốc–vật tư không phân bổ lại.
- Chất lượng: tử vong nội viện, tái nhập viện 30 ngày — chỉ mô tả theo nhóm khoa, không vào mô hình
  (82% khoa–tháng không có tử vong; 71% theo quý; 97% tái nhập về đúng khoa, tập trung khoa hóa trị theo chu kỳ).
- SDM (tháng): ln y, ln b theo ln BD (ngày giường), ln TV, ln CD; HTT, r = max(1, IC_p2), rmax 4.
- Phân bổ (tổng 12 tháng cuối, tức một năm kế hoạch): đầu vào DEA = giường chỉ tiêu × ngày (GCT), TV, CD;
  CHỈ GCT được phân bổ lại; TV, CD cố định. δ = 0,10. Giường của 2 khoa hồi sức (K04.4, K14.3) khóa cố định.
  Lan tỏa ước lượng theo BD được áp lên GCT (giả định công suất giường không đổi trong năm kế hoạch).
- W chính W_flow: W[r,s] = số người bệnh có lần ra viện ở khoa s và lần nhập viện kế tiếp tại BV108
  (trong 365 ngày) ra viện ở khoa r ≠ s, đếm trên 01/2021–02/2023; chuẩn hóa dòng; dòng 0 để nguyên
  (không nối bằng ICD). Có hướng, không đối xứng. (Kiểm tra trước: 684 lượt, 126 cặp, 6 khoa không nhận.)
- Quy trình: PoSI trong mẫu, khoảng PoSI, kiểm tra chéo hai nửa, phép thử hoán vị W (199) — dưới đúng LP chính.
- MC hiệu chỉnh: chạy lại với S0 và W_flow (150 lần lặp × 99 hoán vị; null / uoc_luong / gap_doi).

## Kịch bản quản trị (báo cáo, không dùng cho kiểm định)
- IR: không khoa nào giảm đầu ra; kế hoạch không tính lan tỏa có khả thi dưới hệ số ước lượng không.
- δ = 0,05.
- Quy đổi: PoSI × tổng y năm → đợt khỏi/đỡ quy đổi; PoSI × tổng b → triệu đồng tự trả.
- Bảng phân bổ theo nhóm khoa (không nêu mã khoa).

## Độ bền
R1 y không trọng số; R2 trọng số cùng kỳ; R3 W_flow chuyển vị (dòng ra); R4 W_bn không nối ICD;
R5 W_icd; R6 khóa lần lượt từng nhóm khoa; R7 biên theo nhóm (tham chiếu DEA chỉ trong nhóm);
R8 ước lượng trên 03/2023–08/2025 (sau cửa sổ dựng W); R9 đặc tả thay thế cũ (BD+TV phân bổ lại, W_bn nối ICD).

## Nhóm khoa (người dùng xác nhận 07/12/2026; K19.1 đã bỏ khỏi mẫu)
Hồi sức: K04.4, K14.3. Ung bướu–huyết học: K10.1, K10.2, K10.4, K10.5, K32.
Nội: K03, K03.1, K04.1, K04.3, K05.1, K05.2, K05.3, K06, K07, K08, K09, K11.1, K13, K14.1, K14.2, K50.
Ngoại: K19.1, K20, K21, K22.1, K22.2, K22.3, K23.1, K23.2, K24.1, K24.2, K24.3, K24.4.
Chuyên khoa lẻ: K27, K28, K29.1, K30.

## Không có trong dữ liệu
Nhân lực (bác sĩ, điều dưỡng FTE) theo khoa; đường chuyển khoa trong cùng đợt điều trị; ngày giường theo đoạn.

## Bổ sung 07/12/2026 (trước khi có bất kỳ kết quả nào của S0)
Ước lượng Lee–Yu đòi hỏi mọi dòng của W có liên kết; 6 khoa không nhận người bệnh nào trong cửa sổ dựng W,
5 khoa không có luồng người bệnh nào với khoa khác trong toàn bộ dữ liệu. Quy tắc: (1) có dòng vào → tỉ trọng dòng vào;
(2) không có dòng vào nhưng có dòng ra → tỉ trọng dòng ra; (3) không có cả hai → các khoa cùng khối tổ chức
(theo mã đơn vị, ví dụ A2-*), nếu không có thì cùng khối lớn (A nội / B ngoại), trọng số bằng nhau. Áp dụng tương tự cho W_flow chuyển vị.
R4 (W_bn không nối ICD) không ước lượng được vì 9 khoa cô lập → bỏ R4.

## Bổ sung 07/12/2026, chiều — nhân lực (ghi SAU khi đã có kết quả S0, S0 vẫn được báo cáo)
Số liệu bác sĩ, điều dưỡng theo đơn vị (2023 tính sẵn; 2024, 2025 đếm từ cột chức danh: "BS"/"BS TV", "ĐD"/"ĐD TV";
không tính lãnh đạo khoa, ĐD trưởng — quy tắc lệch ít nhất so với số 2023). Đặc tả chính mới S1 = S0 + bác sĩ và điều dưỡng
là hai đầu vào DEA cố định (SDM không đổi vì nhân lực chỉ có số năm). PTTYC (K19.1) không có trong bảng nhân lực → nhân lực 0,
không dùng làm tham chiếu DEA cho khoa khác. Kịch bản: phân bổ lại cả giường, bác sĩ, điều dưỡng (±10%).
Độ bền và MC hiệu chỉnh chạy lại trên S1. S0 (không nhân lực) báo cáo như một độ bền.
Bổ sung (cùng ngày): bỏ đơn vị phẫu thuật theo yêu cầu (K19.1) khỏi mẫu vì không có nhân lực theo đơn vị → 38 khoa,
262.064 đợt (84,1%). W, nhóm khoa và mọi phân tích dựng lại trên 38 khoa; S0 (không nhân lực, 39 khoa) giữ ở ket_qua_yte/khong_nhan_luc.

## Bổ sung 07/12/2026, tối — sau khi có MC hiệu chỉnh S1 (ghi SAU kết quả)
MC W_flow (150 lặp × 99 hoán vị): kích thước phép thử hoán vị 33% @10%, 21% @5% (vượt mức danh nghĩa); lực 72% (ước lượng), 99% (gấp đôi).
Kiểm tra chéo bám sát PoSI thật (−0,0003/0,0002; 0,0046/0,0041; 0,0125/0,0123). Bổ sung tiêu chí: so PoSI kiểm tra chéo quan sát
(trung bình hai chiều 0,0117) với phân phối của nó ở kịch bản không lan tỏa → 1/150 lần lặp vượt (p mô phỏng 2/151 = 0,013).
p hoán vị 0,075 vẫn được báo cáo; ở cỡ mẫu này 27% lần lặp không lan tỏa cho p ≤ 0,075. Bài ghi rõ tiêu chí này được bổ sung sau kết quả đầu tiên.
