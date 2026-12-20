# geotrans-lab — transversal cạnh của geodesic cực đại trên lưới trụ và torus

Mô phỏng/kiểm chứng chính xác bài báo **R. Prabha, B. Sandhiya & Paul
Manuel, "Edge Geodesic Transversal of Cylinder and Toroidal Grids"**
(arXiv:2612.28229, nộp 17/12/2026). Đã đọc abstract và bản review máy
đọc toàn văn (Pith, 18/12/2026) tóm tắt định lý; chưa đọc trực tiếp
PDF gốc, nên các phát biểu về bài báo dưới đây ghi rõ nguồn đó.

Bài toán: một *geodesic* là đường ngắn nhất; nó *cực đại* nếu không
là đường con của geodesic nào khác. Số transversal cạnh `gte(G)` là
cỡ nhỏ nhất của tập cạnh giao mọi geodesic cực đại. Bài báo giới
thiệu bổ đề transversal cho cận dưới qua đồ thị con cảm sinh, và giải
cho đồ thị trụ `P_r □ C_s` cùng lưới torus `C_r □ C_s`.

Repo này dựng **oracle chính xác tuyệt đối** (thư viện chuẩn thuần):

- **Liệt kê geodesic cực đại qua cặp đầu mút**: đường ngắn nhất
  `u–v` cực đại khi và chỉ khi không đầu nào kéo dài được (không đỉnh
  kề `x` của `u` với `d(x,v) = d(u,v)+1`, tương tự phía `v`); tính
  cực đại chỉ phụ thuộc đầu mút, nên liệt kê mọi đường ngắn nhất
  giữa các cặp đầu mút cực đại. Tiêu chí này được test đối chiếu
  định nghĩa gốc (liệt kê mọi đường đơn, lọc đường con) trên 13 đồ thị.
- **Tối ưu hitting-set chính xác** bằng hai bộ giải branch-and-bound:
  rẽ nhánh theo geodesic chưa phủ (cận packing rời cạnh + trọng số
  packing phân số), và LP branch-and-bound rẽ nhánh cạnh có giá phân
  số gần 1/2 nhất — mạnh hơn hẳn khi khoảng nguyên lớn (chu trình lẻ).
- **LP packing phân số** bằng revised simplex tự cài (đối ngẫu là
  transversal phân số), kiểm chứng đối ngẫu yếu/mạnh trong test.
- Xây dựng tường minh, công thức đóng, DP cây, transversal đỉnh
  `gt(G)`, độ tới hạn của cạnh, đếm số tối ưu.

## Phát hiện chính (benchmark 15 bảng, ~163 giây)

- **Công thức trụ cần sửa: `gte(P_r □ C_s) = min(s, 2r)` khi `s` chẵn,
  `min(s, 3r)` khi `s` lẻ** — oracle khớp mọi ô `r=2..6, s=3..12`.
  Giá trị `s` được review tóm tắt cho bài báo gãy khi `r` nhỏ:
  `P_2 □ C_6` tối ưu 4 (không phải 6), `P_3 □ C_8` tối ưu 6,
  `P_2 □ C_7` tối ưu 6, `P_4 □ C_10` tối ưu 8. Xây dựng đối thủ:
  cạnh chu trình cắt qua 2 (s chẵn) / 3 (s lẻ) lát cắt đối cực trong
  mọi hàng, cỡ `2r/3r`, thắng xây dựng `s` cạnh bậc thang khi `r`
  nhỏ. Nếu định lý gốc có điều kiện ẩn kiểu `s ≤ 2r/3r` thì hai kết
  quả khớp nhau; dạng `min` là dạng đúng không điều kiện. Đẹp hơn:
  đáp án là `min` của hai cận dưới theo bản sao — `s` bản sao cột
  `P_r` (mỗi bản `gte=1`) và `r` bản sao hàng `C_s` (mỗi bản
  `gte=2/3`) — đúng hình dạng bổ đề của bài báo áp cả hai chiều.
- **Torus khớp Theorem 6.6 (đối xứng hoá)**: `2·min(r,s)` chẵn–chẵn,
  `3·min(r,s)` lẻ–lẻ, `min(2·odd, 3·even)` hỗn hợp — cũng là
  `min(r·gte(C_s), s·gte(C_r))`. Oracle chứng minh exact tới
  `r,s ≤ 9` trừ các ô lẻ lớn (7×7, 7×9, 9×9… chỉ có khoảng
  `[cận LP .. xây dựng]`, ví dụ 7×7 là `[17..21]`). Review cũng chỉ
  ra phát biểu gốc thiếu thứ tự `r ≤ s` cho trường hợp hỗn hợp;
  dạng đối xứng trên sửa điểm đó.
- **LP có công thức đóng và khoảng nguyên tới 4/3**: trụ
  `LP = min(s, rs/⌊s/2⌋)`, torus `LP = rs/max(⌊r/2⌋,⌊s/2⌋)`
  (khớp 3..8 × 3..8). Tỉ số opt/LP đạt 1,364 ở `P_2 □ C_11`
  (4,4 → 6), 4/3 ở `P_3 □ C_9` và torus 4×9, 1,286 ở torus 5×7;
  LP chặt đúng khi phía thắng là phía chẵn. Packing nguyên còn yếu
  hơn: trụ packing = `min(s,2r)` trừ ngoại lệ `s=2r+1` (packing
  `=s`), nên ở `s` lẻ lớn packing kẹt ở `2r` trong khi tối ưu `3r`
  (torus 5×5: packing greedy 11, tối ưu 15).
- **Greedy tệ đúng chỗ lẻ**: greedy chọn 12 thay vì 9 ở `P_4 □ C_9`,
  15 thay vì 11 ở `P_5 □ C_11` (tỉ số 4/3 và 15/11); greedy ngẫu
  nhiên hoá chạm tối ưu trong 60 lần thử nhưng trung bình còn tệ
  hơn greedy xác định. Trên torus greedy lại tối ưu ở các ca đã đo.
- **Cấu trúc cứng**: mọi geodesic cực đại của trụ/torus có cùng độ
  dài (`(r−1)+⌊s/2⌋` / `⌊r/2⌋+⌊s/2⌋`), hình chiếu lên mỗi thừa số
  là geodesic cực đại của thừa số đó (số bước theo từng chiều cố
  định tuyệt đối). Ở torus 4×6, **chỉ cạnh hướng chu trình mới xuất
  hiện trong tối ưu** (24/24 cạnh hướng đó thuộc một tối ưu nào đó,
  0/24 cạnh hướng hàng) — mọi tối ưu nằm trọn trong các hàng thắng.
- **Nhạy cảm ngược trực giác**: xoá một cạnh hướng hàng của torus
  4×6 làm `gte` **tăng 2** (8 → 10) trong khi xoá cạnh hướng chu
  trình giảm 1, xoá một đỉnh luôn giảm 1. Ở trụ `P_3 □ C_7` xoá
  cạnh chu trình tăng 1, xoá bậc thang không đổi, xoá đỉnh không đổi.
- **Các họ khác**: lưới `gte(P_r □ P_s) = min(4,r,s)` (geodesic cực
  đại là đường đơn điệu góc–góc; 2 cạnh ở mỗi góc đối diện là đủ,
  không phải `min(r,s)`); siêu khối `Q_d`: `2^{d−1}`; `K_n`: mọi
  cạnh; Petersen: 10/15 cạnh; wheel `W_6/W_8/W_10`: 6/9/12;
  `K_{3,3}/K_{4,4}/K_{3,5}`: 6/12/12; Möbius ladder 4/5/6: 8/6/6.
  Torus 3 chiều `C_3^3` và `C_4^3`: LP = packing = greedy = 27 và
  32 nên exact.
- **Cây**: geodesic cực đại là đường lá–lá và **`gte = L − 1`** với
  `L` là số lá (DP giữ cạnh sao cho mỗi thành phần chứa tối đa một
  lá khớp oracle trên 60 cây ngẫu nhiên, và giá trị luôn đúng
  `L−1`). Transversal đỉnh rẻ hơn hẳn ở ca sao (`gt=1`, `gte=6`)
  và Petersen (`gt=4`, `gte=10`); torus 5×5: `gt=9`, `gte=15`.
- **Đếm tối ưu chu trình**: `C_n` chẵn có `n/2` tối ưu; lẻ:
  `C_5:6, C_7:20, C_9:50, C_11:95`.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # test oracle + công thức
python3 benchmarks/bench_geotrans.py       # 15 bảng benchmark
```

Không phụ thuộc ngoài thư viện chuẩn Python ≥ 3.10.

## English summary

Exact oracle for the edge geodesic transversal number `gte(G)`
(smallest edge set meeting every maximal geodesic), built around
Prabha–Sandhiya–Manuel (arXiv:2612.28229). Maximal geodesics are
enumerated via maximal endpoint pairs; the optimum is proved by
branch-and-bound with packing and fractional-packing (LP) bounds,
the LP solved by a hand-written revised simplex. Findings: the
cylinder value is `min(s, 2r)` for even `s` and `min(s, 3r)` for odd
`s` — the summarised value `s` fails for small `r` (e.g.
`gte(P_2 □ C_6) = 4`); the torus formula of Theorem 6.6 holds in
symmetrised form `min(r·gte(C_s), s·gte(C_r))`; LP optima have
closed forms with integrality gap up to 4/3; greedy is 4/3 off on
odd cylinders; grids satisfy `gte(P_r □ P_s) = min(4, r, s)`; trees
satisfy `gte = L − 1` for `L` leaves.
