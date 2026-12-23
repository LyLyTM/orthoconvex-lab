# orthoconvex-lab — Đa giác orthoconvex rỗng lớn nhất: DP staircase exact trên mô hình nhỏ

Lab mô phỏng chính xác (thư viện chuẩn Python, số học `Fraction`) lấy cảm hứng từ
Fernández Goycoolea–Herrera–Pérez-Lantero–Seara, *Computing a Maximum-Area Empty
Orthoconvex Polygon in Near-Quadratic Time* (arXiv:2612.37472, nộp 22/12/2026).
**Chỉ abstract được đọc**: mô hình dưới đây là tái dựng tường minh của lab, không
phải thuật toán của tác giả; độ phức tạp O(n² log n) thời gian / O(n²) bộ nhớ và
recurrence của González-Aguilar et al. **không** được tái lập ở đây. Mọi con số
trong README đều do benchmark của repo này tính ra.

## Mô hình lab

- Hình chữ nhật `[0,W]×[0,H]`, n điểm trong (vị trí tổng quát ở census chính;
  trường hợp suy biến xét riêng). Tọa độ điểm + biên hình chữ nhật tạo **lưới
  nén**; ứng viên là hợp các ô lưới **lồi theo hàng và theo cột** (giao với mỗi
  dải hàng/cột liên tục) — dạng rời rạc của orthoconvex. Điểm nằm trong phần
  trong ⟺ cả 4 ô quanh đỉnh lưới của nó đều được chọn, nên tính rỗng là ràng
  buộc giữa hai cột kề nhau.
- Cột i mô tả bằng khoảng hàng `[lo,hi]`. Lồi theo hàng ⟺ `lo` có dạng thung
  lũng (không tăng rồi không giảm) và `hi` dạng núi (không giảm rồi không
  tăng): DP quét cột với **hai bit pha**. Ba cách tính độc lập: DP chuyển đổi
  mọi cặp, DP nhanh trả lời cực đại orthant 2D bằng lưới prefix/suffix-max
  (tách theo việc khoảng trước có phủ hai hàng quanh điểm trên biên chung hay
  không), và **oracle liệt kê mọi tập con ô** kiểm lồi hàng/cột + rỗng.
- Đối chứng: hình chữ nhật rỗng lớn nhất, đa giác skyline đơn điệu (đáy cố
  định, biên trên không tăng), biến thể cấm pinch (hai cột kề phải giao nhau
  ít nhất một hàng thay vì chạm góc), lưới tinh chỉnh thêm mọi trung điểm.
- Nguyên thủy của bài báo — **bao trên của tập đường thẳng**, truy vấn
  O(log n) — được cài exact bằng breakpoint `Fraction` và đối chiếu brute
  force; DP của lab không dùng nó (chuyển đổi tối ưu bằng orthant-max), nên
  độ phức tạp lab là O(n³) thao tác đếm được, không phải O(n² log n).

## Phát hiện chính (số exact từ `benchmarks/bench.py`, 8 bảng, ~99 giây)

1. **Ba cách tính khớp tuyệt đối.** Mọi tập con của 4 điểm trong 2×2 trong
   hình 3×3 (16 instance), mọi hoán vị n=3 trong 4×4 (6 instance): DP thường
   = DP orthant = oracle liệt kê ô, 0 lệch. Random n=5..8: DP nhanh = DP
   thường 100/100.
2. **Một điểm có công thức đóng.** Diện tích tối ưu = toàn hình trừ hình chữ
   nhật góc nhỏ nhất trong bốn hình từ điểm tới bốn góc — khớp 361/361 vị trí
   trên lưới 19×19. Tâm là tệ nhất (0,75), sát góc gần như miễn phí (0,9975),
   trung bình vị trí đều 0,9307.
3. **Diện tích tối ưu suy giảm chậm theo n.** Điểm hoán vị trong hình
   (n+1)²: tỉ lệ diện tích trung bình n=4 là 0,693, n=8 là 0,605, n=16 là
   0,512, n=32 là 0,423 (30 mẫu/n; n=2 là 0,778 cao hơn n=1 do điểm nằm ở
   1/3–2/3 thay vì tâm). Điểm chéo (i,i) có công thức exact kiểm chứng
   n=1..14: diện tích = (n+1)² − ⌈n²/2⌉, tức mất đúng nửa hình vuông điểm.
4. **Orthoconvex thắng hình chữ nhật ngày càng đậm.** Tỉ lệ diện tích
   orthoconvex / hình chữ nhật rỗng lớn nhất: trung bình 1,15 ở n=1 → 1,41
   ở n=4 → **1,63 ở n=8** (max 2,04); so skyline đơn điệu 1,11 → 1,55
   (max 2,39). Càng nhiều điểm, hình chữ nhật càng lãng phí vì không uốn
   quanh điểm được.
5. **Tối ưu luôn chạm cả bốn cạnh, pinch không bao giờ cần.** Census 300
   instance n=2..7: đa giác tái dựng chạm 4/4 cạnh **300/300**; cấm chạm góc
   (pinch) không làm giảm diện tích lần nào (**0/300** pinch thắng thật);
   và **số bậc thang của biên = số điểm nằm trên biên, 300/300** (trung bình
   3,47 bậc, max 7) — mỗi bậc thang "trả" bằng đúng một điểm trên biên.
6. **Nén tọa độ không mất mát trong census.** Thêm mọi tọa độ trung điểm vào
   lưới (cạnh được phép nằm giữa hai tọa độ điểm): 60/60 instance n=3,5,7
   diện tích không đổi. Điểm trùng tọa độ x vẫn tính được exact; jitter
   1/1000 đổi diện tích đúng 1/100 ở ví dụ kiểm tra — liên tục, không nhảy.
7. **Orthant-max cắt chuyển đổi theo hệ số tăng dần; bao đường thẳng bão
   hòa.** Đếm thao tác: n=8 DP thường 45.180 chuyển đổi so 22.324 thao tác
   orthant (2,0×), n=12 là 4,1×, n=16 là 7,0× (n=4 orthant còn thua 0,7× vì
   chi phí dựng lưới). Bao trên: 10/40/160 đường thẳng hệ số nguyên
   [−20,20] cho bao trung bình 3,6/5,3/5,4 đoạn — bão hòa vì dốc bị chặn —
   truy vấn trung bình 1,9–2,4 so sánh so brute 10–160, 0 lệch.
8. **Mất mát của các điểm dưới cộng tính, điểm thừa tăng theo n.** Hai điểm:
   mất mát chung nhỏ hơn tổng mất mát từng điểm 74/200, bằng 126/200, lớn
   hơn **0/200** (tỉ lệ trung bình 0,938). Leave-one-out: tổng marginal /
   tổng mất mát trung bình 0,740 (n=4) → 0,599 (n=8); marginal lớn nhất chỉ
   chiếm 0,418 → 0,270 tổng mất mát; điểm marginal bằng 0 (xóa không đổi
   tối ưu) tăng 17/160 → **88/320** — hơn một phần tư số điểm không ràng
   buộc tối ưu ở n=8.

## Chạy

```bash
python3 -m unittest discover -s tests   # 23 test, ~14 giây
python3 -m benchmarks.bench             # 8 bảng exact, ~99 giây
```

## Giới hạn

Mô hình ô lưới nén là tái dựng của lab: đa giác ứng viên có cạnh trên đường
lưới nén (bảng 6 cho thấy tinh chỉnh trung điểm không đổi diện tích trong
census, nhưng đó không phải chứng minh cho mọi cấu hình liên tục). Pinch
(chạm góc) được phép trong mô hình ô; bảng 5 cho thấy nó không bao giờ thắng
thật trong census, nhưng chưa chứng minh. Đẳng thức bậc thang = điểm biên là
quan sát census trên đa giác tái dựng theo tie-breaking của DP, chưa phải
định lý. Census random dùng điểm nguyên/hoán vị, không phải điểm liên tục
đều. Hướng mở: đọc toàn văn đối chiếu recurrence + cách staircase sinh đường
thẳng thật, cài DP O(n² log n) với bao đường thẳng trong chuyển đổi, chứng
minh/bác bỏ đẳng thức bậc thang và tính không-mất-mát của nén tọa độ, census
điểm liên tục và hình chữ nhật tỉ lệ cực đoan, đếm số đa giác tối ưu phân
biệt.

## English summary

Exact small-model lab (stdlib Python, `Fraction` arithmetic) inspired by the
abstract of Fernández Goycoolea et al., *Computing a Maximum-Area Empty
Orthoconvex Polygon in Near-Quadratic Time* (arXiv:2612.37472); only the
abstract was read and no author algorithm or complexity bound is reproduced.
On the coordinate-compressed grid, candidates are row- and column-convex cell
unions; a point is interior iff all four cells around its grid vertex are
chosen. Column intervals sweep left to right with two phase bits (valley
lower chain, mountain upper chain), solved three independent ways: all-pairs
DP, orthant-max DP with prefix/suffix grids, and a cell-subset oracle — all
agree exactly on every census instance. Findings: one point has the closed
form "rectangle minus smallest corner rectangle" (361/361 positions, worst
0.75 at the center); optimal area fraction decays slowly (mean 0.69 at n=4,
0.61 at n=8, 0.42 at n=32, diagonal points exactly (n+1)² − ⌈n²/2⌉);
orthoconvex beats the largest empty rectangle by 1.15× at n=1 growing to
1.63× mean (2.04× max) at n=8; the reconstructed optimum touches all four
sides 300/300, corner-touching (pinch) never strictly helps (0/300), and
staircase steps equal boundary points 300/300; midpoint grid refinement
never changes the area (60/60); orthant transitions beat naive by 2.0×/4.1×/
7.0× counted operations at n=8/12/16 while the exact line-envelope primitive
saturates at ~5.4 segments for bounded integer slopes; point losses are
subadditive (joint loss exceeds the sum of single losses 0/200) and
zero-marginal points reach 88/320 at n=8.
