# tradeprophet-lab

Trader online so với prophet dưới ràng buộc downward-closed, census
exact ở quy mô nhỏ: số phủ phân số `D` tính exact bằng LP đối ngẫu,
chiến lược biết luật (known-law), một mẫu bổ sung / so sánh hai quan sát
liên tiếp với ba luật phá hoà ngẫu nhiên, cover-dip, và các ablation,
trên họ matching sao `K1,d`, `K2,2`, `K3,3`, đường đi, chu trình,
k-subset, partition và knapsack.

**English summary.** Exact small-scale laboratory for trading prophets
under downward-closed constraints, self-formalised from the abstract of
Schaller (arXiv:2612.39816). The fractional covering number `D` is
computed exactly by dual-LP vertex enumeration: `D = Delta` for
matchings of `K_{d,d}` and stars, `D = m/k` for k-subsets, but
`D = 5/2 > Delta = 2` for matchings of the odd cycle `C5`, and `D = 3`
for a (1,1)-partition on blocks of sizes 2+3. Under a known i.i.d. law
the per-step optimal portfolio is `argmax_x <x, mu - p_t>`; in a census
of 720 random distributions its ratio to the prophet never fell below
`1/(1+D)` (minima 0.57-0.72), and on the class+zero family it tends to
`1/D` from above, while the three-point single-item family makes it
tend to the sharp `1/2`. One extra sample compared against the current
price (`argmax_x <x, a - b>`) is load-bearing in its randomisation:
deterministic tie-breaking collapses like `(1-q)/d -> 0` on the
class+zero family, uniform tie-breaking over all maximisers falls
below `1/(1+D)` there for `K_{d,d}` (0.2875 < 1/3 at q=99/100), uniform
over maximal maximisers is exactly `1/d` on stars but violates the
bound in 3/300 random `K2,2` distributions, and a 50/50 mixture of the
two rules is closest (1 violation in 720, by 0.0025). Cover-dip
(random covering portfolio, hold its fallen items) has the exact
identity profit `= (1/(2D)) * sum_i E[(c_i-b_i)+]`, hence a `1/(2D)`
guarantee, tight on stars. For a single item, successive comparison
over exchangeable prices has exact total ratio `(n-2)/(2(n-1))`; but
for matchings, finite-permutation exchangeability breaks the abstract's
`(n-2)/((n-1)(1+D))` bound for every tie rule tested (e.g. worst
`1/13 < 1/6` for star3 at n=4), suggesting the paper's exchangeability
is the extendable/i.i.d.-mixture notion — reconciling this needs the
full text. The first interval contributes exactly zero expected profit
to any fixed portfolio, which is the `(n-2)/(n-1)` factor; one sample
removes that loss. Momentum and current-best ablations lose money on
average (mean ratios about -0.51 and -0.62). Pure standard library;
18 unit tests; benchmark of 10 tables in about 57 seconds.

## Nguồn và phạm vi

- Bài báo: Matthew Schaller, *Trading Prophets under Downward-Closed
  Constraints*, arXiv:2612.39816 (nộp 23/12/2026),
  https://arxiv.org/abs/2612.39816
- Chỉ đọc abstract. Abstract khẳng định (của tác giả, chưa tái lập
  chứng minh): họ downward-closed với số phủ phân số `D` có tỉ số lợi
  nhuận kỳ vọng sắc `1/(1+D)` khi biết luật i.i.d.,
  `(n-2)/((n-1)(1+D))` khi không biết luật/mẫu, so sánh hai quan sát
  liên tiếp đạt tỉ số đó với mọi giá exchangeable, một mẫu i.i.d. bổ
  sung khôi phục tỉ số biết luật; matching hai phía bậc tối đa `Delta`
  có `D = Delta` và tỉ số xác định không luật/mẫu là
  `floor((n-2)/(Delta+1))/(n-1)`.
- Lab tự hình thức hoá quy ước sau và mọi số liệu đều theo quy ước
  này: `m` món, họ khả thi `F` downward-closed (bitmask); `n` ngày với
  vector giá `p_1..p_n` không âm; sau khi thấy `p_t` trader giữ danh
  mục khả thi `x_t`, lợi nhuận `sum_t <x_t, p_{t+1}-p_t>`; prophet
  biết toàn bộ đường giá và vì lợi nhuận tách theo từng bước nên lợi
  nhuận prophet là `sum_t max_{x in F} <x, p_{t+1}-p_t>`. `D` là số
  nhỏ nhất sao cho có phân phối trên `F` phủ mỗi món với xác suất
  `>= 1/D`; theo đối ngẫu LP, `1/D = min_{w>=0, sum w=1} max_{x in F}
  <w,x>`, tính exact bằng liệt kê đỉnh hữu tỉ (chỉ cần portfolio cực
  đại). Định nghĩa giao dịch / fractional covering / exchangeable của
  bài báo cần toàn văn để đối chiếu; lab không khẳng định bài báo sai.

## Chiến lược được đo

- **Known-law (KL):** `x_t = argmax_x <x, mu - p_t>`, `mu = E[p]` —
  tối ưu từng bước khi biết luật i.i.d. (lợi nhuận tách bước).
- **One-sample / successive comparison (OS/SC):** so giá hiện tại `b`
  với một mẫu i.i.d. bổ sung (hoặc giá ngày trước) `a`, giữ maximiser
  của `<x, a-b>` ("mua cái đã giảm"). Ba luật phá hoà: xác định
  (deterministic), đều trên mọi maximiser (tie), đều trên maximiser
  cực đại trong `F` (maximal), và trộn 50/50 hai luật đều (mix).
- **Cover-dip:** rút danh mục phủ ngẫu nhiên `S` (mỗi món thuộc `S`
  với xác suất `1/D`), giữ `{i in S: a_i > b_i}`, hoà giữ với xác
  suất 1/2.
- **Ablation:** momentum `argmax <x, b-a>`, current-best
  `argmax <x, b>`, previous-best `argmax <x, a>`, danh mục rỗng.

## Phát hiện chính

1. **D exact:** matching `K_{d,d}` và sao `K1,d` có `D = d`; k-subset
   của `m` món có `D = m/k`; matching chu trình lẻ `C5` có
   `D = 5/2 > Delta = 2` (mỗi cạnh được phủ tối đa 2/5) trong khi
   `C6` có `D = 2`; partition cap (1,1) trên khối 2+3 có `D = 3`;
   knapsack trọng số 1,2,3 cap 3 có `D = 2`.
2. **Known-law không vi phạm cận trong census:** 720 phân phối ngẫu
   nhiên (sao3/K2,2/K3,3) tỉ số KL tối thiểu 0,57-0,72, luôn trên
   `1/(1+D)`. Họ class+zero (giá 0 với xác suất `q`, còn lại là chỉ
   thị một lớp màu) cho tỉ số KL tiến về `1/D` từ trên khi `q -> 1`;
   họ ba điểm một món `{0,1,2}` xác suất `eps, 1-2eps, eps` cho KL
   tiến về đúng cận sắc `1/2` (50/99 tại eps=1/100).
3. **Ngẫu nhiên hoá phá hoà chịu lực, nhưng chưa luật nào phổ quát:**
   phá hoà xác định sụp như `(1-q)/d -> 0` trên họ class+zero; đều
   trên mọi maximiser tụt dưới cận ở `K_{d,d}` (K2,2 q=99/100:
   0,2875 < 1/3; K3,3: 0,2070 < 1/4) dù không vi phạm trong census
   ngẫu nhiên; đều trên maximiser cực đại đúng `1/d` trên sao và
   `1/2` trên K2,2 ở họ class+zero nhưng vi phạm 3/300 phân phối
   K2,2 ngẫu nhiên (thấp nhất 11/42); trộn 50/50 gần nhất (1 vi phạm
   trong 720, thấp hơn cận 0,0025). Luật ngẫu nhiên đúng của bài báo
   cần toàn văn.
4. **Cover-dip có đẳng thức exact:** lợi nhuận từng bước bằng
   `(1/(2D)) * sum_i E[(c_i-b_i)+]` (kiểm chứng sai số 0 trên 180
   phân phối), nên bảo đảm `1/(2D)`, và chặt trên sao (đúng `1/(2d)`
   trên họ class+zero).
5. **Một món, exchangeable:** so sánh liên tiếp đạt đúng
   `(n-2)/(2(n-1))` trên mọi đa tập đã thử (kể cả có hoà), khớp công
   thức abstract với `D = 1`.
6. **Exchangeable hữu hạn phá cận ở matching:** trên hoán vị đều của
   đa tập hữu hạn, mọi luật phá hoà đều có ca dưới
   `(n-2)/((n-1)(1+D))` (sao3 n=4: xấu nhất 1/13 so cận 1/6, 8-10/150
   đa tập dưới cận; K2,2 n=5: 3-6/150 dưới cận), trong khi cùng luật
   đó trên giá i.i.d. gần như không vi phạm. Exchangeability hữu hạn
   (không mở rộng được) yếu hơn exchangeability mở rộng được/hỗn hợp
   i.i.d.; điểm này cần toàn văn đối chiếu, không khẳng định bài báo
   sai.
7. **Khoảng đầu tiên bằng 0:** mọi danh mục cố định ở ngày 1 có lợi
   nhuận kỳ vọng khoảng đầu đúng 0 dưới hoán vị đều — nguồn gốc hệ số
   `(n-2)/(n-1)`. Một mẫu bổ sung giao dịch được cả khoảng đầu nên
   khôi phục tỉ số từng bước đầy đủ (bảng 10: n=5, sao3 q=9/10, SC
   tổng 1/4 so một mẫu 1/3 so known-law 10/29).
8. **Ablation thua:** momentum tỉ số trung bình khoảng -0,51,
   current-best khoảng -0,62, previous-best đúng 0; mua cái đã giảm
   là hướng đúng duy nhất trong các biến thể đã thử. Tỉ số xác định
   `floor((n-2)/(Delta+1))/(n-1)` của abstract luôn <= tỉ số ngẫu
   nhiên và bằng 0 khi `n <= Delta+1`.

## Chạy

```bash
python3 -m unittest discover -s tests   # 18 test
python3 -m benchmarks.bench             # 10 bảng, khoảng 57 giây
```

Thư viện chuẩn thuần, mọi kỳ vọng là `Fraction` exact.

## Hướng tiếp theo (v0.2)

- Đọc toàn văn đối chiếu định nghĩa giao dịch, fractional covering,
  exchangeable và luật ngẫu nhiên hoá gốc; tìm luật phá hoà phổ quát
  đạt `1/(1+D)` hoặc chứng minh máy tính cho luật trộn.
- Họ sắc cho known-law ở `D > 1` (census hiện chỉ thấy `1/D`); tối ưu
  hoá tỉ số KL trên phân phối hỗ trợ nhỏ bằng LP phân số.
- Chiến lược xác định cho matching đạt `floor((n-2)/(Delta+1))/(n-1)`
  (pha màu/offset) và chứng chỉ không làm tốt hơn ở quy mô nhỏ.
- Ràng buộc khác nhau cho hai người chơi và giá độc lập thứ tự ngẫu
  nhiên (abstract nhắc), lợi ích của giá ngày trước ngoài một mẫu.
