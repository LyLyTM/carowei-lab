# carowei-lab

Cận **Caro–Wei cho tính k-độc lập** — phòng thí nghiệm số học **exact**,
thư viện chuẩn Python thuần.

> English summary: exact-arithmetic laboratory on the Caro--Wei bound
> for k-independence (Caro--Yuster, arXiv:2612.41282, abstract only).
> alpha_k(G) is the largest vertex subset inducing maximum degree at
> most k; the authors claim alpha_k(G) >= sum_v (k+1)/(deg(v)+k+1),
> settling a conjecture of Bojilov--Caro--Hansberg--Nenov. Census of
> all 32,768 labelled graphs on 6 vertices: 0 violations for
> k = 0..3. Equality is rare and rigid: k=0 gives exactly the disjoint
> unions of cliques (203 graphs); k=1 gives only the empty graph,
> C4 plus isolates (45) and the octahedral graph K_{2,2,2} (15);
> k>=2 gives only the empty graph at n=6, and no complete bipartite
> K_{a,b} with a,b<=14 is tight for k>=2 (for k=1 only K_{2,2}).
> The naive scaled classical bound (k+1) sum_v 1/(deg(v)+1) is false
> on 14,955/32,768 census graphs at k=1 and 29,940/32,768 at k=2:
> the +k in the denominator is load-bearing. Random-order rules:
> the threshold rule (select v iff at most k neighbours precede it)
> has expectation exactly the scaled classical bound but is feasible
> only 10--67% of orders; adding k dummy tokens makes the expectation
> exactly the Caro--Wei bound, yet the set is still infeasible on
> 19--34% of orders and greedy repair of it falls below the bound
> (e.g. C6, k=1: repair mean 172/63 < 3). Feasible random-order greedy
> usually beats the bound but not always: a 6-vertex tree at k=2 has
> exact greedy mean 22/5 < bound 31/7 < alpha_2 = 5. The classical
> closed-neighbourhood induction step (some v with bound drop <= 1
> after deleting N[v]) works on all census graphs at k=0 but fails
> on 911/32,768 at k=1 and 10,703/32,768 at k=2, so that proof route
> cannot close directly for k>=1. Ratio alpha_k/bound: cliques tend
> to 1 as n grows (K48, k=1: 1.021), cycles sit at exactly 4/3,
> stars tend to 3/2, K_{a,a} at k=1 has ratio (a+2)/4 growing
> linearly; random graphs G(12,p) have mean ratio 1.33--1.65.

## Nguồn cảm hứng và phạm vi

Bài báo: *A Caro--Wei bound for k-independence* (Yair Caro, Raphael
Yuster, arXiv:2612.41282, nộp 24/12/2026). Lab này **chỉ đọc
abstract**, không đọc toàn văn. Abstract định nghĩa `alpha_k(G)` là
lực lượng lớn nhất của tập đỉnh cảm sinh đồ thị con bậc tối đa `≤ k`,
và khẳng định `alpha_k(G) ≥ Σ_v (k+1)/(deg(v)+k+1)`, giải quyết phỏng
đoán của Bojilov, Caro, Hansberg và Nenov (khẳng định của tác giả;
lab không tái lập chứng minh, đặc trưng trường hợp đẳng thức của bài
báo gốc cần toàn văn).

Định nghĩa trọn trong abstract nên lab hình thức hoá trực tiếp cho đồ
thị đơn vô hướng: `alpha_k` exact bằng branch-and-bound (đối chiếu
liệt kê tập con), cận và mọi kỳ vọng bằng `Fraction`, census đầy đủ
32.768 đồ thị có nhãn `n=6`, họ cấu trúc có công thức đóng kiểm chứng
bằng brute-force, và các quy tắc thứ tự ngẫu nhiên liệt kê mọi hoán vị.

## Phát hiện chính

- **Census `n=6`, `k=0..3`: 0 vi phạm.** Tỉ số `alpha_k`/cận trung
  bình 1,36–1,55; cực đại 12/5 (`k=0`), 35/19 (`k=1`), 40/23 (`k=2`),
  7/4 (`k=3`); slack trung bình 1,00–1,54.
- **Đẳng thức cứng nhắc.** `k=0`: đúng 203 đồ thị, mọi thành phần là
  clique (cổ điển). `k=1`: chỉ 61 đồ thị — rỗng, `C4` + 2 đỉnh cô lập
  (45 bản gán nhãn), bát diện `K_{2,2,2}` (15 bản). `k=2,3`: chỉ đồ
  thị rỗng. Quét `K_{a,b}`, `a,b≤14`: đẳng thức chỉ tại `(1,1)` cho
  `k=0` và `(2,2)` cho `k=1`; không ca nào cho `k≥2`.
- **`+k` ở mẫu số chịu lực.** Cận ngây thơ `(k+1)·Σ 1/(deg+1)` sai
  trên 14.955/32.768 đồ thị census tại `k=1` và 29.940/32.768 tại
  `k=2`. Cận Turan/Jensen và cận theo `Δ` yếu hơn cận Caro–Wei tối đa
  3/5 và 2 tại `k=1`.
- **Ba quy tắc thứ tự ngẫu nhiên.** Ngưỡng "≤k đỉnh kề đứng trước":
  kỳ vọng đúng bằng cận ngây thơ nhưng tập chọn khả thi chỉ
  1/10–2/3 số thứ tự. Thêm `k` token giả vào thứ tự: kỳ vọng đúng
  bằng cận Caro–Wei từng đỉnh `(k+1)/(deg+k+1)`, nhưng tập vẫn bất
  khả thi 19–34% số thứ tự và sửa tham lam (xóa đỉnh bậc cảm sinh lớn
  nhất) rơi xuống dưới cận, ví dụ `C6, k=1`: 172/63 < 3; sao 6 đỉnh
  `k=1`: 24/7 < 76/21. Greedy khả thi theo thứ tự ngẫu nhiên thường
  thắng cận (`K_{3,3}, k=1`: kỳ vọng đúng bằng cận 12/5) nhưng có
  phản ví dụ: cây 6 đỉnh cạnh `(0,1),(1,3),(1,4),(1,5)` tại `k=2` có
  kỳ vọng greedy đúng 22/5 < cận 31/7 < `alpha_2 = 5`.
- **Quy nạp xóa lân cận đóng không đóng được.** Bước quy nạp cổ điển
  cần đỉnh `v` với độ rơi cận sau khi xóa `N[v]` tối đa 1: đúng mọi
  đồ thị census tại `k=0` (rơi tối đa đúng 1), nhưng hỏng 911/32.768
  đồ thị tại `k=1` (rơi tối thiểu xấu nhất 12/7) và 10.703/32.768 tại
  `k=2` (9/4) — chứng minh cho `k≥1` cần ý tưởng khác.
- **Họ cấu trúc.** Clique tỉ số →1 theo `n` (`K48, k=1`: 1,021; cận
  tiệm cận `k+1` từ dưới), chu trình đúng 4/3 mọi `n` chia hết cho 3
  tại `k=1`, sao →3/2, đường →4/3; `K_{a,a}` tại `k=1` tỉ số
  `(a+2)/4` tăng tuyến tính (a=10: 3,0) trong khi `alpha_1 = a`.
  Petersen `alpha = 4,6,7,10` và `Q4` `alpha = 8,8,9,12` tại
  `k=0..3`, tỉ số 1,31–1,75.
- **Ablation phụ.** Greedy theo bậc tăng dần rơi dưới cận trên
  402/32.768 đồ thị tại `k=1` (0 tại `k=0,2`) và dưới `alpha_k` trên
  1.078–1.748 đồ thị tuỳ `k`. `alpha_k ≤ (k+1)·alpha_0` luôn đúng
  census, đẳng thức chỉ 2.381/32.768 ca tại `k=1`, 11 ca tại `k=2`,
  1 ca tại `k=3`. Đồ thị ngẫu nhiên `G(12,p)`, `G(16,0.3)`: tỉ số
  trung bình 1,33–1,65, min mẫu 1,11.

## Cài đặt và chạy

Không cần cài đặt ngoài Python 3.10+ (thư viện chuẩn thuần).

```bash
python3 -m unittest discover -s tests   # 20 test
python3 -m benchmarks.bench             # 10 bảng census/họ/ablation, ~90 giây
```

## Cấu trúc

- `carowei/core.py` — đồ thị bitmask, `alpha_k` branch-and-bound +
  brute-force đối chiếu, cận Caro–Wei/Turan/Δ/ngây thơ exact, ba quy
  tắc thứ tự ngẫu nhiên (greedy khả thi, ngưỡng, ngưỡng + token giả),
  sửa tham lam, công thức đóng clique/`K_{a,b}`/đường/chu trình,
  census đồ thị có nhãn.
- `benchmarks/bench.py` — 10 bảng: census `n=6`, dạng đẳng thức theo
  thành phần, họ cấu trúc, quét `K_{a,b}`, thang `n`, quy tắc thứ tự
  ngẫu nhiên exact mọi hoán vị, ablation, quy nạp xóa lân cận, đồ thị
  ngẫu nhiên có seed,tăng lượng theo `k` + nỗ lực solver.
- `tests/test_carowei.py` — 20 test: solver khớp brute-force, công
  thức đóng, census không vi phạm, ví dụ đẳng thức, kỳ vọng exact của
  các quy tắc, phản ví dụ greedy.

## Giới hạn

Chỉ đọc abstract: chứng minh gốc, đặc trưng đẳng thức tổng quát và
quy ước đồ thị của tác giả chưa được đối chiếu. Census đầy đủ dừng ở
`n=6` có nhãn (2^15 đồ thị); `n` lớn hơn chỉ có họ cấu trúc và mẫu
ngẫu nhiên có seed. Phân loại đẳng thức tại `k=1` ngoài census (hợp
rời của `C4` và `K_{2,2,2}`?) là câu hỏi mở của lab, chưa khẳng định.

## Giấy phép

MIT — xem `LICENSE`.
