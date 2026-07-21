#!/usr/bin/env python3
"""Phase 1 数値検証: Terras全単射・パリティ一様性・mod3挙動・基礎統計"""
import sys
from collections import Counter

def T(n):
    return n // 2 if n % 2 == 0 else (3 * n + 1) // 2

out = []
def log(s=""):
    out.append(s)
    print(s)

log("=" * 78)
log(" Phase 1 数値検証結果ログ (verify_phase1.py)")
log("=" * 78)

# (V1) Terras全単射: n mod 2^k -> parity vector が全単射か
log("\n[V1] 定理B検証: n mod 2^k ↦ パリティ列 v(n) の全単射性 (k=1..16)")
ok_all = True
for k in range(1, 17):
    seen = {}
    bij = True
    for r in range(2 ** k):
        n = r if r > 0 else 2 ** k  # n>=1 の代表元
        v = []
        m = n
        for _ in range(k):
            v.append(m % 2)
            m = T(m)
        v = tuple(v)
        if v in seen:
            bij = False
            break
        seen[v] = r
    ok_all &= bij
    log(f"  k={k:2d}: 2^k={2**k:6d} 剰余類 -> パリティ列 単射(=全単射): {bij}")
log(f"  [V1 結論] 定理B (Terras全単射) k<=16 で完全検証: {'PASS' if ok_all else 'FAIL'}")

# (V2) パリティ列の一様性: 大きなnサンプルで k=20 のパリティ列の第iビット頻度
log("\n[V2] 系B'検証: パリティビットの一様性 (n=1..2^20 全数, k=20)")
k = 20
N = 2 ** 20
ones = [0] * k
for n in range(1, N + 1):
    m = n
    for i in range(k):
        if m % 2:
            ones[i] += 1
        m = T(m)
freq = [c / N for c in ones]
log(f"  各ステップの奇数頻度 (理論値 0.5):")
log("  " + " ".join(f"{f:.4f}" for f in freq))
dev = max(abs(f - 0.5) for f in freq)
log(f"  最大偏差 = {dev:.6f}  (N=2^20 全数なら位置i<20で偏差は境界効果のみ)")

# (V3) mod 3 挙動: 3n+1 適用後は二度と 3 の倍数にならない
log("\n[V3] 観察3検証: 一度奇数ステップを踏むと軌道は 3 の倍数に戻らない")
viol = 0
for n in range(1, 100001):
    m = n
    hit_odd = False
    for _ in range(500):
        if m == 1:
            break
        if m % 2 == 1:
            hit_odd = True
        m = T(m)
        if hit_odd and m % 3 == 0:
            viol += 1
            break
log(f"  n=1..100000 で違反件数: {viol}  ({'PASS' if viol==0 else 'FAIL'})")

# (V4) 定理A + mod16 篩
log("\n[V4] 定理A検証: 奇数 n≡1 (mod 4), n>1 ⇒ Syr(n) < n")
def syr(n):
    m = 3 * n + 1
    while m % 2 == 0:
        m //= 2
    return m
violA = sum(1 for n in range(5, 200001, 4) if syr(n) >= n)
log(f"  n≡1 (mod 4), 5<=n<=200001 で Syr(n)>=n の件数: {violA} ({'PASS' if violA==0 else 'FAIL'})")

log("\n[V4b] mod 16 篩: 各奇剰余類で「元より小さくなるまでのTステップ数」が有界か")
for r in [1, 3, 5, 7, 9, 11, 13, 15]:
    # 剰余類 r mod 16 のサンプルで σ(n) の最大値を観測
    maxsig = 0
    unbounded = False
    for n in range(r, 300000, 16):
        if n <= 1:
            continue
        m, s = n, 0
        while m >= n and s < 1000:
            m = T(m)
            s += 1
        if s >= 1000:
            unbounded = True
        maxsig = max(maxsig, s)
    tag = "一様有界(小さい定数)" if maxsig <= 5 else "非有界的(nに依存)"
    log(f"  r={r:2d} (mod 16): 観測最大 stopping time = {maxsig:4d}  -> {tag}")

# (V5) 基礎統計 n<=10^7
log("\n[V5] 基礎統計: n <= 10^7 全数の停止確認 (メモ化付き高速版)")
LIMIT = 10 ** 7
# total stopping time (T-steps) をメモ化
tst = [0] * (LIMIT + 1)  # 0 は未計算, tst[1]=0
tst[1] = 0
max_excursion = (0, 0)
max_time = (0, 0)
for n in range(2, LIMIT + 1):
    m = n
    steps = 0
    peak = n
    chain = []
    while m != 1 and (m > LIMIT or tst[m] == 0) or m == n and steps == 0:
        if m <= LIMIT and tst[m] != 0 and m != n:
            break
        chain.append(m)
        m = T(m)
        steps += 1
        if m > peak:
            peak = m
        if steps > 100000:
            log(f"  !!! n={n} が 100000 ステップで停止せず (発散候補)")
            sys.exit(1)
    total = steps + (tst[m] if m <= LIMIT else 0)
    # チェーンにメモを書き戻し(LIMIT以下のみ)
    back = total
    for c in chain:
        if c <= LIMIT:
            tst[c] = back
        back -= 1
    if total > max_time[1]:
        max_time = (n, total)
    if peak > max_excursion[1]:
        max_excursion = (n, peak)
log(f"  全 n <= 10^7 が 1 に到達: PASS")
log(f"  最長 total stopping time (T-steps): n={max_time[0]}, {max_time[1]} ステップ")
log(f"  最大到達値: n={max_excursion[0]} が peak={max_excursion[1]} に到達")
log(f"  (peak/n^2 = {max_excursion[1]/max_excursion[0]**2:.4f} — 到達高度はほぼ n^2 オーダーに留まる)")

with open("/home/user/webapp/collatz/verification_results_phase1.txt", "w") as fp:
    fp.write("\n".join(out) + "\n")
log("\n[保存] verification_results_phase1.txt に出力完了")
