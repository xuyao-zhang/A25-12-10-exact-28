# A(25,12,10) = 28

**An open problem in coding theory, settled: the exact value of A(25,12,10).**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24893067.svg)](https://doi.org/10.5281/zenodo.24893067)

A(25,12,10) is the largest possible number of binary words of length 25 and weight 10 whose
pairwise Hamming distance is at least 12. Its exact value was unknown: the standard reference,
[A. E. Brouwer's table of bounds for binary constant weight codes](https://aeb.win.tue.nl/codes/Andw.html),
listed the interval 28–36, with the upper bound 36 coming from the semidefinite programming
bound of Kim and Toan (IEEE Trans. Inform. Theory 59(11) (2013) 7337–7345).

This repository contains a proof that the upper bound is 28. Together with the known 28-word
code, this gives the exact value.

| | lower bound | upper bound |
|---|---|---|
| Brouwer's table (consulted 2026-12-06) | 28 | 36 |
| **This work** | 28 | **28** |

**Author:** Xuyao Zhang (张旭邀), ORCID [0009-0005-9421-6199](https://orcid.org/0009-0005-9421-6199)
**Published:** 2026-12-06, Zenodo, [doi:10.5281/zenodo.24893067](https://doi.org/10.5281/zenodo.24893067)
**Status:** computer-assisted proof, not yet peer reviewed. Independent checking is welcome; please open an issue.

## The proof in three steps

1. **A(25,12,10) ≤ 30, by hand.** Replace each codeword A by the vector x_A = 1_A − (2/5)·1.
   These vectors lie in a 24-dimensional space and have pairwise non-positive inner products
   |A∩B| − 4. Their Gram matrix splits into connected components; a singular component has a
   one-dimensional kernel spanned by a positive vector and must contain at least five
   codewords. With M codewords and k singular components, M − k ≤ 24 and 5k ≤ M, so M ≤ 30.
   No computation is needed, and this step alone improves the previous bound 36.
2. **30 is impossible.** A 30-word code would consist of six five-word components. There are
   13 types of such components, and a small exact computation on the diagonals of the six
   orthogonal projections excludes every combination.
3. **29 is impossible.** A 29-word code has exactly five singular components. After the
   small cases are excluded, the remaining ones are settled by an exhaustive finite
   computation over 28,431,871 weighted graphs on eight vertices. The scan and the final
   ninth-word test are each carried out by two separately written programs, which share the
   mathematical reduction.

The full proof is in [`proof_en.html`](proof_en.html) (English) and
[`proof_zh.html`](proof_zh.html) (Chinese original).

## Verify it yourself

```
python verify_exact.py
```

Requirements: Python 3.10+, NumPy, and a C++20 compiler (g++, clang++ or MSVC). The replay
recomputes everything in about one minute, compares its result lists with `evidence/`, and
ends with

```
VERIFIED: A(25,12,10) = 28
```

Tested on Windows 11 with MSVC; a complete run on Linux or macOS has not yet been made by the
author. See [`README.txt`](README.txt) for the file list, credits and details.

## Contents

The files in this repository are identical to the archive published on Zenodo
(`sha256sum -c SHA256SUMS.txt` checks them); only this `README.md`, `.gitattributes` and
`.gitignore` were added.

## How to cite

Xuyao Zhang, *A(25,12,10) = 28: the exact size of an optimal binary constant-weight code of
length 25, weight 10 and minimum distance 12*, Zenodo, 2026.
https://doi.org/10.5281/zenodo.24893067

## Licence and acknowledgement

The proof texts, programs, logs and result lists are released under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two files in `data/` are
third-party material and are not covered by this licence; see [`README.txt`](README.txt).

AI language models were used in developing the proof, in writing the programs, and in
preparing and translating the texts. The author takes full responsibility for the content.

---

## 中文简介

A(25,12,10) 指长度 25、重量 10、两两汉明距离至少 12 的二元码字最多能有多少个。它的精确值此前未知：
Brouwer 的常重码界表给出的区间是 28–36，上界 36 来自 Kim 与 Toan 2013 年的半定规划界。
本仓库给出上界 28 的证明，结合已知的 28 码字构造，得到精确值 **A(25,12,10) = 28**。

证明为计算机辅助证明，尚未经同行评审；全部源码、数据与运行日志都在仓库内，运行
`python verify_exact.py` 约一分钟即可完整复现。欢迎独立核查，发现问题请提 issue。
