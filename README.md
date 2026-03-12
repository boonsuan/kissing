# Improved kissing number in 19 dimensions — supplementary verification code and data

This repository accompanies the paper [*A new lower bound for the kissing number in 19 dimensions*](https://arxiv.org/abs/2603.10425).
Its purpose is to make the paper's finite computations and the final 11948-point
configuration easy to audit.

The main mathematical claim is that the kissing number in 19 dimensions satisfies $k(19) \ge 11948$.

The paper proves this by constructing an explicit nonlinear binary code of length 19,
size 1280, and minimum distance 5 inside a 5-punctured extended binary Golay code.
The repository contains both the code-theoretic verification and an explicit coordinate
file for the resulting kissing configuration.

## Quick start

Verify the code-theoretic part of the paper:

```bash
python3 code/verify_k19.py
```

Verify the explicit 11948-point coordinate file:

```bash
python3 code/verify_k19_arrangement.py
```

Both scripts use only the Python standard library.

To regenerate the supplementary text files in `data/`, run:

```bash
python3 code/verify_k19.py --write-data
python3 code/verify_k19_arrangement.py --write-data --write-report
```

## What `verify_k19.py` checks

The script verifies all of the finite assertions used in the paper.
In particular, it checks that:

1. the displayed vectors generate a binary code `D` of length 19, dimension 12, and size 4096;
2. the weight distribution of `D` is the one expected for a 5-punctured extended binary Golay code;
3. the dual code has weight distribution `1 + 78 z^8 + 48 z^12 + z^16`;
4. an explicit coordinate permutation sends `D` to a standard 5-punctured extended binary Golay code;
5. the set `S` of words of weight 3 or 4 has exactly 21 elements;
6. the subspaces `K = <S>` and `M = <m_1,\dots,m_6>` have dimensions 10 and 6 respectively;
7. the 21 low-weight words are grouped by `M`-cosets exactly as in Table 1 of the paper;
8. `s_5 \equiv s_1 + s_2 + s_3 + s_4 \pmod M`;
9. the intermediate code `B` has size 320;
10. the final code `A` has size 1280 and minimum distance exactly 5.

## What `verify_k19_arrangement.py` checks

The arrangement verifier parses `data/dimension19_11948.txt`, which is an explicit
coordinate file for the full 11948-point kissing configuration in 19 dimensions.
It then checks that:

1. the file has the claimed dimension, point count, and Euclidean inner product;
2. the 11948 points split into three families of sizes 684, 9984, and 1280;
3. the 9984 points come from all odd signings on 78 weight-8 supports;
4. those 78 supports form a constant-weight code of minimum distance 8;
5. the 1280 all-`±sqrt(8/19)` vectors form a binary code of minimum distance 5;
6. that 1280-word code is orthogonal mod 2 to the 78 weight-8 supports;
7. the recovered supports and 1280-word code agree exactly with the paper's construction;
8. from these checks, every inner product between distinct points is at most 4.

Thus the script certifies that the coordinate file really is a 11948-point kissing
configuration in `R^19`.

## Repository contents

- `code/verify_k19.py` — main verification script for the paper's finite computations.
- `code/verify_k19_arrangement.py` — generator and verifier for the explicit 11948-point coordinate file.
- `data/dimension19_11948.txt` — explicit coordinates for the 11948-point kissing configuration.
- `data/arrangement_verification_report.txt` — sample output of the arrangement verifier.
- `data/generators_supports.txt` — the generators from the paper in support notation.
- `data/low_weight_words_by_coset.txt` — the 21 words of weight 3 or 4, grouped by `M`-coset.
- `data/final_code_B_supports.txt` — the 320 codewords of the intermediate code `B`, grouped by construction.
- `data/final_code_A_supports.txt` — the 1280 codewords of the final code `A`, grouped by construction.
- `data/coordinate_permutation.txt` — a coordinate permutation sending the paper's code to a standard punctured-Golay model.
- `data/verification_report.txt` — sample output of `verify_k19.py`.

## Standard punctured-Golay model used here

The script `verify_k19.py` constructs a standard extended binary Golay code of length 24 by
extending a standard cyclic binary Golay code of length 23, and then punctures coordinates
20, 21, 22, 23, and 24. The explicit coordinate permutation in
`data/coordinate_permutation.txt` sends the paper's coordinates to this punctured-Golay model.
