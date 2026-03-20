# A new lower bound for the kissing number in 19 dimensions

This repository is a small, self-contained verification package for the dimension-19 result

\[
k(19) \ge 11948
\]

proven in https://arxiv.org/abs/2603.10425.

The most important file here is:

- `data/dimension19_11948.txt`

and the most important script is:

- `scripts/verify_configuration.py`

That script performs an **exact** check of the full 11948-point configuration in `data/dimension19_11948.txt`. It does **not** rely on the paper's construction. If that script passes, then the file itself is a valid 11948-point kissing configuration in `\mathbb{R}^{19}`, and therefore the lower bound `k(19) >= 11948` is proved, even if some part of the paper were misstated.

## What is in this repository?

```text
kissing19-verification/
├── README.md
├── data/
│   ├── SHA256SUMS.txt
│   ├── dimension19_11948.txt
│   └── paper_construction.json
└── scripts/
    ├── common.py
    ├── run_all.py
    ├── verify_configuration.py
    └── verify_paper_claims.py
```

### `data/dimension19_11948.txt`
The full 11948-point configuration file, copied byte-for-byte from the supplied data.

### `data/paper_construction.json`
A machine-readable transcription of the small explicit combinatorial data from the paper: the supports of the vectors `m_i`, `s_i`, `r_i`, and the `12 x 5` extension matrix `P` used to identify the ambient 19-bit code with a 5-punctured extended binary Golay code.

### `scripts/verify_configuration.py`
This is the key independent checker. It proves directly from the data file that the configuration is valid.

### `scripts/verify_paper_claims.py`
This checks the paper's finite calculations from `paper_construction.json` and also verifies that the last 1280 vectors in `data/dimension19_11948.txt` are exactly the vectors `v(c)` coming from the reconstructed code `A` in the paper.

### `scripts/run_all.py`
Runs both verification scripts in sequence.

## Quick start

From the repository root, run:

```bash
python scripts/run_all.py
```

or, if you only want the one script that proves the theorem directly from the configuration file,

```bash
python scripts/verify_configuration.py
```

No third-party Python packages are required.

## Why the exact checker is exact

The data file contains three families of vectors:

1. **684 root vectors** with two nonzero entries, each equal to `±2`.
2. **9984 integer odd-sign vectors** with eight nonzero entries, each equal to `±1`.
3. **1280 added vectors** whose coordinates are all `±sqrt(8/19)`.

The script `verify_configuration.py` never uses floating-point arithmetic.

### Norms

- Each root vector has squared norm `2 * 2^2 = 8`.
- Each odd-sign vector has squared norm `8 * 1^2 = 8`.
- Each added vector has squared norm
  \[
    19 \cdot \frac{8}{19} = 8.
  \]

### Pairwise inner products

For the kissing condition, once all vectors have squared norm `8`, it is enough to check that every pair of distinct vectors has inner product at most `4`.

The script checks this exactly as follows.

#### Integer/integer pairs
These inner products are ordinary integers. The script computes them exactly using signed bitmasks.

#### Integer/added pairs
Every mixed inner product has the form
\[
  k\sqrt{\frac{8}{19}}
\]
for some integer `k`.

So instead of approximating `sqrt(8/19)`, the script checks the equivalent exact inequality
\[
  k\sqrt{\frac{8}{19}} \le 4
  \iff
  k^2 \le 38.
\]

#### Added/added pairs
If two added vectors differ in `d` coordinates, then their inner product is exactly
\[
  (19-2d)\cdot \frac{8}{19}.
\]
So the script checks the exact Hamming-distance condition `d >= 5`, which is equivalent to the inner-product bound `<= 4`.

## What `verify_configuration.py` reports

The script reports, among other things:

- the SHA-256 hash of `data/dimension19_11948.txt`
- the family split `684 + 9984 + 1280 = 11948`
- exact norm verification
- the maximum integer/integer inner products
- the maximum mixed coefficient `k` in `k sqrt(8/19)`
- the minimum Hamming distance among the 1280 added sign patterns

On a typical machine it should finish quickly. In the development container used to prepare this bundle, it runs in only a few seconds.

## What `verify_paper_claims.py` checks

This script is secondary to the main exact checker, but it is useful for readers who want to follow the paper itself.

It verifies that the construction data in `paper_construction.json` imply the following.

- The ambient 19-bit code `D` has size `4096`.
- Its 24-bit extension has weight distribution
  \[
    1 + 759x^8 + 2576x^{12} + 759x^{16} + x^{24},
  \]
  i.e. the extended binary Golay weight distribution.
- There are exactly 21 words of weight 3 or 4.
- The quotient graph `K/M` has strongly regular parameters `(16,5,0,2)`, i.e. it is the Clebsch graph.
- The final set `A` has size `1280` and minimum distance `5`.
- The last 1280 vectors in `data/dimension19_11948.txt` agree exactly with the reconstructed set `A`.

So `verify_paper_claims.py` is the bridge from the paper's explicit small data to the final 1280 added vectors in the file.

## Checksums

The SHA-256 checksums are stored in `data/SHA256SUMS.txt`.

For the main configuration file, the checksum is:

```text
c2ea852ba1afe388c2151f80f64c48ecb8d3e6fc97025e45ea0ebc6fff557615  data/dimension19_11948.txt
```

## Bottom line

If you only want the shortest path to confidence in the theorem, run:

```bash
python scripts/verify_configuration.py
```

If that script succeeds, then the included file `data/dimension19_11948.txt` is an exact valid kissing configuration with 11948 points in dimension 19, and the lower bound

\[
  k(19) \ge 11948
\]

follows immediately.
