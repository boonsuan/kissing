#!/usr/bin/env python3
"""Verification script for the paper

    Improved kissing number in 19 dimensions

This script uses only the Python standard library. It verifies all of the
finite computations used in the paper and can regenerate the text files in
../data/.
"""

from __future__ import annotations

import argparse
import collections
from pathlib import Path
from typing import Iterable

N = 19
COHN_LI_BASE = 10668
PERMUTATION_ONELINE = [1, 9, 4, 8, 16, 3, 2, 19, 11, 17, 18, 5, 14, 6, 13, 7, 10, 15, 12]

PAPER_SUPPORTS = {
    "m1": {1, 8, 9, 12, 16, 17, 18, 19},
    "m2": {2, 10, 11, 14, 15, 17, 18},
    "m3": {3, 7, 9, 13, 15, 16, 17, 19},
    "m4": {4, 7, 8, 10, 12, 15, 16, 19},
    "m5": {5, 10, 12, 13, 15, 16, 17, 18},
    "m6": {6, 7, 8, 9, 10, 13, 16, 18},
    "s1": {1, 4, 7, 9},
    "s2": {1, 5, 6, 18},
    "s3": {1, 3, 12, 15},
    "s4": {1, 10, 13, 19},
    "s5": {3, 5, 7, 10},
    "r1": {1, 3, 5, 6, 7, 13, 14, 15, 18},
    "r2": {2, 4, 6, 7, 8, 13, 14, 16, 17, 18},
}

EXPECTED_D_WEIGHT_DISTRIBUTION = {
    0: 1,
    3: 1,
    4: 20,
    5: 120,
    6: 280,
    7: 308,
    8: 438,
    9: 880,
    10: 880,
    11: 438,
    12: 308,
    13: 280,
    14: 120,
    15: 20,
    16: 1,
    19: 1,
}

EXPECTED_DUAL_WEIGHT_DISTRIBUTION = {0: 1, 8: 78, 12: 48, 16: 1}

EXPECTED_LOW_WEIGHT_GROUPS = {
    "s1+M": [
        {2, 11, 14},
        {1, 4, 7, 9},
        {3, 6, 8, 19},
        {5, 12, 13, 16},
        {10, 15, 17, 18},
    ],
    "s2+M": [
        {1, 5, 6, 18},
        {3, 9, 13, 17},
        {4, 8, 10, 12},
        {7, 15, 16, 19},
    ],
    "s3+M": [
        {1, 3, 12, 15},
        {4, 5, 17, 19},
        {6, 9, 10, 16},
        {7, 8, 13, 18},
    ],
    "s4+M": [
        {1, 10, 13, 19},
        {3, 4, 16, 18},
        {5, 8, 9, 15},
        {6, 7, 12, 17},
    ],
    "s5+M": [
        {1, 8, 16, 17},
        {3, 5, 7, 10},
        {4, 6, 13, 15},
        {9, 12, 18, 19},
    ],
}


def support_to_int(support: Iterable[int]) -> int:
    x = 0
    for i in support:
        x |= 1 << (i - 1)
    return x


def int_to_support(x: int, n: int = N) -> list[int]:
    return [i + 1 for i in range(n) if (x >> i) & 1]


def support_str(x: int, n: int = N) -> str:
    return "{" + ", ".join(str(i) for i in int_to_support(x, n)) + "}"


def weight(x: int) -> int:
    return x.bit_count()


def permute_word(word: int, perm_zero_based: list[int]) -> int:
    out = 0
    for src, dst in enumerate(perm_zero_based):
        if (word >> src) & 1:
            out |= 1 << dst
    return out


def span_code(gens: list[int]) -> list[int]:
    out: list[int] = []
    m = len(gens)
    for mask in range(1 << m):
        x = 0
        for i, g in enumerate(gens):
            if (mask >> i) & 1:
                x ^= g
        out.append(x)
    return sorted(set(out))


def rref_gf2(vecs: list[int], n: int = N) -> tuple[list[list[int]], list[int]]:
    rows = [[(v >> c) & 1 for c in range(n)] for v in vecs if v]
    m = len(rows)
    r = 0
    pivot_cols: list[int] = []
    for c in range(n):
        pivot = None
        for i in range(r, m):
            if rows[i][c]:
                pivot = i
                break
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        for i in range(m):
            if i != r and rows[i][c]:
                for j in range(c, n):
                    rows[i][j] ^= rows[r][j]
        pivot_cols.append(c)
        r += 1
        if r == m:
            break
    return rows[:r], pivot_cols


def rank_gf2(vecs: list[int], n: int = N) -> int:
    _, pivot_cols = rref_gf2(vecs, n)
    return len(pivot_cols)


def nullspace_basis(vecs: list[int], n: int = N) -> list[int]:
    rref_rows, pivot_cols = rref_gf2(vecs, n)
    pivot_set = set(pivot_cols)
    free_cols = [c for c in range(n) if c not in pivot_set]
    basis: list[int] = []
    for free in free_cols:
        x = [0] * n
        x[free] = 1
        for row_index in range(len(pivot_cols) - 1, -1, -1):
            pivot = pivot_cols[row_index]
            row = rref_rows[row_index]
            total = 0
            for c in range(pivot + 1, n):
                total ^= row[c] & x[c]
            x[pivot] = total
        vec = 0
        for c, bit in enumerate(x):
            if bit:
                vec |= 1 << c
        basis.append(vec)
    return basis


def in_span(target: int, vecs: list[int], n: int = N) -> bool:
    return rank_gf2(vecs + [target], n) == rank_gf2(vecs, n)


def min_distance(code: Iterable[int]) -> int:
    words = sorted(set(code))
    best = N + 1
    for i in range(len(words)):
        for j in range(i):
            d = weight(words[i] ^ words[j])
            if 0 < d < best:
                best = d
    return 0 if len(words) <= 1 else best


def poly_to_int(exponents: Iterable[int]) -> int:
    out = 0
    for e in exponents:
        out |= 1 << e
    return out


def generate_cyclic_golay_23() -> list[int]:
    generator = poly_to_int([11, 9, 7, 6, 5, 1, 0])
    n, k = 23, 12
    words: list[int] = []
    for a in range(1 << k):
        prod = 0
        aa = a
        shift = 0
        while aa:
            if aa & 1:
                prod ^= generator << shift
            aa >>= 1
            shift += 1
        while prod.bit_length() - 1 >= n:
            j = prod.bit_length() - 1
            prod ^= 1 << j
            prod ^= 1 << (j - n)
        words.append(prod)
    return words


def extend_even_parity(words23: Iterable[int]) -> list[int]:
    out: list[int] = []
    for w in words23:
        out.append(w | ((weight(w) & 1) << 23))
    return out


def puncture(word: int, n: int, punctured_positions_zero_based: set[int]) -> int:
    out = 0
    j = 0
    for i in range(n):
        if i in punctured_positions_zero_based:
            continue
        if (word >> i) & 1:
            out |= 1 << j
        j += 1
    return out


def quotient_mask(x: int, reps: list[int], M_set: set[int]) -> int:
    for mask in range(1 << len(reps)):
        y = x
        for i, rep in enumerate(reps):
            if (mask >> i) & 1:
                y ^= rep
        if y in M_set:
            return mask
    raise ValueError("word is not in the span of M and the quotient representatives")


def format_distribution(distribution: dict[int, int]) -> list[str]:
    return [f"  weight {w:2d}: {distribution[w]}" for w in sorted(distribution)]


def build_data() -> dict[str, object]:
    paper = {name: support_to_int(support) for name, support in PAPER_SUPPORTS.items()}
    m = [paper[f"m{i}"] for i in range(1, 7)]
    s1, s2, s3, s4, s5 = [paper[f"s{i}"] for i in range(1, 6)]
    r1 = paper["r1"]
    r2 = paper["r2"]

    generators = m + [s1, s2, s3, s4, r1, r2]
    D = span_code(generators)
    assert len(D) == 4096
    assert rank_gf2(generators, N) == 12

    weight_distribution_D = collections.Counter(weight(x) for x in D)
    assert dict(weight_distribution_D) == EXPECTED_D_WEIGHT_DISTRIBUTION

    dual_basis = nullspace_basis(generators, N)
    dual = span_code(dual_basis)
    assert len(dual) == 128
    weight_distribution_dual = collections.Counter(weight(x) for x in dual)
    assert dict(weight_distribution_dual) == EXPECTED_DUAL_WEIGHT_DISTRIBUTION

    S = sorted(x for x in D if weight(x) in (3, 4))
    assert len(S) == 21

    K = span_code(S)
    assert len(K) == 1024
    assert rank_gf2(S, N) == 10

    M = span_code(m)
    assert len(M) == 64
    assert rank_gf2(m, N) == 6
    K_set = set(K)
    M_set = set(M)
    assert M_set <= K_set

    rep5 = s1 ^ s2 ^ s3 ^ s4
    assert in_span(rep5 ^ s5, m, N)

    for mask in range(1, 1 << 4):
        combo = 0
        for i, s in enumerate([s1, s2, s3, s4]):
            if (mask >> i) & 1:
                combo ^= s
        assert combo not in M_set

    actual_groups: dict[str, set[int]] = {}
    for label in ["s1+M", "s2+M", "s3+M", "s4+M", "s5+M"]:
        representative = paper[label.split("+")[0]]
        coset = {representative ^ x for x in M_set}
        actual_groups[label] = set(S) & coset
        expected = {support_to_int(support) for support in EXPECTED_LOW_WEIGHT_GROUPS[label]}
        assert actual_groups[label] == expected

    union_of_groups: set[int] = set().union(*actual_groups.values())
    assert union_of_groups == set(S)
    assert sum(len(group) for group in actual_groups.values()) == len(S)

    quotient_reps = [s1, s2, s3, s4]
    image_of_S = {quotient_mask(x, quotient_reps, M_set) for x in S}
    assert image_of_S == {1, 2, 4, 8, 15}

    assert r1 not in K_set and r2 not in K_set and (r1 ^ r2) not in K_set
    D_from_cosets = K_set | {x ^ r1 for x in K_set} | {x ^ r2 for x in K_set} | {x ^ r1 ^ r2 for x in K_set}
    assert D_from_cosets == set(D)

    G23 = generate_cyclic_golay_23()
    G24 = extend_even_parity(G23)
    D_standard = sorted({puncture(w, 24, {19, 20, 21, 22, 23}) for w in G24})
    assert len(D_standard) == 4096
    perm_zero_based = [x - 1 for x in PERMUTATION_ONELINE]
    assert {permute_word(x, perm_zero_based) for x in D} == set(D_standard)

    B = set()
    for rep in [s1, s2, s3, s4, s5]:
        B |= {rep ^ x for x in M_set}
    assert len(B) == 320
    assert min_distance(B) >= 5

    A = B | {x ^ r1 for x in B} | {x ^ r2 for x in B} | {x ^ r1 ^ r2 for x in B}
    assert len(A) == 1280
    assert min_distance(A) == 5

    return {
        "paper": paper,
        "m": m,
        "D": D,
        "dual": dual,
        "S": S,
        "K": K,
        "M": M,
        "B": sorted(B),
        "A": sorted(A),
        "weight_distribution_D": dict(weight_distribution_D),
        "weight_distribution_dual": dict(weight_distribution_dual),
        "actual_groups": actual_groups,
    }


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


def render_report(data: dict[str, object]) -> str:
    lines: list[str] = []
    lines.append('Verification summary for "Improved kissing number in 19 dimensions"')
    lines.append("=" * 72)
    lines.append("")
    lines.append("Main conclusion")
    lines.append("---------------")
    lines.append(f"The script verifies the code-theoretic construction used to prove k(19) >= {COHN_LI_BASE + 1280}.")
    lines.append("")
    lines.append("Checks passed")
    lines.append("-------------")
    lines.append(f"1. The displayed generators span a code D of size {len(data['D'])} and dimension 12.")
    lines.append("2. The weight distribution of D is:")
    lines.extend(format_distribution(data["weight_distribution_D"]))
    lines.append("3. The dual code has weight distribution:")
    lines.extend(format_distribution(data["weight_distribution_dual"]))
    lines.append(f"4. The set S of words of weight 3 or 4 has size {len(data['S'])}, and K = <S> has size {len(data['K'])}.")
    lines.append(f"5. The subspace M generated by m_1,...,m_6 has size {len(data['M'])}.")
    lines.append("6. The table of 21 weight-3/4 words in the paper is exactly correct.")
    lines.append("7. The relation s5 ≡ s1 + s2 + s3 + s4 (mod M) holds.")
    lines.append(f"8. The intermediate code B has size {len(data['B'])}.")
    lines.append(f"9. The final code A has size {len(data['A'])} and minimum distance 5.")
    lines.append("10. The explicit code is permutation equivalent to a standard 5-punctured extended binary Golay code.")
    lines.append("")
    lines.append("Coordinate permutation")
    lines.append("----------------------")
    lines.append("One-line notation from the paper's coordinates to the standard punctured-Golay model:")
    lines.append(str(PERMUTATION_ONELINE))
    lines.append("")
    lines.append("Arithmetic")
    lines.append("----------")
    lines.append(f"Cohn--Li base configuration: {COHN_LI_BASE}")
    lines.append(f"Additional codewords from A: {len(data['A'])}")
    lines.append(f"Resulting lower bound: {COHN_LI_BASE} + {len(data['A'])} = {COHN_LI_BASE + len(data['A'])}")
    lines.append("")
    lines.append("All checks passed.")
    return "\n".join(lines) + "\n"


def write_data_files(repo_root: Path, data: dict[str, object]) -> None:
    data_dir = repo_root / "data"
    paper = data["paper"]
    generators_text = ["Generators in support notation", "============================", ""]
    for name in ["m1", "m2", "m3", "m4", "m5", "m6", "s1", "s2", "s3", "s4", "s5", "r1", "r2"]:
        generators_text.append(f"{name} = {support_str(paper[name])}")
    write_text(data_dir / "generators_supports.txt", "\n".join(generators_text) + "\n")

    lines = [
        "Coordinate permutation from the paper's coordinates to a standard",
        "5-punctured extended binary Golay model",
        "==============================================",
        "",
        "One-line notation:",
        str(PERMUTATION_ONELINE),
        "",
        "Meaning: paper coordinate i is sent to standard coordinate perm[i].",
        "The standard model is obtained by puncturing coordinates 20, 21, 22, 23, 24",
        "of a standard cyclic extended binary Golay code of length 24.",
    ]
    write_text(data_dir / "coordinate_permutation.txt", "\n".join(lines) + "\n")

    low_weight_lines = ["Words of weight 3 or 4, grouped by M-coset", "========================================", ""]
    for label in ["s1+M", "s2+M", "s3+M", "s4+M", "s5+M"]:
        low_weight_lines.append(f"{label}:")
        for support in EXPECTED_LOW_WEIGHT_GROUPS[label]:
            low_weight_lines.append(f"  {support_str(support_to_int(support))}")
        low_weight_lines.append("")
    write_text(data_dir / "low_weight_words_by_coset.txt", "\n".join(low_weight_lines).rstrip() + "\n")

    s_reps = [paper["s1"], paper["s2"], paper["s3"], paper["s4"], paper["s5"]]
    r1 = paper["r1"]
    r2 = paper["r2"]
    M_words = sorted(data["M"])

    b_lines = ["Code B in support notation", "==========================", ""]
    b_index = 1
    for label, rep in zip(["s1+M", "s2+M", "s3+M", "s4+M", "s5+M"], s_reps):
        b_lines.append(f"{label}:")
        for word in sorted(rep ^ x for x in M_words):
            b_lines.append(f"  {b_index:3d}: {support_str(word)}")
            b_index += 1
        b_lines.append("")
    write_text(data_dir / "final_code_B_supports.txt", "\n".join(b_lines).rstrip() + "\n")

    a_lines = ["Code A in support notation", "==========================", ""]
    translates = [
        ("B", 0),
        ("B + r1", r1),
        ("B + r2", r2),
        ("B + r1 + r2", r1 ^ r2),
    ]
    a_index = 1
    for translate_label, translate in translates:
        a_lines.append(f"{translate_label}:")
        for label, rep in zip(["s1+M", "s2+M", "s3+M", "s4+M", "s5+M"], s_reps):
            a_lines.append(f"  {label}:")
            for word in sorted((rep ^ x ^ translate) for x in M_words):
                a_lines.append(f"    {a_index:4d}: {support_str(word)}")
                a_index += 1
        a_lines.append("")
    write_text(data_dir / "final_code_A_supports.txt", "\n".join(a_lines).rstrip() + "\n")

    write_text(data_dir / "verification_report.txt", render_report(data))


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify the finite computations in the 19-dimensional kissing-number paper.")
    parser.add_argument(
        "--write-data",
        action="store_true",
        help="regenerate the text files in the repository's data/ directory",
    )
    args = parser.parse_args()

    data = build_data()
    report = render_report(data)
    print(report, end="")

    if args.write_data:
        repo_root = Path(__file__).resolve().parents[1]
        write_data_files(repo_root, data)
        print(f"Wrote supplementary data files to {repo_root / 'data'}")


if __name__ == "__main__":
    main()
