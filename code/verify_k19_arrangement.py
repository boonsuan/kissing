#!/usr/bin/env python3
"""Generate and verify the explicit 11948-point kissing configuration in R^19.

The point file format matches the style of Henry Cohn's kissing-number data
files: a header giving the dimension, number of points, and inner-product
coefficients, followed by one point per line.

This script has two main uses.

1.  `python3 code/verify_k19_arrangement.py`
    Parse `data/dimension19_11948.txt` and verify that it is a valid 11948-point
    kissing configuration in 19 dimensions.

2.  `python3 code/verify_k19_arrangement.py --write-data`
    Regenerate `data/dimension19_11948.txt` directly from the code-theoretic
    construction in the paper, then verify it.

The verification is geometric in the sense relevant here: it proves that every
pair of distinct points has inner product at most 4, while every point has
squared norm 8. Instead of checking all ~71 million pairs directly, it recovers
from the coordinates the three families of points used in the construction and
checks the combinatorial properties that imply the inner-product bound.
"""

from __future__ import annotations

import argparse
import collections
import itertools
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Iterable

# ---------------------------------------------------------------------------
# Paper-side code data (copied from verify_k19.py so this script is standalone)
# ---------------------------------------------------------------------------

N = 19
ARRANGEMENT_SIZE = 11948
ALPHA_STR = "sqrt(8/19)"
COEFFS = [Fraction(1) for _ in range(N)]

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


# ---------------------------------------------------------------------------
# Basic GF(2) helpers
# ---------------------------------------------------------------------------


def support_to_int(support: Iterable[int]) -> int:
    x = 0
    for i in support:
        x |= 1 << (i - 1)
    return x


def int_to_support(x: int, n: int = N) -> list[int]:
    return [i + 1 for i in range(n) if (x >> i) & 1]


def weight(x: int) -> int:
    return x.bit_count()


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


def min_distance(code: Iterable[int]) -> int:
    words = sorted(set(code))
    best = N + 1
    for i in range(len(words)):
        wi = words[i]
        for j in range(i):
            d = weight(wi ^ words[j])
            if 0 < d < best:
                best = d
    return 0 if len(words) <= 1 else best


# ---------------------------------------------------------------------------
# Reconstruct the code-theoretic objects from the paper
# ---------------------------------------------------------------------------


def build_paper_codes() -> tuple[list[int], list[int]]:
    """Return (C_supports, A_words).

    Here C_supports is the 78-word weight-8 code used for the odd-sign part of
    the arrangement, and A_words is the 1280-word code furnishing the extra
    deep-hole vectors.
    """

    paper = {name: support_to_int(support) for name, support in PAPER_SUPPORTS.items()}
    m = [paper[f"m{i}"] for i in range(1, 7)]
    s1, s2, s3, s4, s5 = [paper[f"s{i}"] for i in range(1, 6)]
    r1 = paper["r1"]
    r2 = paper["r2"]

    generators = m + [s1, s2, s3, s4, r1, r2]
    D = span_code(generators)
    dual_basis = nullspace_basis(generators, N)
    dual = span_code(dual_basis)

    C_supports = sorted(x for x in dual if weight(x) == 8)
    if len(C_supports) != 78:
        raise ValueError(f"Expected 78 weight-8 words in D^perp, found {len(C_supports)}")

    M = span_code(m)
    B = set()
    for rep in [s1, s2, s3, s4, s5]:
        B |= {rep ^ x for x in M}
    A = sorted(B | {x ^ r1 for x in B} | {x ^ r2 for x in B} | {x ^ r1 ^ r2 for x in B})

    if len(A) != 1280:
        raise ValueError(f"Expected |A| = 1280, found {len(A)}")
    if min_distance(A) != 5:
        raise ValueError("Expected the paper code A to have minimum distance 5")

    return C_supports, A


# ---------------------------------------------------------------------------
# Point generation
# ---------------------------------------------------------------------------


def point_line_from_entries(entries: list[str]) -> str:
    return ",".join(entries)



def generate_type1_lines() -> list[str]:
    lines: list[str] = []
    for i in range(N):
        for j in range(i + 1, N):
            for si in (-2, 2):
                for sj in (-2, 2):
                    entries = ["0"] * N
                    entries[i] = str(si)
                    entries[j] = str(sj)
                    lines.append(point_line_from_entries(entries))
    return lines



def generate_type2_lines(C_supports: list[int]) -> list[str]:
    lines: list[str] = []
    for support_word in C_supports:
        support = int_to_support(support_word, N)
        for mask in range(1 << 8):
            if mask.bit_count() % 2 == 0:
                continue
            entries = ["0"] * N
            for pos, coord in enumerate(support):
                entries[coord - 1] = "-1" if ((mask >> pos) & 1) else "1"
            lines.append(point_line_from_entries(entries))
    return lines



def generate_type3_lines(A_words: list[int]) -> list[str]:
    lines: list[str] = []
    for word in A_words:
        entries = [f"-{ALPHA_STR}" if ((word >> i) & 1) else ALPHA_STR for i in range(N)]
        lines.append(point_line_from_entries(entries))
    return lines



def generate_arrangement_lines() -> list[str]:
    C_supports, A_words = build_paper_codes()
    lines = generate_type1_lines() + generate_type2_lines(C_supports) + generate_type3_lines(A_words)
    if len(lines) != ARRANGEMENT_SIZE:
        raise ValueError(f"Expected {ARRANGEMENT_SIZE} point lines, found {len(lines)}")
    if len(set(lines)) != ARRANGEMENT_SIZE:
        raise ValueError("Generated point set contains duplicates")
    return lines



def render_arrangement_file() -> str:
    lines = [
        f"Dimension: {N}",
        f"Number of points: {ARRANGEMENT_SIZE}",
        "Inner product coefficients: " + ",".join("1" for _ in range(N)),
        "Points:",
    ]
    lines.extend(generate_arrangement_lines())
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# Parsing and classification
# ---------------------------------------------------------------------------


ROOT_TOKEN = ALPHA_STR
NEG_ROOT_TOKEN = f"-{ALPHA_STR}"
VALID_TOKENS = {"0", "1", "-1", "2", "-2", ROOT_TOKEN, NEG_ROOT_TOKEN}


@dataclass(frozen=True)
class Type1Point:
    support_mask: int
    neg_mask: int


@dataclass(frozen=True)
class Type2Point:
    support_mask: int
    neg_mask: int


@dataclass(frozen=True)
class Type3Point:
    neg_mask: int


@dataclass
class ParsedArrangement:
    dimension: int
    number_of_points: int
    coeffs: list[Fraction]
    raw_lines: list[str]
    type1: list[Type1Point]
    type2: list[Type2Point]
    type3: list[Type3Point]



def parse_rational_token(token: str) -> Fraction:
    token = token.strip()
    if "/" in token:
        num, den = token.split("/")
        return Fraction(int(num), int(den))
    return Fraction(int(token), 1)



def parse_data_file(path: Path) -> ParsedArrangement:
    text = path.read_text(encoding="utf-8")
    lines = [line.rstrip("\n") for line in text.splitlines() if line.strip() != ""]
    if len(lines) < 4:
        raise ValueError("File is too short")
    if not lines[0].startswith("Dimension: "):
        raise ValueError("Missing 'Dimension:' header")
    if not lines[1].startswith("Number of points: "):
        raise ValueError("Missing 'Number of points:' header")
    if not lines[2].startswith("Inner product coefficients: "):
        raise ValueError("Missing 'Inner product coefficients:' header")
    if lines[3] != "Points:":
        raise ValueError("Missing 'Points:' line")

    dimension = int(lines[0].split(":", 1)[1].strip())
    number_of_points = int(lines[1].split(":", 1)[1].strip())
    coeff_tokens = [tok.strip() for tok in lines[2].split(":", 1)[1].split(",")]
    coeffs = [parse_rational_token(tok) for tok in coeff_tokens]
    point_lines = lines[4:]

    if len(point_lines) != number_of_points:
        raise ValueError(
            f"Header says {number_of_points} points, but file contains {len(point_lines)} point lines"
        )
    if len(coeffs) != dimension:
        raise ValueError(f"Expected {dimension} inner-product coefficients, found {len(coeffs)}")

    raw_seen: set[str] = set()
    type1: list[Type1Point] = []
    type2: list[Type2Point] = []
    type3: list[Type3Point] = []

    for line in point_lines:
        if line in raw_seen:
            raise ValueError(f"Duplicate point line: {line}")
        raw_seen.add(line)
        tokens = [tok.strip() for tok in line.split(",")]
        if len(tokens) != dimension:
            raise ValueError(f"Point line has {len(tokens)} coordinates instead of {dimension}: {line}")
        bad = [tok for tok in tokens if tok not in VALID_TOKENS]
        if bad:
            raise ValueError(f"Unsupported coordinate tokens {bad} in line: {line}")

        values: list[str] = tokens
        abs_values = [v[1:] if v.startswith("-") else v for v in values]

        # Type 1: exactly two coordinates equal to ±2, the rest 0.
        if set(abs_values) <= {"0", "2"} and abs_values.count("2") == 2:
            support_mask = 0
            neg_mask = 0
            for i, tok in enumerate(values):
                if tok in {"2", "-2"}:
                    support_mask |= 1 << i
                    if tok == "-2":
                        neg_mask |= 1 << i
            type1.append(Type1Point(support_mask=support_mask, neg_mask=neg_mask))
            continue

        # Type 2: exactly eight coordinates equal to ±1, the rest 0.
        if set(abs_values) <= {"0", "1"} and abs_values.count("1") == 8:
            support_mask = 0
            neg_mask = 0
            for i, tok in enumerate(values):
                if tok in {"1", "-1"}:
                    support_mask |= 1 << i
                    if tok == "-1":
                        neg_mask |= 1 << i
            type2.append(Type2Point(support_mask=support_mask, neg_mask=neg_mask))
            continue

        # Type 3: all coordinates equal to ±sqrt(8/19).
        if all(tok in {ROOT_TOKEN, NEG_ROOT_TOKEN} for tok in values):
            neg_mask = 0
            for i, tok in enumerate(values):
                if tok == NEG_ROOT_TOKEN:
                    neg_mask |= 1 << i
            type3.append(Type3Point(neg_mask=neg_mask))
            continue

        raise ValueError(f"Unrecognized point type: {line}")

    return ParsedArrangement(
        dimension=dimension,
        number_of_points=number_of_points,
        coeffs=coeffs,
        raw_lines=point_lines,
        type1=type1,
        type2=type2,
        type3=type3,
    )


# ---------------------------------------------------------------------------
# Verification helpers
# ---------------------------------------------------------------------------


def projected_mask(full_mask: int, support_positions_zero_based: list[int]) -> int:
    out = 0
    for j, pos in enumerate(support_positions_zero_based):
        if (full_mask >> pos) & 1:
            out |= 1 << j
    return out



def format_support_mask(mask: int) -> str:
    support = int_to_support(mask, N)
    return "{" + ", ".join(str(x) for x in support) + "}"



def verify_parsed_arrangement(parsed: ParsedArrangement) -> str:
    lines: list[str] = []

    # Header checks.
    if parsed.dimension != N:
        raise ValueError(f"Expected dimension {N}, found {parsed.dimension}")
    if parsed.number_of_points != ARRANGEMENT_SIZE:
        raise ValueError(f"Expected {ARRANGEMENT_SIZE} points, found {parsed.number_of_points}")
    if parsed.coeffs != COEFFS:
        raise ValueError(f"Expected Euclidean coefficients all equal to 1, found {parsed.coeffs}")

    if len(parsed.type1) != 684:
        raise ValueError(f"Expected 684 type-1 points, found {len(parsed.type1)}")
    if len(parsed.type2) != 9984:
        raise ValueError(f"Expected 9984 type-2 points, found {len(parsed.type2)}")
    if len(parsed.type3) != 1280:
        raise ValueError(f"Expected 1280 type-3 points, found {len(parsed.type3)}")

    lines.append("Parsed file successfully.")
    lines.append(f"Dimension: {parsed.dimension}")
    lines.append(f"Number of points: {parsed.number_of_points}")
    lines.append("Inner product coefficients: standard Euclidean (all 1)")
    lines.append("")
    lines.append("Point-type counts")
    lines.append("-----------------")
    lines.append(f"Type 1 (permutations of (±2, ±2, 0^17)): {len(parsed.type1)}")
    lines.append(f"Type 2 (odd signings on 78 weight-8 supports): {len(parsed.type2)}")
    lines.append(f"Type 3 (all-±sqrt(8/19) vectors): {len(parsed.type3)}")
    lines.append("")

    # Type 1 structure: for each support pair there are exactly four sign patterns.
    type1_by_support: dict[int, set[int]] = collections.defaultdict(set)
    for p in parsed.type1:
        if weight(p.support_mask) != 2:
            raise ValueError(f"A type-1 point does not have support size 2: {p}")
        type1_by_support[p.support_mask].add(p.neg_mask)
    if len(type1_by_support) != 171:
        raise ValueError(f"Expected 171 type-1 supports, found {len(type1_by_support)}")
    for support_mask, neg_masks in type1_by_support.items():
        if len(neg_masks) != 4:
            raise ValueError(
                f"Type-1 support {format_support_mask(support_mask)} has {len(neg_masks)} sign patterns, expected 4"
            )
    lines.append("Type 1 check: every 2-subset of coordinates appears with all four sign patterns.")

    # Type 2 structure.
    type2_by_support: dict[int, list[int]] = collections.defaultdict(list)
    for p in parsed.type2:
        if weight(p.support_mask) != 8:
            raise ValueError(f"A type-2 point does not have support size 8: {p}")
        if p.neg_mask & ~p.support_mask:
            raise ValueError("A type-2 point has a negative entry outside its support")
        if weight(p.neg_mask) % 2 != 1:
            raise ValueError("A type-2 point does not have an odd number of negative signs")
        type2_by_support[p.support_mask].append(p.neg_mask)

    if len(type2_by_support) != 78:
        raise ValueError(f"Expected 78 type-2 supports, found {len(type2_by_support)}")

    support_words = sorted(type2_by_support)
    for support_mask, neg_masks in type2_by_support.items():
        if len(neg_masks) != 128:
            raise ValueError(
                f"Support {format_support_mask(support_mask)} has {len(neg_masks)} odd signings, expected 128"
            )
        support_positions_zero_based = [i for i in range(N) if (support_mask >> i) & 1]
        projected = {projected_mask(m, support_positions_zero_based) for m in neg_masks}
        all_odd = {mask for mask in range(1 << 8) if mask.bit_count() % 2 == 1}
        if projected != all_odd:
            raise ValueError(
                f"Support {format_support_mask(support_mask)} does not contain exactly all 128 odd sign patterns"
            )

    min_support_distance = 100
    max_support_intersection = -1
    for i, a in enumerate(support_words):
        for b in support_words[:i]:
            inter = weight(a & b)
            dist = weight(a ^ b)
            if dist < min_support_distance:
                min_support_distance = dist
            if inter > max_support_intersection:
                max_support_intersection = inter
    if min_support_distance < 8:
        raise ValueError(f"The support code has minimum distance {min_support_distance}, expected at least 8")
    if max_support_intersection > 4:
        raise ValueError(f"Two weight-8 supports intersect in {max_support_intersection} coordinates, expected at most 4")

    lines.append(
        "Type 2 check: there are 78 supports of weight 8, each with all 128 odd sign patterns,"
    )
    lines.append(
        f"and the support code has minimum distance {min_support_distance} (equivalently, intersections of size at most {max_support_intersection})."
    )

    # Type 3 structure.
    sign_words = sorted({p.neg_mask for p in parsed.type3})
    if len(sign_words) != 1280:
        raise ValueError(f"Expected 1280 distinct type-3 sign words, found {len(sign_words)}")
    min_sign_distance = min_distance(sign_words)
    if min_sign_distance < 5:
        raise ValueError(f"Type-3 sign code has minimum distance {min_sign_distance}, expected at least 5")
    lines.append(f"Type 3 check: the sign code has size 1280 and minimum distance {min_sign_distance}.")

    # Orthogonality between the type-3 sign code and every type-2 support.
    for a in sign_words:
        for c in support_words:
            if weight(a & c) % 2 != 0:
                raise ValueError(
                    "A type-3 sign word is not orthogonal mod 2 to one of the 78 weight-8 supports"
                )
    lines.append("Orthogonality check: every type-3 sign word is orthogonal mod 2 to every type-2 support.")
    lines.append("")

    # Compare with the paper's construction.
    expected_C_supports, expected_A_words = build_paper_codes()
    if support_words != expected_C_supports:
        raise ValueError("The recovered 78 supports do not match the 78 weight-8 words from the paper's dual code")
    if sign_words != expected_A_words:
        raise ValueError("The recovered 1280 type-3 sign words do not match the 1280-word code A from the paper")
    expected_lines = generate_arrangement_lines()
    if set(parsed.raw_lines) != set(expected_lines):
        raise ValueError("The point set does not match the one generated from the paper's construction")
    if parsed.raw_lines == expected_lines:
        lines.append("Provenance check: the file matches the canonical point list generated from the paper's construction.")
    else:
        lines.append("Provenance check: the file has exactly the point set generated from the paper's construction.")
        lines.append("Its ordering differs from the canonical one, but that does not affect validity.")
    lines.append("")

    # Consequences for inner products.
    lines.append("Consequences for inner products")
    lines.append("-------------------------------")
    lines.append("All points have squared norm 8:")
    lines.append("  • Type 1: 2^2 + 2^2 = 8")
    lines.append("  • Type 2: eight coordinates equal to ±1")
    lines.append("  • Type 3: 19 · (8/19) = 8")
    lines.append("")
    lines.append("For distinct points, the inner products are bounded as follows.")
    lines.append("  • Type 1 vs. Type 1: at most 4.")
    lines.append("  • Type 1 vs. Type 2: at most 4.")
    lines.append("  • Type 1 vs. Type 3: at most 4·sqrt(8/19) < 4.")
    lines.append("  • Type 2 vs. Type 2: at most 4.")
    lines.append("    - same support: two odd signings differ in at least two coordinates;")
    lines.append("    - different supports: the supports intersect in at most four coordinates.")
    lines.append("  • Type 2 vs. Type 3: at most 6·sqrt(8/19) < 4.")
    lines.append("    Orthogonality forces the type-3 signs to be even on the support, while type-2 signs are odd,")
    lines.append("    so there is at least one sign mismatch on the eight nonzero coordinates.")
    lines.append("  • Type 3 vs. Type 3: if d is the Hamming distance between the corresponding 19-bit words, then")
    lines.append("      <u,v> = (8/19)(19 - 2d) ≤ (8/19)(19 - 10) = 72/19 < 4,")
    lines.append("    because the minimum distance is 5.")
    lines.append("")
    lines.append("Therefore every inner product between distinct points is at most 4.")
    lines.append("Hence the file describes a 11948-point kissing configuration in R^19.")

    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")



def default_data_path() -> Path:
    return Path(__file__).resolve().parents[1] / "data" / "dimension19_11948.txt"



def default_report_path() -> Path:
    return Path(__file__).resolve().parents[1] / "data" / "arrangement_verification_report.txt"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate or verify the explicit 11948-point 19-dimensional kissing configuration.")
    parser.add_argument(
        "--data-file",
        type=Path,
        default=default_data_path(),
        help="path to the arrangement data file (default: data/dimension19_11948.txt)",
    )
    parser.add_argument(
        "--write-data",
        action="store_true",
        help="regenerate the arrangement data file from the paper's construction before verifying",
    )
    parser.add_argument(
        "--write-report",
        action="store_true",
        help="write the verification report to data/arrangement_verification_report.txt",
    )
    args = parser.parse_args()

    if args.write_data:
        write_text(args.data_file, render_arrangement_file())
        print(f"Wrote arrangement data file to {args.data_file}")

    parsed = parse_data_file(args.data_file)
    report = verify_parsed_arrangement(parsed)
    print(report, end="")

    if args.write_report:
        report_path = default_report_path()
        write_text(report_path, report)
        print(f"Wrote verification report to {report_path}")


if __name__ == "__main__":
    main()
