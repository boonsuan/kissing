from __future__ import annotations

import argparse
from pathlib import Path

from common import (
    ALL_MASK,
    DIMENSION,
    ParsedConfiguration,
    VerificationError,
    default_configuration_path,
    format_support,
    parse_configuration_file,
    sha256sum,
)


def verify_header(data: ParsedConfiguration) -> None:
    if data.dimension != DIMENSION:
        raise VerificationError(f"dimension is {data.dimension}, expected {DIMENSION}")
    if data.header_coefficients != (1,) * DIMENSION:
        raise VerificationError("the header does not declare the standard Euclidean inner product")
    if data.total_points != data.declared_points:
        raise VerificationError(
            f"header declares {data.declared_points} points but the file contains {data.total_points}"
        )
    if data.added_start_index != len(data.roots) + len(data.odds):
        raise VerificationError("the data file is not grouped as integer points followed by added radical points")


def verify_norms(data: ParsedConfiguration) -> None:
    for point in data.roots:
        if point.support_size() != 2 or point.scale != 2:
            raise VerificationError("a root point has the wrong support size or scale")
        if 4 * point.support_size() != 8:
            raise VerificationError("a root point does not have squared norm 8")
    for point in data.odds:
        if point.support_size() != 8 or point.scale != 1:
            raise VerificationError("an odd-sign point has the wrong support size or scale")
        if point.support_size() != 8:
            raise VerificationError("an odd-sign point does not have squared norm 8")
    for neg_mask in data.added_negative_masks:
        if neg_mask & ~ALL_MASK:
            raise VerificationError("an added point uses a coordinate outside the ambient dimension")
    # Every added point has 19 coordinates equal to ±sqrt(8/19), so the squared norm is
    # 19 * (8/19) = 8 exactly.


def max_dot_root_root(data: ParsedConfiguration) -> tuple[int, tuple[int, int] | None]:
    best = -10**9
    witness = None
    roots = data.roots
    for i in range(len(roots)):
        p_i, n_i = roots[i].positive, roots[i].negative
        for j in range(i):
            p_j, n_j = roots[j].positive, roots[j].negative
            dot = 4 * (
                (p_i & p_j).bit_count()
                + (n_i & n_j).bit_count()
                - (p_i & n_j).bit_count()
                - (n_i & p_j).bit_count()
            )
            if dot > best:
                best = dot
                witness = (i, j)
    return best, witness


def max_dot_root_odd(data: ParsedConfiguration) -> tuple[int, tuple[int, int] | None]:
    best = -10**9
    witness = None
    for i, root in enumerate(data.roots):
        p_r, n_r = root.positive, root.negative
        for j, odd in enumerate(data.odds):
            dot = 2 * (
                (p_r & odd.positive).bit_count()
                + (n_r & odd.negative).bit_count()
                - (p_r & odd.negative).bit_count()
                - (n_r & odd.positive).bit_count()
            )
            if dot > best:
                best = dot
                witness = (i, j)
    return best, witness


def max_dot_odd_odd(data: ParsedConfiguration) -> tuple[int, tuple[int, int] | None]:
    best = -10**9
    witness = None
    odds = data.odds
    for i in range(len(odds)):
        p_i, n_i = odds[i].positive, odds[i].negative
        for j in range(i):
            odd_j = odds[j]
            dot = (
                (p_i & odd_j.positive).bit_count()
                + (n_i & odd_j.negative).bit_count()
                - (p_i & odd_j.negative).bit_count()
                - (n_i & odd_j.positive).bit_count()
            )
            if dot > best:
                best = dot
                witness = (i, j)
    return best, witness


def max_coeff_root_added(data: ParsedConfiguration) -> tuple[int, tuple[int, int] | None]:
    """Return the largest coefficient k for a mixed dot product k*sqrt(8/19)."""
    best = -10**9
    witness = None
    for i, root in enumerate(data.roots):
        p_r, n_r = root.positive, root.negative
        for j, neg_mask in enumerate(data.added_negative_masks):
            coeff = 2 * (
                (p_r & (~neg_mask & ALL_MASK)).bit_count()
                + (n_r & neg_mask).bit_count()
                - (p_r & neg_mask).bit_count()
                - (n_r & (~neg_mask & ALL_MASK)).bit_count()
            )
            if coeff > best:
                best = coeff
                witness = (i, j)
    return best, witness


def max_coeff_odd_added(data: ParsedConfiguration) -> tuple[int, tuple[int, int] | None]:
    """Return the largest coefficient k for a mixed dot product k*sqrt(8/19)."""
    best = -10**9
    witness = None
    for i, odd in enumerate(data.odds):
        p_count = odd.positive.bit_count()
        n_count = odd.negative.bit_count()
        for j, neg_mask in enumerate(data.added_negative_masks):
            coeff = (p_count - n_count) + 2 * (
                (odd.negative & neg_mask).bit_count() - (odd.positive & neg_mask).bit_count()
            )
            if coeff > best:
                best = coeff
                witness = (i, j)
    return best, witness


def min_added_hamming_distance(data: ParsedConfiguration) -> tuple[int, tuple[int, int] | None]:
    best = DIMENSION + 1
    witness = None
    added = data.added_negative_masks
    for i in range(len(added)):
        a_i = added[i]
        for j in range(i):
            dist = (a_i ^ added[j]).bit_count()
            if dist < best:
                best = dist
                witness = (i, j)
    return best, witness


def verify_pairwise_kissing_condition(data: ParsedConfiguration) -> dict:
    rr_max, rr_witness = max_dot_root_root(data)
    ro_max, ro_witness = max_dot_root_odd(data)
    oo_max, oo_witness = max_dot_odd_odd(data)
    ra_coeff, ra_witness = max_coeff_root_added(data)
    oa_coeff, oa_witness = max_coeff_odd_added(data)
    aa_mindist, aa_witness = min_added_hamming_distance(data)

    if rr_max > 4:
        raise VerificationError("two root vectors have inner product greater than 4")
    if ro_max > 4:
        raise VerificationError("a root vector and an odd-sign vector have inner product greater than 4")
    if oo_max > 4:
        raise VerificationError("two odd-sign vectors have inner product greater than 4")

    # For mixed integer/radical pairs the inner product is k*sqrt(8/19).
    # It is enough to check k^2 * 8 <= 19 * 16, i.e. k^2 <= 38.
    if ra_coeff * ra_coeff > 38:
        raise VerificationError("a root vector and an added vector have inner product greater than 4")
    if oa_coeff * oa_coeff > 38:
        raise VerificationError("an odd-sign vector and an added vector have inner product greater than 4")

    # For two added points, if their sign patterns differ in d coordinates then
    # dot = (19 - 2d) * 8/19. This is at most 4 exactly when d >= 5.
    if aa_mindist < 5:
        raise VerificationError("two added vectors have inner product greater than 4")

    return {
        "root_root_max_dot": rr_max,
        "root_root_witness": rr_witness,
        "root_odd_max_dot": ro_max,
        "root_odd_witness": ro_witness,
        "odd_odd_max_dot": oo_max,
        "odd_odd_witness": oo_witness,
        "root_added_max_coeff": ra_coeff,
        "root_added_witness": ra_witness,
        "odd_added_max_coeff": oa_coeff,
        "odd_added_witness": oa_witness,
        "added_added_min_hamming_distance": aa_mindist,
        "added_added_witness": aa_witness,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Exact verification of the 11948-point kissing configuration in dimension 19. "
            "This script uses only integer arithmetic and symbolic reasoning about sqrt(8/19)."
        )
    )
    parser.add_argument(
        "path",
        nargs="?",
        type=Path,
        default=default_configuration_path(),
        help="path to dimension19_11948.txt (default: data/dimension19_11948.txt)",
    )
    args = parser.parse_args()

    data = parse_configuration_file(args.path)
    verify_header(data)
    verify_norms(data)
    stats = verify_pairwise_kissing_condition(data)

    print("Exact verification of the 11948-point configuration")
    print("=" * 72)
    print(f"file: {data.path}")
    print(f"sha256: {sha256sum(data.path)}")
    print(f"dimension: {data.dimension}")
    print(f"declared points: {data.declared_points}")
    print(f"actual points:   {data.total_points}")
    print()
    print("Family split")
    print("-----------")
    print(f"root vectors with two ±2 entries:     {len(data.roots)}")
    print(f"integer vectors with eight ±1 entries:{len(data.odds):6d}")
    print(f"added vectors with ±sqrt(8/19) entries:{len(data.added_negative_masks):5d}")
    print(f"first added vector occurs at point #{data.added_start_index + 1}")
    print()
    print("Exact norm check")
    print("----------------")
    print("every point has squared norm 8")
    print()
    print("Pairwise checks")
    print("---------------")
    print(f"max dot(root, root) = {stats['root_root_max_dot']}")
    print(f"max dot(root, odd)  = {stats['root_odd_max_dot']}")
    print(f"max dot(odd, odd)   = {stats['odd_odd_max_dot']}")
    print(
        f"max coefficient k in dot(root, added) = k*sqrt(8/19): k = {stats['root_added_max_coeff']}"
    )
    print(
        f"max coefficient k in dot(odd, added)  = k*sqrt(8/19): k = {stats['odd_added_max_coeff']}"
    )
    print(
        "since k^2 <= 38 in both mixed cases, these mixed inner products are < 4 exactly"
    )
    print(
        f"min Hamming distance among added sign patterns = {stats['added_added_min_hamming_distance']}"
    )
    print("therefore dot(added, added) <= 4 exactly")
    print()
    print("Conclusion")
    print("----------")
    print(
        "The file contains a valid 11948-point kissing configuration in R^19. "
        "This directly proves k(19) >= 11948, independently of the paper's construction."
    )


if __name__ == "__main__":
    main()
