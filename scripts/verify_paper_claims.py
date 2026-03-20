from __future__ import annotations

import argparse
from collections import Counter
from pathlib import Path

from common import (
    DIMENSION,
    VerificationError,
    default_configuration_path,
    default_paper_data_path,
    format_support,
    gf2_basis,
    gf2_rank,
    hamming_distance,
    int_to_support,
    load_paper_data,
    min_pairwise_distance,
    parse_configuration_file,
    span,
    support_to_int,
    weight_distribution,
)


EXPECTED_EXTENDED_GOLAY_DISTRIBUTION = {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}


def ordered_generators(paper: dict) -> tuple[list[int], list[int], list[int], list[list[int]]]:
    m_names = [f"m{i}" for i in range(1, 7)]
    s_names = [f"s{i}" for i in range(1, 5)]
    r_names = [f"r{i}" for i in range(1, 3)]

    m = [support_to_int(paper["m"][name]) for name in m_names]
    s = [support_to_int(paper["s"][name]) for name in s_names]
    r = [support_to_int(paper["r"][name]) for name in r_names]
    P = paper["extension_columns_P"]
    if len(P) != 12:
        raise VerificationError("the extension matrix P must have 12 rows")
    return m, s, r, P


def make_24_bit_generator(word19: int, extra_bits: list[int]) -> int:
    value = word19
    for j, bit in enumerate(extra_bits):
        if bit:
            value ^= 1 << (DIMENSION + j)
    return value


def parity_dot(a: int, b: int) -> int:
    return (a & b).bit_count() & 1


def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Check the finite claims from the paper's dimension-19 construction and compare "
            "the resulting 1280 sign patterns with the last 1280 rows of the data file."
        )
    )
    parser.add_argument(
        "--paper-data",
        type=Path,
        default=default_paper_data_path(),
        help="path to paper_construction.json (default: data/paper_construction.json)",
    )
    parser.add_argument(
        "--configuration",
        type=Path,
        default=default_configuration_path(),
        help="path to dimension19_11948.txt (default: data/dimension19_11948.txt)",
    )
    args = parser.parse_args()

    paper = load_paper_data(args.paper_data)
    data = parse_configuration_file(args.configuration)

    m, s, r, P = ordered_generators(paper)
    s5 = support_to_int(paper["s"]["s5"])

    generators19 = m + s + r
    rank19 = gf2_rank(generators19)
    if rank19 != 12:
        raise VerificationError(f"the 19-bit generator matrix has rank {rank19}, expected 12")
    D = set(span(generators19))
    if len(D) != 4096:
        raise VerificationError(f"|D| = {len(D)}, expected 4096")

    generators24 = [make_24_bit_generator(word19, row) for word19, row in zip(generators19, P)]
    rank24 = gf2_rank(generators24)
    if rank24 != 12:
        raise VerificationError(f"the 24-bit extension has rank {rank24}, expected 12")
    for a in generators24:
        for b in generators24:
            if parity_dot(a, b) != 0:
                raise VerificationError("the extended generator matrix is not self-orthogonal")

    Dt = set(span(generators24))
    extended_weights = Counter(word.bit_count() for word in Dt)
    if dict(sorted(extended_weights.items())) != EXPECTED_EXTENDED_GOLAY_DISTRIBUTION:
        raise VerificationError("the extended code does not have the extended Golay weight distribution")

    low_weight_words = {word for word in D if word.bit_count() in (3, 4)}
    if len(low_weight_words) != 21:
        raise VerificationError(f"there are {len(low_weight_words)} words of weight 3 or 4, expected 21")

    M = set(span(m))
    if len(M) != 64:
        raise VerificationError(f"|M| = {len(M)}, expected 64")
    K0 = set(span(m + s))
    if len(K0) != 1024:
        raise VerificationError(f"|K| from m,s generators is {len(K0)}, expected 1024")

    if s5 != (s[0] ^ s[1] ^ s[2] ^ s[3] ^ m[3] ^ m[5]):
        raise VerificationError("the stated formula for s5 does not hold")

    K = set(span(gf2_basis(low_weight_words)))
    if K != K0:
        raise VerificationError("span(S) does not agree with span(M, s1, s2, s3, s4)")

    coset_reps = s + [s5]
    low_from_cosets = set()
    low_counts = []
    for rep in coset_reps:
        lows = {rep ^ u for u in M if (rep ^ u).bit_count() in (3, 4)}
        low_counts.append(len(lows))
        low_from_cosets |= lows
    if low_from_cosets != low_weight_words:
        raise VerificationError("the 21 low-weight words are not exactly those in the five stated M-cosets")
    if any(word.bit_count() in (3, 4) for word in M):
        raise VerificationError("M contains a forbidden low-weight word")

    quotient_reps = []
    for mask in range(16):
        rep = 0
        for i, generator in enumerate(s):
            if (mask >> i) & 1:
                rep ^= generator
        quotient_reps.append(rep)
    sigma = {1, 2, 4, 8, 15}
    adj = {v: set() for v in range(16)}
    for a in range(16):
        for b in range(16):
            if a == b:
                continue
            diff_rep = quotient_reps[a] ^ quotient_reps[b]
            diff_coset = {diff_rep ^ u for u in M}
            if diff_coset & low_weight_words:
                adj[a].add(b)

    degrees = {len(neigh) for neigh in adj.values()}
    if degrees != {5}:
        raise VerificationError(f"the quotient graph has degrees {degrees}, expected {{5}}")
    lambdas = set()
    mus = set()
    for i in range(16):
        for j in range(i + 1, 16):
            common = len(adj[i] & adj[j])
            if j in adj[i]:
                lambdas.add(common)
            else:
                mus.add(common)
    if lambdas != {0} or mus != {2}:
        raise VerificationError(
            f"the quotient graph parameters are λ={sorted(lambdas)}, μ={sorted(mus)}, expected λ=0, μ=2"
        )
    for i in sigma:
        for j in sigma:
            if i < j and j in adj[i]:
                raise VerificationError("Sigma is not an independent set in the quotient graph")

    B = set()
    for rep in coset_reps:
        B |= {rep ^ u for u in M}
    if len(B) != 320:
        raise VerificationError(f"|B| = {len(B)}, expected 320")
    A = set().union(B, {x ^ r[0] for x in B}, {x ^ r[1] for x in B}, {x ^ r[0] ^ r[1] for x in B})
    if len(A) != 1280:
        raise VerificationError(f"|A| = {len(A)}, expected 1280")
    min_dist_A, witness_A = min_pairwise_distance(sorted(A))
    if min_dist_A != 5:
        raise VerificationError(f"the minimum distance of A is {min_dist_A}, expected 5")

    added_from_file = set(data.added_negative_masks)
    if added_from_file != A:
        raise VerificationError(
            "the last 1280 sign patterns in the data file do not agree with the code A reconstructed from the paper"
        )

    print("Verification of the paper's finite construction")
    print("=" * 72)
    print(f"paper data:      {args.paper_data}")
    print(f"configuration:   {args.configuration}")
    print()
    print("Ambient code D")
    print("--------------")
    print(f"rank(G) over F_2 = {rank19}")
    print(f"|D| = {len(D)}")
    print(f"minimum nonzero weight in D = {min(word.bit_count() for word in D if word)}")
    print(f"number of words of weight 3 or 4 = {len(low_weight_words)}")
    print()
    print("Extended code")
    print("-------------")
    print(f"rank(G_tilde) over F_2 = {rank24}")
    print(f"weight distribution of D_tilde = {dict(sorted(extended_weights.items()))}")
    print("this is exactly the weight distribution of the extended binary Golay code")
    print()
    print("Subcodes and quotient graph")
    print("---------------------------")
    print(f"|M| = {len(M)}")
    print(f"|K| = {len(K)}")
    print(f"low-weight words per distinguished M-coset = {low_counts}")
    print(f"quotient graph degree set = {sorted(degrees)}")
    print(f"quotient graph parameters = (16, 5, {next(iter(lambdas))}, {next(iter(mus))})")
    print("hence the quotient graph is the Clebsch graph")
    print()
    print("Final code A")
    print("------------")
    print(f"|B| = {len(B)}")
    print(f"|A| = {len(A)}")
    print(f"minimum distance of A = {min_dist_A}")
    if witness_A is not None:
        words = sorted(A)
        i, j = witness_A
        diff = words[i] ^ words[j]
        print(
            "one distance-5 witness pair in A has symmetric difference "
            f"{format_support(diff)}"
        )
    print()
    print("Comparison with the data file")
    print("-----------------------------")
    print("the last 1280 vectors in data/dimension19_11948.txt are exactly the vectors v(c) for c in A")
    print("equivalently, their negative-coordinate masks agree exactly with the reconstructed set A")
    print()
    print("Conclusion")
    print("----------")
    print(
        "All displayed finite claims checked by this script agree with the construction data, "
        "and the reconstructed 1280 sign patterns match the last 1280 vectors in the configuration file."
    )


if __name__ == "__main__":
    main()
