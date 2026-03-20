from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Sequence, Tuple

DIMENSION = 19
ALL_MASK = (1 << DIMENSION) - 1
SQRT_POS = "sqrt(8/19)"
SQRT_NEG = "-sqrt(8/19)"


@dataclass(frozen=True)
class SignedMaskPoint:
    """A sparse signed point encoded by two disjoint bitmasks.

    For integer vectors in the data file, positive/negative mark the coordinates whose
    entries are +scale and -scale respectively, where scale is either 1 or 2.
    """

    positive: int
    negative: int
    scale: int

    def support_size(self) -> int:
        return self.positive.bit_count() + self.negative.bit_count()


@dataclass(frozen=True)
class ParsedConfiguration:
    path: Path
    dimension: int
    declared_points: int
    header_coefficients: Tuple[int, ...]
    roots: Tuple[SignedMaskPoint, ...]
    odds: Tuple[SignedMaskPoint, ...]
    added_negative_masks: Tuple[int, ...]
    added_start_index: int

    @property
    def total_points(self) -> int:
        return len(self.roots) + len(self.odds) + len(self.added_negative_masks)


class VerificationError(RuntimeError):
    pass


def repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def default_configuration_path() -> Path:
    return repo_root() / "data" / "dimension19_11948.txt"


def default_paper_data_path() -> Path:
    return repo_root() / "data" / "paper_construction.json"


def sha256sum(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def support_to_int(support: Iterable[int], *, one_based: bool = True) -> int:
    value = 0
    for index in support:
        idx = index - 1 if one_based else index
        value ^= 1 << idx
    return value


def int_to_support(value: int, dimension: int = DIMENSION, *, one_based: bool = True) -> Tuple[int, ...]:
    out = []
    for i in range(dimension):
        if (value >> i) & 1:
            out.append(i + 1 if one_based else i)
    return tuple(out)


def bit_weight(value: int) -> int:
    return value.bit_count()


def hamming_distance(a: int, b: int) -> int:
    return (a ^ b).bit_count()


def parse_configuration_file(path: Path) -> ParsedConfiguration:
    lines = path.read_text(encoding="utf-8").splitlines()
    if len(lines) < 4:
        raise VerificationError(f"{path} is too short to be a configuration file")

    try:
        dimension = int(lines[0].split(":", 1)[1].strip())
        declared_points = int(lines[1].split(":", 1)[1].strip())
        coeffs = tuple(int(x.strip()) for x in lines[2].split(":", 1)[1].split(","))
    except Exception as exc:  # pragma: no cover - defensive parsing
        raise VerificationError(f"could not parse header of {path}") from exc

    if lines[3].strip() != "Points:":
        raise VerificationError(f"expected a 'Points:' line in {path}")

    roots: List[SignedMaskPoint] = []
    odds: List[SignedMaskPoint] = []
    added: List[int] = []
    first_added_index: int | None = None

    point_index = 0
    for raw in lines[4:]:
        raw = raw.strip()
        if not raw:
            continue
        tokens = [token.strip() for token in raw.split(",")]
        if len(tokens) != dimension:
            raise VerificationError(
                f"point {point_index + 1} in {path} has {len(tokens)} coordinates, expected {dimension}"
            )

        if any("sqrt" in token for token in tokens):
            if any(token not in {SQRT_POS, SQRT_NEG} for token in tokens):
                raise VerificationError(
                    f"point {point_index + 1} in {path} contains an unsupported radical token"
                )
            negative_mask = 0
            for i, token in enumerate(tokens):
                if token == SQRT_NEG:
                    negative_mask |= 1 << i
            added.append(negative_mask)
            if first_added_index is None:
                first_added_index = point_index
        else:
            try:
                coords = [int(token) for token in tokens]
            except ValueError as exc:
                raise VerificationError(
                    f"point {point_index + 1} in {path} contains a non-integer token"
                ) from exc

            positive = 0
            negative = 0
            support = 0
            abs_values = set()
            for i, value in enumerate(coords):
                if value == 0:
                    continue
                support += 1
                abs_values.add(abs(value))
                if value > 0:
                    positive |= 1 << i
                else:
                    negative |= 1 << i

            if support == 2 and abs_values == {2}:
                roots.append(SignedMaskPoint(positive=positive, negative=negative, scale=2))
            elif support == 8 and abs_values == {1}:
                odds.append(SignedMaskPoint(positive=positive, negative=negative, scale=1))
            else:
                raise VerificationError(
                    f"point {point_index + 1} in {path} does not match any supported family"
                )
        point_index += 1

    if first_added_index is None:
        first_added_index = point_index

    return ParsedConfiguration(
        path=path,
        dimension=dimension,
        declared_points=declared_points,
        header_coefficients=coeffs,
        roots=tuple(roots),
        odds=tuple(odds),
        added_negative_masks=tuple(added),
        added_start_index=first_added_index,
    )


def load_paper_data(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def gf2_basis(vectors: Iterable[int]) -> List[int]:
    rows: Dict[int, int] = {}
    for vector in vectors:
        x = vector
        while x:
            pivot = x.bit_length() - 1
            row = rows.get(pivot)
            if row is None:
                rows[pivot] = x
                for other_pivot, other_row in list(rows.items()):
                    if other_pivot != pivot and ((other_row >> pivot) & 1):
                        rows[other_pivot] = other_row ^ x
                break
            x ^= row
    return [rows[pivot] for pivot in sorted(rows, reverse=True)]


def gf2_rank(vectors: Iterable[int]) -> int:
    return len(gf2_basis(vectors))


def span(generators: Sequence[int]) -> List[int]:
    out: List[int] = []
    count = len(generators)
    for mask in range(1 << count):
        value = 0
        for i, generator in enumerate(generators):
            if (mask >> i) & 1:
                value ^= generator
        out.append(value)
    return out


def min_pairwise_distance(codewords: Sequence[int]) -> Tuple[int, Tuple[int, int] | None]:
    best = DIMENSION + 10
    witness: Tuple[int, int] | None = None
    for i in range(len(codewords)):
        a = codewords[i]
        for j in range(i):
            dist = hamming_distance(a, codewords[j])
            if dist < best:
                best = dist
                witness = (i, j)
    return best, witness


def weight_distribution(codewords: Iterable[int]) -> Dict[int, int]:
    counts: Dict[int, int] = {}
    for word in codewords:
        weight = bit_weight(word)
        counts[weight] = counts.get(weight, 0) + 1
    return dict(sorted(counts.items()))


def format_support(mask: int, dimension: int = DIMENSION) -> str:
    return "{" + ", ".join(str(x) for x in int_to_support(mask, dimension)) + "}"
