"""Second-round reviewer diagnostics; does not modify recorded benchmark data.

Run: python audit_review_round2.py --output review_round2_audit_rerun.json

Three checks are made on the six reported cases (systems (3,4,5), (4,4,4),
(4,4,inf); levels n = 0, 1) with the reference implementation unchanged:

1. Seed interval.  Every pairing B(beta, alpha_i) examined by the level-zero
   closure, accepted or rejected, is reclassified against the exact open
   interval (-1, 0) using roots rebuilt independently in 80-digit decimal
   arithmetic.  The full Sigma_0 closure and the Sigma_1 dominance-depth
   worklist are also rerun in decimal arithmetic and compared as sets.
2. Bucket lookup.  Every root and matrix identification made while
   enumerating Sigma_n, L_n and the Table II chamber ball is repeated by a
   direct residual scan of every entry already stored, using the same
   residual criterion, before the bucket routine decides whether to insert.
3. Cone membership.  Every cone decision for every candidate extension
   examined by the low-element frontier (accepted and rejected) and for every
   chamber of the Table II ball is rechecked by a linear program that
   minimizes the l1 distance from the target to the nonnegative cone
   (SciPy HiGHS), independent of the least-squares subset search.

Decimal and linear-programming checks are high-precision or independent
numerical evidence, not exact-arithmetic certificates.
"""
from decimal import Decimal, localcontext, getcontext
from itertools import combinations
from pathlib import Path
import argparse
import json
import platform
import sys

import numpy as np
import scipy
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
from reference_algebra import CoxeterSystem3  # noqa: E402

PARAMETERS = ((3, 4, 5), (4, 4, 4), (4, 4, "inf"))
EXPECTED = {
    (3, 4, 5): ((9, 22), (16, 43)),
    (4, 4, 4): ((9, 22), (15, 40)),
    (4, 4, "inf"): ((7, 14), (13, 26)),
}
TAU = 1e-9
PRECISION = 80
SNAP = Decimal("1e-60")      # decimal values this close to -1, 0, 1 are snapped
SAME = Decimal("1e-50")      # decimal root identity
LP_MEMBER_BOUND = 1e-8       # relative l1 distance accepted as cone membership


# ---------------------------------------------------------------- check 1 --
def decimal_gram(parameters):
    one, two = Decimal(1), Decimal(2)

    def cosine(order):
        if order in ("inf", float("inf")):
            return one
        if order == 3:
            return one / two
        if order == 4:
            return two.sqrt() / two
        if order == 5:
            return (one + Decimal(5).sqrt()) / Decimal(4)
        raise ValueError("This audit supports orders 3, 4, 5 and inf only.")

    gram = [[Decimal(int(i == j)) for j in range(3)] for i in range(3)]
    for (i, j), order in zip(((0, 1), (0, 2), (1, 2)), parameters, strict=True):
        gram[i][j] = gram[j][i] = -cosine(order)
    return gram


def snapped(value):
    for anchor in (Decimal(-1), Decimal(0), Decimal(1)):
        if abs(value - anchor) < SNAP:
            return anchor
    return value


def d_pairing(gram, beta, index):
    return snapped(sum((gram[index][j] * beta[j] for j in range(3)), Decimal(0)))


def d_reflect(gram, beta, index):
    out = list(beta)
    out[index] = beta[index] - 2 * d_pairing(gram, beta, index)
    return tuple(snapped(c) for c in out)


def d_find(roots, vector):
    for position, other in enumerate(roots):
        if max(abs(a - b) for a, b in zip(vector, other)) < SAME:
            return position
    return None


def decimal_sigma0(gram):
    """Exact-interval closure: reflect only when -1 < B(beta, alpha_i) < 0."""
    roots = [tuple(Decimal(int(i == j)) for j in range(3)) for i in range(3)]
    queue = list(range(3))
    decisions = []
    while queue:
        position = queue.pop(0)
        beta = roots[position]
        for index in range(3):
            value = d_pairing(gram, beta, index)
            accept = Decimal(-1) < value < Decimal(0)
            decisions.append((position, index, value, accept))
            if not accept:
                continue
            gamma = d_reflect(gram, beta, index)
            if d_find(roots, gamma) is None:
                roots.append(gamma)
                queue.append(len(roots) - 1)
    return roots, decisions


def decimal_sigma_n(gram, level):
    """Dominance-depth worklist of Eq. (5) with exact branches."""
    roots, _ = decimal_sigma0(gram)
    depth = [0] * len(roots)
    if level == 0:
        return roots, depth
    queue = list(range(len(roots)))
    while queue:
        position = queue.pop(0)
        beta = roots[position]
        for index in range(3):
            gamma = d_reflect(gram, beta, index)
            if all(c <= 0 for c in gamma):
                continue
            if not all(c >= 0 for c in gamma):
                raise ArithmeticError("decimal root of mixed sign")
            value = d_pairing(gram, beta, index)
            step = -1 if value >= 1 else (1 if value <= -1 else 0)
            new_depth = depth[position] + step
            if new_depth < 0 or new_depth > level:
                continue
            found = d_find(roots, gamma)
            if found is None:
                roots.append(gamma)
                depth.append(new_depth)
                queue.append(len(roots) - 1)
            elif depth[found] != new_depth:
                raise ArithmeticError("inconsistent decimal dominance-depth")
    return roots, depth


def float_matches_decimal(float_vectors, decimal_vectors):
    """One-to-one matching with the runner's relative residual bound 1e-10."""
    if len(float_vectors) != len(decimal_vectors):
        return False, None
    as_float = [np.array([float(c) for c in v]) for v in decimal_vectors]
    unused = set(range(len(as_float)))
    worst = 0.0
    for vector in float_vectors:
        best = min(
            (float(np.max(np.abs(vector - as_float[k]))
                   / (1 + max(np.max(np.abs(vector)), np.max(np.abs(as_float[k]))))), k)
            for k in unused
        )
        if best[0] > 1e-10:
            return False, best[0]
        worst = max(worst, best[0])
        unused.remove(best[1])
    return True, worst


def seed_interval_audit():
    out = []
    with localcontext() as context:
        context.prec = PRECISION
        for parameters in PARAMETERS:
            gram = decimal_gram(parameters)
            system = CoxeterSystem3(*parameters, tolerance=TAU)
            sigma0 = system.enumerate_small_roots()
            d_roots, d_decisions = decimal_sigma0(gram)
            same0, err0 = float_matches_decimal(
                [r.coefficients for r in sigma0.values()], d_roots)
            # Per-candidate comparison: each float pairing examined by the
            # program's closure against the decimal pairing of the same root.
            as_float = [np.array([float(c) for c in v]) for v in d_roots]
            rows = []
            for record in sigma0.values():
                beta = record.coefficients
                k = int(np.argmin([np.max(np.abs(beta - v)) for v in as_float]))
                for index in range(3):
                    value = float(beta.T @ system.gram @ system.simple_roots[index])
                    numerical = (-1.0 + TAU < value < -TAU)
                    high = d_pairing(gram, d_roots[k], index)
                    exact = Decimal(-1) < high < Decimal(0)
                    rows.append({"binary64": value, "decimal80": high,
                                 "numerical_accept": numerical, "exact_accept": exact})
            accepted = sum(r["numerical_accept"] for r in rows)
            disagreements = sum(r["numerical_accept"] != r["exact_accept"] for r in rows)
            at_minus_one = sum(r["decimal80"] == -1 for r in rows)
            at_zero = sum(r["decimal80"] == 0 for r in rows)
            near_minus_one = sum(abs(r["binary64"] + 1) <= 100 * TAU for r in rows)
            near_zero = sum(abs(r["binary64"]) <= 100 * TAU for r in rows)
            in_band = sum((-1 < r["binary64"] <= -1 + TAU) or (-TAU <= r["binary64"] < 0)
                          for r in rows)
            gap_minus_one = min((abs(r["decimal80"] + 1) for r in rows
                                 if r["decimal80"] != -1), default=None)
            gap_zero = min((abs(r["decimal80"]) for r in rows
                            if r["decimal80"] != 0), default=None)
            d_roots1, _ = decimal_sigma_n(gram, 1)
            sigma1 = CoxeterSystem3(*parameters, tolerance=TAU).enumerate_m_small_roots(1)
            same1, err1 = float_matches_decimal(
                [r.coefficients for r in sigma1.values()], d_roots1)
            out.append({
                "parameters": list(parameters),
                "sigma0_size": len(sigma0),
                "pairings_examined": len(rows),
                "numerically_accepted": accepted,
                "numerically_rejected": len(rows) - accepted,
                "classification_disagreements": disagreements,
                "decimal_pairings_exactly_minus_one": at_minus_one,
                "decimal_pairings_exactly_zero": at_zero,
                "binary64_within_100tau_of_minus_one": near_minus_one,
                "binary64_within_100tau_of_zero": near_zero,
                "binary64_in_discrepancy_bands": in_band,
                "exact_endpoint_cases": [
                    {"decimal80": str(r["decimal80"]), "binary64": r["binary64"],
                     "numerical_accept": r["numerical_accept"]}
                    for r in rows if r["decimal80"] in (-1, 0)],
                "nearest_other_decimal_distance_to_minus_one": str(gap_minus_one),
                "nearest_other_decimal_distance_to_zero": str(gap_zero),
                "decimal_closure_candidates": len(d_decisions),
                "decimal_sigma0_size": len(d_roots),
                "sigma0_set_equal_to_decimal_closure": same0,
                "sigma0_max_relative_residual": err0,
                "decimal_sigma1_size": len(d_roots1),
                "sigma1_set_equal_to_decimal_worklist": same1,
                "sigma1_max_relative_residual": err1,
            })
    return out


# ---------------------------------------------------------------- check 2 --
class _Store:
    """Growing copy of the registry arrays for an exhaustive residual scan."""

    def __init__(self, shape):
        self.data = np.empty((64,) + shape)
        self.keys = []

    def add(self, array, key):
        if len(self.keys) == len(self.data):
            self.data = np.concatenate((self.data, np.empty_like(self.data)))
        self.data[len(self.keys)] = array
        self.keys.append(key)

    def scan(self, value):
        n = len(self.keys)
        if not n:
            return None, None, None
        values = self.data[:n]
        axes = tuple(range(1, values.ndim))
        residual = np.max(np.abs(values - value), axis=axes) / (
            1.0 + np.maximum(np.max(np.abs(values), axis=axes), float(np.max(np.abs(value)))))
        close = residual <= TAU * 10
        best = None
        if close.any():
            index = int(np.flatnonzero(close)[np.argmin(residual[close])])
            best = self.keys[index]
        match = float(residual[close].max()) if close.any() else None
        far = float(residual[~close].min()) if (~close).any() else None
        return best, match, far


class AuditedSystem(CoxeterSystem3):
    """Reference class with logging wrappers only; algebra is inherited."""

    def __init__(self, *args, **kwargs):
        self._audit = {
            "root": {"lookups": 0, "missed": 0, "extra": 0, "different": 0,
                     "max_match": 0.0, "min_nonmatch": None},
            "matrix": {"lookups": 0, "missed": 0, "extra": 0, "different": 0,
                       "max_match": 0.0, "min_nonmatch": None},
        }
        self._stores = {"root": _Store((3,)), "matrix": _Store((3, 3))}
        self._cone_records = []
        self._log_cones = False
        super().__init__(*args, **kwargs)

    def _compare(self, kind, array, call):
        store = self._stores[kind]
        before = len(store.keys)
        expected, match, far = store.scan(array)
        entries = self._root_key_entries if kind == "root" else self._element_entries
        size = len(entries)
        key = call()
        inserted = len(entries) > size
        log = self._audit[kind]
        log["lookups"] += 1
        if expected is not None and inserted:
            log["missed"] += 1
        if expected is None and not inserted:
            log["extra"] += 1
        if expected is not None and not inserted and key != expected:
            log["different"] += 1
        if match is not None:
            log["max_match"] = max(log["max_match"], match)
        if far is not None:
            log["min_nonmatch"] = far if log["min_nonmatch"] is None else min(
                log["min_nonmatch"], far)
        if inserted:
            store.add(entries[-1][0], entries[-1][1])
        assert len(store.keys) == len(entries) and before <= len(store.keys)
        return key

    def element_key(self, word_or_matrix):
        matrix = (self.word_matrix(word_or_matrix) if isinstance(word_or_matrix, str)
                  else np.asarray(word_or_matrix, dtype=np.float64))
        return self._compare("matrix", matrix,
                             lambda: CoxeterSystem3.element_key(self, word_or_matrix))

    def root_key(self, root):
        positive = self._positive_root(root)
        return self._compare("root", positive,
                             lambda: CoxeterSystem3.root_key(self, root))

    def is_low_element(self, chamber, small_roots=None):
        decision = CoxeterSystem3.is_low_element(self, chamber, small_roots)
        if self._log_cones:
            self._cone_records.append((chamber, decision))
        return decision


# ---------------------------------------------------------------- check 3 --
def lp_distance(target, generators):
    """min ||A c - t||_1 subject to c >= 0, by HiGHS."""
    if not generators:
        return float(np.sum(np.abs(target)))
    a = np.column_stack(generators)
    k = a.shape[1]
    cost = np.concatenate((np.zeros(k), np.ones(6)))
    equality = np.hstack((a, np.eye(3), -np.eye(3)))
    result = linprog(cost, A_eq=equality, b_eq=target, bounds=(0, None), method="highs")
    if result.status != 0:
        raise RuntimeError(result.message)
    return float(result.fun)


def lstsq_margin(system, target, generators):
    """Normalized distance of the subset test (12) from acceptance.

    For each tested support J, the ratio max(residual / residual bound,
    negative coefficient / coefficient bound) is formed; the decision accepts
    exactly when the smallest ratio over J is at most one.
    """
    if not generators:
        return float("inf")
    residual_bound = max(system.tolerance * 100, 1e-8) * (1.0 + np.linalg.norm(target))
    coefficient_bound = system.tolerance * 100
    best = float("inf")
    for size in range(1, min(3, len(generators)) + 1):
        for selected in combinations(generators, size):
            matrix = np.column_stack(selected)
            coefficients = np.linalg.lstsq(matrix, target, rcond=None)[0]
            residual = np.linalg.norm(matrix @ coefficients - target)
            ratio = max(residual / residual_bound,
                        max(0.0, -float(coefficients.min())) / coefficient_bound)
            best = min(best, ratio)
    return best


def classify_chamber(system, chamber, small):
    records = [system._root_registry[key] for key in chamber.inversions]
    generators = [r.coefficients for r in records if r.key in small]
    tests = []
    for record in records:
        target = record.coefficients
        lstsq_accept = system.cone_contains(target, generators)
        margin = lstsq_margin(system, target, generators)
        distance = lp_distance(target, generators) / (1.0 + np.linalg.norm(target))
        tests.append((lstsq_accept, margin, distance))
    return tests


def bucket_and_cone_audit():
    bucket_rows, cone_rows = [], []
    for parameters in PARAMETERS:
        for level in (0, 1):
            system = AuditedSystem(*parameters, tolerance=TAU)
            small = system.enumerate_m_small_roots(level)
            system._log_cones = True
            low = system.enumerate_m_low_elements(level)
            system._log_cones = False
            assert (len(small), len(low)) == EXPECTED[parameters][level]
            frontier = list(system._cone_records)
            bound = max(record.length for record in low.values()) + 1
            ball = system.enumerate_chambers(bound)
            passing = {key for key, record in ball.items()
                       if CoxeterSystem3.is_low_element(system, record, small)}
            assert passing == set(low)
            bucket_rows.append({
                "parameters": list(parameters), "level": level,
                "root_lookups": system._audit["root"]["lookups"],
                "root_entries": len(system._root_key_entries),
                "matrix_lookups": system._audit["matrix"]["lookups"],
                "matrix_entries": len(system._element_entries),
                **{f"{kind}_{name}": system._audit[kind][name]
                   for kind in ("root", "matrix")
                   for name in ("missed", "extra", "different", "max_match", "min_nonmatch")},
            })
            # Cone decisions: frontier candidates (accepted and rejected) and
            # every chamber of the bounded ball.  The audit classifies every
            # inversion, not only up to the first failure.
            groups = {"frontier": [c for c, _ in frontier],
                      "ball": [record for record in ball.values() if record.inversions]}
            summary = {"parameters": list(parameters), "level": level}
            for name, chambers in groups.items():
                changed_elements = changed_tests = tests_total = 0
                accepted_elements = 0
                margins_accept, margins_reject = [], []
                lp_member, lp_nonmember = [], []
                near = 0
                for chamber in chambers:
                    tests = classify_chamber(system, chamber, small)
                    lstsq_element = all(t[0] for t in tests)
                    lp_element = all(t[2] <= LP_MEMBER_BOUND for t in tests)
                    accepted_elements += int(lstsq_element)
                    changed_elements += int(lstsq_element != lp_element)
                    for accept, margin, distance in tests:
                        tests_total += 1
                        assert accept == (margin <= 1.0)
                        changed_tests += int(accept != (distance <= LP_MEMBER_BOUND))
                        (margins_accept if accept else margins_reject).append(margin)
                        (lp_member if distance <= LP_MEMBER_BOUND else lp_nonmember).append(distance)
                        near += int(1e-2 <= margin <= 1e2)
                summary[name] = {
                    "elements": len(chambers),
                    "accepted_elements": accepted_elements,
                    "rejected_elements": len(chambers) - accepted_elements,
                    "inversion_tests": tests_total,
                    "element_classifications_changed": changed_elements,
                    "inversion_classifications_changed": changed_tests,
                    "tests_with_margin_in_[1e-2,1e2]": near,
                    "max_margin_accepted": max(margins_accept, default=None),
                    "min_margin_rejected": min(margins_reject, default=None),
                    "max_lp_distance_members": max(lp_member, default=None),
                    "min_lp_distance_nonmembers": min(lp_nonmember, default=None),
                }
            cone_rows.append(summary)
            print(f"{parameters} n={level}: bucket/cone audit done", flush=True)
    return bucket_rows, cone_rows


def run_audit():
    getcontext().prec = PRECISION
    seed = seed_interval_audit()
    print("seed interval audit done", flush=True)
    bucket, cone = bucket_and_cone_audit()
    return {
        "kind": "Second-round post-review diagnostics, not historical benchmark output",
        "date": "2026-12-01",
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "scipy": scipy.__version__},
        "tolerance": TAU,
        "decimal_precision": PRECISION,
        "decimal_snap": str(SNAP),
        "lp_member_bound": LP_MEMBER_BOUND,
        "limitations": ("Numerical and high-precision evidence for the six reported "
                        "cases only; not an exact certificate."),
        "seed_interval": seed,
        "bucket_lookup": bucket,
        "cone_membership": cone,
    }


def _default(value):
    if isinstance(value, Decimal):
        return str(value)
    if isinstance(value, (np.floating, np.integer)):
        return value.item()
    raise TypeError(type(value))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    result = json.dumps(run_audit(), indent=2, default=_default)
    if arguments.output:
        if arguments.output.name in {"results.json", "threshold_audit.json"}:
            parser.error("Use another filename; recorded outputs must remain unchanged.")
        if arguments.output.exists():
            parser.error("The diagnostic output already exists; choose a new filename.")
        arguments.output.write_text(result + "\n", encoding="utf-8")
    else:
        print(result)


if __name__ == "__main__":
    main()
