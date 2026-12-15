import ctypes
import itertools
import random
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from fragment_fit import FragmentComparisons, reconcile_pairs, unique_support


class PairSearch(unittest.TestCase):
    def test_bound_matches_exhaustive_search_with_missing_sites(self):
        rng = random.Random(578)
        search = ctypes.CDLL(str(ROOT / "bin/evapipe-pairfit.so")).evapipe_best_pair
        size, real = ctypes.c_size_t, ctypes.c_double
        search.restype = real
        search.argtypes = [size, size, ctypes.c_void_p, ctypes.c_void_p,
                           ctypes.c_void_p, real, real, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p]
        n, m = 17, 13
        for penalty in (0.008, 0.13):
            for _ in range(40):
                both = rng.uniform(0.8, 0.95)
                profiles = [rng.choices(range(6), k=m) for _ in range(n)]
                weights = [[0] + [rng.random() for _ in range(5)] for _ in range(m)]
                coverage = [rng.random() for _ in range(n)]
                def score(pair):
                    i, j = pair
                    return (coverage[i] + coverage[j]) / 2 + sum(
                        w[a] if a == b else
                        (both if a and b else 1-penalty)*(w[a]+w[b])
                        for a, b, w in zip(profiles[i], profiles[j], weights)
                    )
                pairs = itertools.combinations_with_replacement(range(n), 2)
                expected = max(pairs, key=score)
                ids = (ctypes.c_uint64 * (n*m))(*itertools.chain(*profiles))
                votes = (real * (n*m))(*(weights[k][a] for p in profiles
                                         for k, a in enumerate(p)))
                for order in (range(n), reversed(range(n))):
                    result = (size * 2)()
                    actual = search(n, m, ids, votes, (real*n)(*coverage),
                                    both, penalty, (size*n)(*order), (size*n)(), result)
                    self.assertAlmostEqual(actual, score(expected))
                    self.assertEqual(sorted(result), list(expected))

    def test_completeness_changes_only_an_exact_tie(self):
        search = ctypes.CDLL(str(ROOT / "bin/evapipe-pairfit.so")).evapipe_best_pair
        size, real = ctypes.c_size_t, ctypes.c_double
        search.restype = real
        search.argtypes = [size, size, ctypes.c_void_p, ctypes.c_void_p,
                           ctypes.c_void_p, real, real, ctypes.c_void_p,
                           ctypes.c_void_p, ctypes.c_void_p]
        for advantage, expected in [(0, 1), (1e-7, 0)]:
            result = (size * 2)()
            search(2, 1, (ctypes.c_uint64 * 2)(1, 1), (real * 2)(1, 1),
                   (real * 2)(advantage, 0), .87, .13,
                   (size * 2)(0, 1), (size * 2)(3, 0), result)
            self.assertEqual(list(result), [expected, expected])

    def test_both_substitutions_must_work_with_the_new_partner(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "markers.tsv").write_text("".join(
                f"{i:025d} C {i} 4\n" for i in range(1, 9)))
            names = ["C*11:01", "C*12:01", "C*11:02", "C*12:02"]
            rows = [(1, 2, 3), (4, 5, 6), (1, 2, 7), (4, 5, 8)]
            panel = {"C": (["1.1", "1.36", "1.71"], list(zip(names, rows)))}
            lane = d / "counts"
            for reverse in (False, True):
                old, new = names[:2], names[2:]
                if reverse:
                    old.reverse()
                    new.reverse()
                for token, expected in [(8, names[2:]), (6, [names[2], names[1]])]:
                    lane.write_text(f"%1,2,7\t20\n%4,5,{token}\t30\n")
                    model = FragmentComparisons(d, panel, old)
                    result = {"C": (new, None, [])}
                    reconcile_pairs(model, {"C": old}, result, [lane], d)
                    self.assertEqual(set(result["C"][0]), set(expected))

    def test_unique_excludes_conflicting_pairs_and_shared_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "markers.tsv").write_text("".join(
                f"{i:025d} DPB1 {i} 16\n" for i in range(1, 5)))
            a, b = "DPB1*01:01", "DPB1*02:01"
            panel = {"DPB1": (["1.1", "1.36", "1.71"],
                              [(a, (1, 2, 3)), (b, (1, 4, 4))])}
            lane = d / "counts"
            lane.write_text("%1,2,3\t12\n%1,4\t7\n%1,2,3,4\t50\n%1\t90\n")
            for pair, expected in [([a,b], (12,7)), ([b,a], (7,12))]:
                support = unique_support(d, panel, {"DPB1": pair}, [lane], d)
                self.assertEqual(support["DPB1"], expected)
