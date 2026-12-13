"""Re-open ambiguous coding pairs on full fragment signatures before final review."""

from itertools import product

from fragment_fit import FragmentComparisons, convincing, distance
from phase_graph import components, phase_cost


def alternatives(model, pair, groups, candidates, blocks=()):
    """Keep both copies variable, but do not compare unequal reference spans."""
    choices = []
    for seed, group in zip(pair, groups):
        ref = model.rows[seed]
        unique = {ref: seed}
        for n in [*candidates, *group]:
            if n in pair or n not in model.rows:
                continue
            row = model.rows[n]
            if all(bool(x) == bool(y) for x, y in zip(row, ref)):
                unique.setdefault(row, n)
        # Limit the local search, independent of reference multiplicity.
        def priority(n):
            row = model.rows[n]
            return n != seed, phase_cost(row, blocks), distance(ref, row), n
        choices.append(sorted(unique.values(), key=priority)[:8])
    return list(dict.fromkeys(p for p in product(*choices) if len(set(p)) == len(p)))


def rerank(index, panel, results, primary, sensitive, updates, ambiguities, files, out, metrics, phase=None):
    background = [a for pair, _, _ in updates.values() for a in pair]
    model = FragmentComparisons(index, panel, background)
    plans = {}
    graph = {}
    metrics["coding_phase"] = {}
    for g, (pair, _, flags) in updates.items():
        if not pair or "evaluate" not in results[g]:
            continue
        _, groups = results[g]["evaluate"](pair)
        # No fourth-field siblings enter this search. A tie in the reference
        # catalogue alone cannot justify another pass over identical profiles.
        groups = [list(ambiguities.get((g, a), ())) + group for a, group in zip(pair, groups)]
        candidates = list(dict.fromkeys(primary[g] + sensitive[g]["double"]))
        if all(len(gr) == 1 for gr in groups) and set(candidates) == set(pair):
            continue
        links = {sites: {(ab >> 32, ab & 0xffffffff): n for ab, n in obs.items()}
                 for sites, obs in (phase or {}).get(g, {}).items()}
        blocks, conflicts = components(links)
        graph[g] = blocks
        metrics["coding_phase"][g] = {"blocks": len(blocks), "conflicts": conflicts}
        options = alternatives(model, pair, groups, candidates, blocks)
        if len(options) < 2:
            continue
        plans[g] = options
        for p in options:
            a = model.vocab(p[0])
            b = model.vocab(p[1]) if len(p) == 2 else set()
            model.tests[p[0], p[1] if len(p) == 2 else "", None] = len(model.features)
            model.features.append((a & b, a - b, b - a))
    metrics["coding_pair_tests"] = {g: len(v) for g, v in plans.items()}
    if not plans:
        return
    votes = model.count(files, out, whole=True)
    model.tests.clear()
    model.features.clear()
    proposals = {}
    with (out / "fragment_evidence.tsv").open("a") as f:
        for g, options in plans.items():
            ranked = []
            initial_cost = sum(phase_cost(model.rows[n], graph[g]) for n in options[0])
            for p in options:
                a, b = p[0], p[1] if len(p) == 2 else ""
                x, y, shared, conflict = votes[a, b, None]
                print(g, a, b, "COMBINATION", x, y, shared + conflict, sep="\t", file=f)
                if p != options[0] and b and min(x, y) < max(5, 0.08 * (x + y)):
                    continue
                cost = sum(phase_cost(model.rows[n], graph[g]) for n in p)
                if cost <= initial_cost:
                    ranked.append((x + y + shared, conflict, p))
            explained, conflict, best = max(ranked, key=lambda t: (t[0], -t[1]))
            # Require the same pair to improve explanation AND reduce conflicts.
            if explained - ranked[0][0] < 5 or ranked[0][1] - conflict < 5:
                continue
            tests = []
            for i, (old, new) in enumerate(zip(options[0], best)):
                if old != new:
                    partner = best[1-i] if len(best) == 2 else "."
                    model.add(old, new, partner)
                    tests.append((old, new, partner))
            proposals[g] = best, tests
    if not model.tests:
        return
    support = model.count(files, out)
    with (out / "fragment_evidence.tsv").open("a") as f:
        for (a, b, partner), counts in support.items():
            print(a.split("*")[0], a, b, "RECHECK/" + partner, *counts, sep="\t", file=f)
    for g, (best, tests) in proposals.items():
        if tests and all(k in support and convincing(support[k][1], support[k][0]) for k in tests):
            updates[g] = list(best), None, [*updates[g][2], "COMBINATION_REVISED"]
