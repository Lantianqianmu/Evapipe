"""Fit marker combinations when assigned DRB signals span a single exon."""

import json
from collections import Counter, defaultdict
from pathlib import Path

from fragment_fit import FragmentComparisons, vocabulary

DRB = ("DRB1", "DRB3", "DRB4", "DRB5")


def single_signal_exon(panel, counts):
    exons = set()
    for g in DRB:
        if g not in panel:
            continue
        labels, rows = panel[g]
        for site, col in zip(labels, zip(*(row for _, row in rows))):
            if sum(counts[v] for v in set(col) if v) >= 5:
                exons.add(int(site.split(".")[0]))
                if len(exons) > 1:
                    return None
    return next(iter(exons), None)


def genotype(classes, labels, catalog):
    # Collapse sequences with the same observable fragment compatibility.
    patterns = defaultdict(set)
    for i, names in labels:
        mask = sum(1 << j for j, hit in enumerate(classes) if hit & (1 << i))
        if mask:
            patterns[mask].update(names)
    if not patterns:
        return None
    weights = list(classes.values())
    planes = [
        sum(1 << i for i, n in enumerate(weights) if n & (1 << k))
        for k in range(max(weights).bit_length())
    ]

    def weight(mask):
        return sum((mask & plane).bit_count() << k for k, plane in enumerate(planes))

    def priority(name):
        return -catalog.get(name, 0), name

    names = {m: sorted(ns, key=priority) for m, ns in patterns.items()}
    ranked = sorted(names, key=lambda m: (-weight(m), priority(names[m][0])))
    # Enumerate all pairs that could improve union support. For each anchor,
    # sum of the two single scores is a conservative upper bound.
    singles = {m: weight(m) for m in ranked}
    best = singles[ranked[0]]
    pair = [ranked[0]]
    for i, a in enumerate(ranked):
        if 2 * singles[a] <= best:
            break
        for b in ranked[i + 1 :]:
            if singles[a] + singles[b] <= best:
                break
            score = weight(a | b)
            if score > best:
                support_a, support_b = score - singles[b], score - singles[a]
                # Two neighbouring rare profiles can partition reads of one
                # common haplotype. Require new evidence beyond the best
                # single explanation as well as support against each other.
                gain = score - singles[ranked[0]]
                if min(support_a, support_b, gain) >= max(
                    5, 0.08 * (support_a + support_b)
                ):
                    best, pair = score, [a, b]
    total = sum(weights)
    support = (
        [best] if len(pair) == 1 else [best - singles[pair[1]], best - singles[pair[0]]]
    )
    return dict(
        groups=[names[m] for m in pair],
        support=support,
        total=total,
        explained=best,
        single=names[ranked[0]],
        single_count=singles[ranked[0]],
    )


def single_exon_candidates(index, panel, counts, files, catalog):
    exon = single_signal_exon(panel, counts)
    if exon is None or len(set(panel).intersection(DRB)) < 2:
        return {}
    layouts = json.loads((index / "manifest.json").read_text())["layout"]
    if any(not layouts[g]["masked_junctions"] for g in DRB if g in panel):
        return {}
    model = FragmentComparisons(index, {g: panel[g] for g in DRB if g in panel}, [])
    membership = {}
    for line in (index / "markers.tsv").read_text().splitlines():
        word, _, _, bits = line.split()
        membership[model.word_ids[word]] = int(bits)
    # A word can occur on different genes, but a combination on a single
    # fragment can be specific to one gene's catalogued exon sequences.
    by_gene = defaultdict(list)
    masks = defaultdict(int)
    gene_mask = Counter()
    modelled_loci = sum(1 << (7 + i) for i, g in enumerate(DRB) if g in panel)
    all_types = 0
    for g in DRB:
        if g not in panel:
            continue
        labels, rows = panel[g]
        sites = [i for i, p in enumerate(model.windows[g]) if p[0] == exon]
        positions = [model.windows[g][i] for i in sites]
        by_exon = defaultdict(set)
        for n, row in rows:
            seq = tuple(row[i] for i in sites)
            if any(seq):
                by_exon[seq].add(n)
        for seq, names in by_exon.items():
            i = all_types.bit_length()
            bit = 1 << i
            by_gene[g].append((i, names))
            words = vocabulary(seq, positions, model.words, model.word_ids)
            for v in words:
                masks[v] |= bit
            all_types |= bit
            gene_mask[g] |= bit
    classes = {g: Counter() for g in by_gene}
    for path in files:
        with Path(path).open() as src:
            for line in src:
                if not line.startswith("%"):
                    continue
                hits, n = line[1:].split()
                candidates, competing = all_types, (1 << 64) - 1
                for v in map(int, hits.split(",")):
                    if v not in membership:  # Supplementary genomic flank.
                        continue
                    candidates &= masks[v]
                    if not candidates:
                        break
                    competing &= membership[v]
                if not candidates or competing & ~modelled_loci:
                    continue
                for g, bits in gene_mask.items():
                    if not candidates & ~bits:
                        classes[g][candidates] += int(n)
                        break
    drb1_depth = sum(classes.get("DRB1", {}).values())
    results = {}
    for g, obs in classes.items():
        n = sum(obs.values())
        if n < 5 or (g != "DRB1" and n < 0.012 * drb1_depth):
            continue
        r = genotype(obs, by_gene[g], catalog)
        if r and r["explained"] >= 5 and r["explained"] >= 0.8 * n:
            r["exon"] = exon
            results[g] = r
    extras = sorted(
        (g for g in results if g != "DRB1"), key=lambda g: -results[g]["total"]
    )
    if (
        len(extras) > 2
        and results[extras[2]]["total"] >= 0.5 * results[extras[1]]["total"]
    ):
        return {g: r for g, r in results.items() if g == "DRB1"}
    for g in extras[2:]:
        del results[g]
    if len(extras) >= 2:
        for g in extras[:2]:
            r = results[g]
            r.update(
                groups=[r["single"]],
                support=[r["single_count"]],
                explained=r["single_count"],
            )
    # Recheck explanation after collapsing a two-copy candidate to one.
    return {g: r for g, r in results.items()
            if r["explained"] >= max(5, 0.8 * r["total"])}
