"""Review all coding candidates against the same final sample background."""

import csv
from collections import Counter

from fragment_fit import FragmentComparisons, unique_support

from linkage import annotate_genomic_linkage


def marker_combinations(model, final, files, out, only=None):
    """Require all observed coding words to fit a single candidate haplotype."""
    model.bg = [n for pair in final.values() for n in pair]
    model.tests.clear()
    model.features.clear()
    for g, pair in final.items():
        if not pair or (only is not None and g not in only):
            continue
        a = model.vocab(pair[0])
        b = model.vocab(pair[1]) if len(pair) == 2 else set()
        model.tests[pair[0], pair[1] if len(pair) == 2 else "", None] = len(model.features)
        model.features.append((a & b, a - b, b - a))
    return {a.split("*")[0]: v for (a, _, _), v in
            model.count(files, out, whole=True).items()}


def review(index, panel, primary, updates, files, out, metrics):
    """Rebuild competition after every withdrawal. Linkage is annotated later."""
    model = FragmentComparisons(index, panel, [])
    flags = {g: list(updates.get(g, ([], None, []))[2]) for g in primary}
    final = {}
    for g, original in primary.items():
        pair = updates[g][0] if g in updates else original
        if metrics["assigned." + g] < 5:
            pair = []
            flags[g].append("LOW_LOCUS_FRAGMENT_SUPPORT")
        final[g] = pair
    while True:
        model.bg = [a for pair in final.values() for a in pair]
        model.tests.clear()
        model.features.clear()
        for g, pair in final.items():
            if len(pair) == 2:
                model.add(*pair)
        votes = model.count(files, out) if model.tests else {}
        changed = False
        with (out / "fragment_evidence.tsv").open("a") as f:
            for (a, b, _), values in votes.items():
                g = a.split("*")[0]
                x, y, _ = values
                weak = min(x, y) < max(5, 0.03 * (x + y))
                if weak:
                    final[g] = [a if x >= y else b]
                    flags[g].append("LOW_SECOND_FRAGMENT_SUPPORT")
                    changed = True
                    print(g, a, b, "WITHDRAWN", *values, sep="\t", file=f)
        # Partial references can lack a reciprocal contrast. In that case
        # a second label still needs a fragment that adds an explanation.
        untested = {g: pair for g,pair in final.items() if len(pair) == 2
                    and (*pair, None) not in votes}
        if untested:
            for g,(x,y,shared,discordant) in marker_combinations(model, final, files, out, untested).items():
                if min(x,y) == 0 and max(x,y) >= 5:
                    final[g] = [untested[g][int(y > x)]]
                    flags[g].append("NO_SECOND_FRAGMENT_GAIN")
                    changed = True
        if not changed:
            break
    with (out / "fragment_evidence.tsv").open("a") as f:
        for (a, b, _), values in votes.items():
            print(a.split("*")[0], a, b, "FINAL", *values, sep="\t", file=f)
    whole = marker_combinations(model, final, files, out)
    unique = unique_support(index, panel, final, files, out)
    reviewed = {}
    with (out / "marker_evidence.tsv").open("w") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", "source", "allele_1", "allele_2", "assigned_exons",
                         "exclusive_1", "exclusive_2", "shared", "discordant",
                         "explained_fraction", "gain_over_single", "intron_fragments",
                         "covered_intron_markers", "indexed_intron_markers"])
        for g, pair in final.items():
            support = votes.get((*pair, None)) if len(pair) == 2 else None
            x, y, shared, discordant = whole.get(g, (0, 0, 0, 0))
            gain = min(x, y)
            if set(primary[g]) != set(pair) and g in updates:
                flags[g].append("FRAGMENT_REFINED")
            explained = x + y + shared
            total = explained + discordant
            if pair and (explained < 5 or explained <= discordant or (len(pair) == 2 and gain < 5)):
                flags[g].append("WEAK_MARKER_COMBINATION")
            reviewed[g] = pair, support[:2] if support else None, flags[g]
            writer.writerow([g, "standard",
                             *(pair + ["", ""])[:2], metrics.get("signal_exons." + g, ""),
                             x, y, shared, discordant, round(explained / total, 5) if total else "",
                             gain, metrics.get("intron_fragments." + g, ""),
                             metrics.get("covered_intron_markers." + g, ""),
                             metrics.get("indexed_intron_markers." + g, "")])
    return reviewed, final, unique
