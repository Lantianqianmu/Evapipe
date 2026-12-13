"""Review all coding candidates against the same final sample background."""

import csv
from collections import Counter

from fragment_fit import FragmentComparisons, unique_support

ACCESSORY = ("DRB3", "DRB4", "DRB5")
LINK = {
    **dict.fromkeys(("03", "11", "12", "13", "14"), "DRB3"),
    **dict.fromkeys(("04", "07", "09"), "DRB4"),
    **dict.fromkeys(("15", "16"), "DRB5"),
}


def linkage_flags(drb1, accessory_calls):
    families = [a.split("*")[1].split(":")[0] for a in drb1]
    if not families or any(
        f not in LINK and f not in {"01", "08", "10"} for f in families
    ):
        return {}
    expected = Counter(LINK[f] for f in families if f in LINK)
    flags = {}
    for gene, observed in accessory_calls.items():
        if observed and not expected[gene]:
            flags[gene] = "UNEXPECTED_LINKAGE_" + gene
        elif not observed and expected[gene]:
            flags[gene] = "EXPECTED_LINKAGE_UNOBSERVED_" + gene
        elif len(families) == 2 and len(observed) > expected[gene]:
            flags[gene] = "UNEXPECTED_LINKAGE_COPY_COUNT_" + gene
    return flags


def annotate_genomic_linkage(rows, background):
    """Recheck copy counts after genomic splitting, including unreported DRB loci."""
    calls = {r["gene"]: [r[k] for k in ("allele_1", "allele_2") if r[k]]
             for r in (*background, *rows)}
    accessory = {g: calls[g] for g in ACCESSORY if g in calls}
    flags = linkage_flags(calls.get("DRB1", []), accessory)
    excess = sum(map(len, accessory.values())) > 2
    for row in rows:
        gene = row["gene"]
        if gene not in accessory:
            continue
        tags = row["status"].split(";")
        if gene in flags and flags[gene] not in tags:
            tags.append(flags[gene])
        if excess and accessory[gene] and "EXCESS_ACCESSORY_ALLELE_COUNT" not in tags:
            tags.append("EXCESS_ACCESSORY_ALLELE_COUNT")
        if len(tags) > 1 and "PASS" in tags:
            tags.remove("PASS")
        row["status"] = ";".join(tags)


def marker_combinations(model, final, files, out):
    """Require all observed coding words to fit a single candidate haplotype."""
    model.bg = [n for pair in final.values() for n in pair]
    model.tests.clear()
    model.features.clear()
    for pair in final.values():
        if not pair:
            continue
        a = model.vocab(pair[0])
        b = model.vocab(pair[1]) if len(pair) == 2 else set()
        model.tests[pair[0], pair[1] if len(pair) == 2 else "", None] = len(model.features)
        model.features.append((a & b, a - b, b - a))
    return {a.split("*")[0]: v for (a, _, _), v in
            model.count(files, out, whole=True).items()}


def review(index, panel, primary, updates, single, files, out, metrics):
    """Rebuild competition after every withdrawal. Linkage is annotated later."""
    model = FragmentComparisons(index, panel, [])
    flags = {g: list(updates.get(g, ([], None, []))[2]) for g in primary}
    final = {}
    for g, original in primary.items():
        pair = updates[g][0] if g in updates else original
        if g in single:
            pair = [group[0] for group in single[g]["groups"]]
            flags[g] = ["SINGLE_EXON_MARKER_COMBINATION"]
        elif single and g in ACCESSORY:
            if pair:
                flags[g] = ["LOW_SINGLE_EXON_SUPPORT"]
            pair = []
        elif metrics["assigned." + g] < 5:
            pair = []
            flags[g].append("LOW_LOCUS_FRAGMENT_SUPPORT")
        final[g] = pair
    while True:
        model.bg = [a for pair in final.values() for a in pair]
        model.tests.clear()
        model.features.clear()
        for g, pair in final.items():
            if g not in single and len(pair) == 2:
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
        if not changed:
            break
    with (out / "fragment_evidence.tsv").open("a") as f:
        for (a, b, _), values in votes.items():
            print(a.split("*")[0], a, b, "FINAL", *values, sep="\t", file=f)
    whole = marker_combinations(model, final, files, out)
    unique = unique_support(index, panel, final, files, out, single)
    reviewed = {}
    with (out / "marker_evidence.tsv").open("w") as file:
        writer = csv.writer(file, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", "source", "allele_1", "allele_2", "assigned_exons",
                         "exclusive_1", "exclusive_2", "shared", "discordant",
                         "explained_fraction", "gain_over_single", "intron_fragments",
                         "covered_intron_markers", "indexed_intron_markers"])
        for g, pair in final.items():
            support = votes.get((*pair, None)) if len(pair) == 2 else None
            if g in single:
                entry = single[g]
                exclusive = entry["support"]
                x, y = (exclusive + [0])[:2]
                shared = entry["explained"] - sum(exclusive)
                discordant = entry["total"] - entry["explained"]
                gain = entry["explained"] - entry["single_count"]
            else:
                x, y, shared, discordant = whole.get(g, (0, 0, 0, 0))
                gain = min(x, y)
                if set(primary[g]) != set(pair) and g in updates:
                    flags[g].append("FRAGMENT_REFINED")
            explained = x + y + shared
            total = explained + discordant
            if pair and (explained < 5 or explained <= discordant or (len(pair) == 2 and gain < 5)):
                flags[g].append("WEAK_MARKER_COMBINATION")
            if g in single and whole.get(g, (0, 0, 0, 0))[:3] == (0, 0, 0):
                flags[g].append("CROSS_LOCUS_AMBIGUITY")
            reviewed[g] = pair, support[:2] if support else None, flags[g]
            writer.writerow([g, "single_exon" if g in single else "standard",
                             *(pair + ["", ""])[:2], metrics.get("signal_exons." + g, ""),
                             x, y, shared, discordant, round(explained / total, 5) if total else "",
                             gain, metrics.get("intron_fragments." + g, ""),
                             metrics.get("covered_intron_markers." + g, ""),
                             metrics.get("indexed_intron_markers." + g, "")])
    return reviewed, final, unique
