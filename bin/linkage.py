"""DRB linkage annotations never change a reported genotype."""

from collections import Counter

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
