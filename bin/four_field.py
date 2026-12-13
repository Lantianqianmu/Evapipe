"""Conditional four-field resolution from fragment-linked genomic substitutions."""

import csv
import itertools
import shutil
import subprocess
import sys
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

from evapipe_reference import records
from fragment_fit import convincing
from final_review import annotate_genomic_linkage

RC = str.maketrans("ACGT", "TGCA")


def parent(name):
    return ":".join(name.split(":")[:3])


def candidates(source, wanted, tmp):
    if zipfile.is_zipfile(source):
        with zipfile.ZipFile(source) as archive:
            source = tmp / "hla_gen.fasta"
            with archive.open(source.name) as src, source.open("wb") as dst:
                shutil.copyfileobj(src, dst)
    selected = defaultdict(dict)
    genes = {n.split("*")[0] for n in wanted}
    with (tmp / "genomes.fa").open("w") as bg:
        for name, seq in records(source):
            gene = name.split("*")[0]
            print(">" + (gene if gene in genes else "other"), seq, sep="\n", file=bg)
            group = parent(name)
            if group in wanted:
                old = selected[group].setdefault(name, seq)
                if old != seq:
                    raise ValueError(f"conflicting genomic records for {name}")
    return selected


def substitutions(sequences, groups, width=1):
    """A reciprocal SNP requires the same 12 bases on each side of both states."""
    side = (25 - width) // 2
    contexts = {}
    repeats = set()
    for i, seq in enumerate(sequences):
        bit = 1 << i
        seen = set()
        for j in range(side, len(seq) - side - width + 1):
            flank = seq[j-side:j] + seq[j+width:j+width+side]
            if flank in seen:
                repeats.add(flank)
                continue
            seen.add(flank)
            states = contexts.setdefault(flank, {})
            base = seq[j:j+width]
            if all(c in "ACGT" for c in base):
                states[base] = states.get(base, 0) | bit
    for flank, states in contexts.items():
        if len(states) < 2 or flank in repeats or set(flank) - set("ACGT"):
            continue
        # Longer cores are used only for clustered substitutions. A single
        # substitution already appears in the centered one-base contrast.
        if width > 1 and sum(len(set(col)) > 1 for col in zip(*states)) < 2:
            continue
        # Between-parent markers help phase a linked difference but cannot
        # by themselves justify any fourth field.
        diagnostic = any(sum(bool(mask & group) for mask in states.values()) > 1
                         for group in groups)
        yield {flank[:side] + base + flank[side:]: mask for base, mask in states.items()}, diagnostic


def screen(models, tmp, scanner):
    """Require locus-specific sequence independent of which SNP state wins."""
    raw, screened = tmp / "raw.tsv", tmp / "screened.tsv"
    sites, markers = [], {}
    copies = Counter()
    with raw.open("w") as dst:
        for gene, (names, groups, seqs) in models.items():
            # Several overlapping windows may encode the same haplotype.
            # Count the observation once, irrespective of marker multiplicity.
            for states, diagnostic in itertools.chain(substitutions(seqs, groups),
                                                        substitutions(seqs, groups, 5)):
                ids = []
                for word, match in states.items():
                    key = min(word, word.translate(RC)[::-1])
                    copies[key] += 1
                    i = len(markers) + 1
                    markers[i] = (gene, match, sum(states.values()), diagnostic, key)
                    ids.append(i)
                    print(key, gene, i, sep="\t", file=dst)
                sites.append(ids)
    if not markers:
        return {}, 0
    limit = len(markers)
    anchors = {}
    with raw.open("a") as dst:
        for gene, (_, _, seqs) in models.items():
            # Sample invariant words by sequence, independently of offsets in
            # truncated references. Exclude the SNP probes themselves.
            words = defaultdict(int)
            for i, seq in enumerate(seqs):
                bit = 1 << i
                for pos in range(len(seq)-24):
                    if seq[pos] != "A":
                        continue
                    word = seq[pos:pos+25]
                    key = min(word, word.translate(RC)[::-1])
                    if key not in copies:
                        words[key] |= bit
            for key, mask in words.items():
                if mask.bit_count() < 2 or set(key) - set("ACGT"):
                    continue
                idx = limit + len(anchors) + 1
                anchors[idx] = (gene, mask, key)
                print(key, gene, idx, sep="\t", file=dst)
    subprocess.run([scanner, "screen", raw, tmp / "genomes.fa", screened], check=True)
    shared = set()
    with screened.open() as src:
        for line in src:
            _, _, i, mask = line.split()
            if int(mask).bit_count() != 1:
                shared.add(int(i))
    # Many words have identical effects on every candidate. Assign them
    # one ID before scanning so fragment signatures stay compact at depth.
    keep, ids_by_effect = {}, {}
    needs_anchor = defaultdict(set)
    with (tmp / "probes.tsv").open("w") as dst:
        for ids in sites:
            if any(copies[markers[i][-1]] > 1 for i in ids):
                continue
            anchored = not shared.isdisjoint(ids)
            for i in ids:
                gene, matches, known, diagnostic, word = markers[i]
                if anchored:
                    needs_anchor[gene].add(known)
                effect = (gene, matches, known, diagnostic, anchored)
                label = ids_by_effect.setdefault(effect, i)
                print(word, gene, label, sep="\t", file=dst)
                keep[label] = effect
        for idx, (gene, mask, key) in anchors.items():
            if idx in shared or gene not in needs_anchor:
                continue
            covered = frozenset(m for m in needs_anchor[gene] if m & mask == m)
            if covered:
                effect = (gene, covered, 0, False, False)
                label = ids_by_effect.setdefault(effect, idx)
                print(key, gene, label, sep="\t", file=dst)
                keep[label] = effect
    return keep, limit


def fragment_classes(probes, limit, args, tmp, scanner):
    """One observation per gene per fragment, regardless of overlapping markers."""
    def scan(i):
        result = tmp / f"{i}.contrast"
        subprocess.run([scanner, "contrast", tmp / "probes.tsv", args.fq1[i],
                        args.fq2[i] if args.fq2 else "-", result, str(limit)], check=True)
        return result

    classes = defaultdict(Counter)
    if not any(p[3] for p in probes.values()):
        return classes
    with ThreadPoolExecutor(min(args.threads, len(args.fq1))) as pool:
        for path in pool.map(scan, range(len(args.fq1))):
            with path.open() as src:
                for line in src:
                    n, *ids = map(int, line.split())
                    by_gene = {}
                    anchors = defaultdict(set)
                    for i in reversed(ids):
                        gene, match, known, diagnostic, anchored = probes[i]
                        if i > limit:
                            anchors[gene].update(match)
                            continue
                        if anchored and known not in anchors[gene]:
                            continue
                        yes, no, informative = by_gene.get(gene, (-1, 0, False))
                        by_gene[gene] = (yes & match, no | (known ^ match),
                                         informative or diagnostic)
                    for gene, (yes, no, informative) in by_gene.items():
                        if informative and yes:
                            classes[gene][yes, no] += n
    return classes


def infer(names, groups, classes):
    """Score the union of supported signatures for each unordered genotype."""
    # Rows missing a flank can neither support nor contradict that observation.
    yes, no = [], []
    for i in range(len(names)):
        yes.append(sum(1 << k for k, (a, _) in enumerate(classes) if a & (1 << i)))
        no.append(sum(1 << k for k, (_, b) in enumerate(classes) if b & (1 << i)))
    weights = list(classes.values())
    planes = [sum(1 << i for i, n in enumerate(weights) if n & (1 << k))
              for k in range(max(weights, default=0).bit_length())]

    @lru_cache(maxsize=32768)
    def weight(mask):
        return sum((mask & p).bit_count() << k for k, p in enumerate(planes))

    slots = [[i for i in range(len(names)) if g & (1 << i)] for g in groups]
    pairs = []
    if len(groups) == 2:
        combos = itertools.product(*slots)
    else:
        combos = itertools.combinations_with_replacement(slots[0], 2)
    for i, j in combos:
        support = yes[i] | yes[j]
        if len(groups) == 1 and i != j:
            x, y = weight(yes[i] & no[j]), weight(yes[j] & no[i])
            if min(x, y) < max(5, 0.08 * (x + y)):
                continue
        pair = (i,) if i == j else (i, j)
        pairs.append((weight(support), pair, support, no[i] & no[j]))
    # A candidate must defeat every alternative leading to a different call.
    # Partial records stay in contention when no opposing sequence is known.
    best = max(pairs, key=lambda p: (p[0], -len(p[1])))
    _, winner, hits, conflicts = best
    retained = []
    for _, pair, other_hits, other_conflicts in pairs:
        gain = weight(hits & other_conflicts)
        loss = weight(other_hits & conflicts)
        if not convincing(gain, loss):
            retained.append(pair)
    decisions = []
    for slot, idx in enumerate(winner):
        if len(groups) == 1:
            stable = len(retained) == 1
        else:
            stable = all(pair[slot] == idx for pair in retained)
        n = names[idx]
        if stable and n.count(":") == 3 and groups[min(slot, len(groups)-1)].bit_count() > 1:
            decisions.append(n)
        else:
            decisions.append(parent(n))
    retained_names = sorted({names[i] for pair in retained for i in pair})
    return (list(dict.fromkeys(decisions)), len(retained), len(pairs), best[0],
            ",".join(retained_names))


def intron_gate(gene, metrics, source):
    if source is None:
        return "NO_GENOMIC_REFERENCE"
    if metrics.get("indexed_intron_markers." + gene, 0) < 2:
        return "NO_INTRON_CONTROLS"
    if (metrics.get("intron_fragments." + gene, 0) < 5 or
            metrics.get("covered_intron_markers." + gene, 0) < 2):
        return "LOW_INTRON_SUPPORT"
    return None


def refine_four(source, stage, tmp, args, scanner, metrics):
    calls = stage / "calls.tsv"
    with calls.open() as src:
        reader = csv.DictReader(src, delimiter="\t")
        fields = reader.fieldnames
        rows = list(reader)
    wanted = {row[key] for row in rows for key in ("allele_1", "allele_2") if row[key]}
    blocked = {r["gene"]: intron_gate(r["gene"], metrics, source)
               for r in rows if r["allele_1"]}
    reasons = {g: reason for g, reason in blocked.items() if reason}
    if reasons:
        print("evapipe: using at most 3 fields due to insufficient verified intron evidence: "
              + ", ".join(f"{g} ({v})" for g, v in reasons.items()), file=sys.stderr)
    references = (candidates(source, wanted, tmp) if any(not r for r in blocked.values())
                  else defaultdict(dict))
    models = {}
    for row in rows:
        parents = [row[k] for k in ("allele_1", "allele_2") if row[k]]
        if not parents or blocked[row["gene"]] or not all(references[p] for p in parents):
            continue
        names, groups, seqs = [], [], []
        for p in parents:
            group = 0
            for name, seq in sorted(references[p].items()):
                group |= 1 << len(names)
                names.append(name)
                seqs.append(seq)
            groups.append(group)
        if len(names) > len(parents):
            models[row["gene"]] = (names, groups, seqs)
    probes, limit = screen(models, tmp, scanner)
    classes = fragment_classes(probes, limit, args, tmp, scanner)
    status_by_gene = {}
    with (stage / "four_field.tsv").open("w") as audit:
        print("gene", "coding_allele_1", "coding_allele_2", "genomic_records",
              "tested_pairs", "retained_pairs", "informative_fragments",
              "best_explained", "result", "retained_alleles", "intron_fragments", "covered_intron_markers", "indexed_intron_markers", sep="\t", file=audit)
        for row in rows:
            gene = row["gene"]
            a, b = row["allele_1"], row["allele_2"]
            row.update(coding_allele_1=a, coding_allele_2=b)
            if not a:
                continue
            n = sum(len(references[x]) for x in (a, b) if x)
            observed = sum(classes[gene].values())
            tested = retained = explained = 0
            survivors = ""
            flag = blocked[gene] or "NO_CONTRAST"
            if gene in models:
                names, groups, _ = models[gene]
                flag = "NO_COVERAGE"
                if observed:
                    decision, retained, tested, explained, survivors = infer(names, groups, classes[gene])
                    flag = "UNRESOLVED"
                    if any(n.count(":") == 3 for n in decision):
                        row["allele_1"] = decision[0]
                        row["allele_2"] = decision[1] if len(decision) == 2 else ""
                        flag = "RESOLVED" if all(n.count(":") == 3 for n in decision) else "PARTIAL"
            status_by_gene[gene] = flag
            status = row["status"].split(";")
            if "PASS" in status:
                status.remove("PASS")
            status.append("FOUR_FIELD_" + flag)
            if flag in ("RESOLVED", "PARTIAL") and "AMBIGUOUS_TYPE" in status:
                status.append("FOUR_FIELD_CONDITIONAL")
            row["status"] = ";".join(status)
            print(gene, a, b, n, tested, retained, observed, explained, flag, survivors,
                  *(metrics.get(k + "." + gene, 0) for k in
                    ("intron_fragments", "covered_intron_markers", "indexed_intron_markers")),
                  sep="\t", file=audit)
    with (stage / "marker_evidence.tsv").open() as src:
        annotate_genomic_linkage(rows, csv.DictReader(src, delimiter="\t"))
    with calls.open("w") as dst:
        writer = csv.DictWriter(dst, [*fields, "coding_allele_1", "coding_allele_2"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return {"results": status_by_gene, "fallback": reasons,
            "maximum_reported_fields": max((row[key].count(":") + 1 for row in rows
                for key in ("allele_1", "allele_2") if row[key]), default=0)}
