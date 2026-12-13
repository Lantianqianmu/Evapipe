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
    """Extend reciprocal seeds symmetrically and screen both strands at every locus."""
    sites, probes, anchors = {}, {}, {}
    raw = tmp / "raw.tsv"
    with raw.open("w") as dst:
        for gidx, (gene, (_, groups, seqs)) in enumerate(models.items()):
            contrasts = list(itertools.chain(substitutions(seqs, groups),
                                             substitutions(seqs, groups, 5)))
            if not any(diag for _, diag in contrasts):
                continue
            seeds = Counter(w for states, _ in contrasts for w in states)
            contexts = defaultdict(set)
            common = None
            for seq in seqs:
                sample = set()
                for i in range(len(seq)-24):
                    w = seq[i:i+25]
                    if w in seeds:
                        contexts[w].add(seq[max(0,i-56):i].rjust(56, "N") +
                                        seq[i:i+81].ljust(81, "N"))
                    elif w[0] == "A" and not set(w) - set("ACGT"):
                        sample.add(w)
                common = sample if common is None else common & sample
            for states, diag in contrasts:
                if any(seeds[w] > 1 for w in states):
                    continue
                sid = len(sites)
                choices = []
                known = sum(states.values())
                for length, offset in ((81,28), (81,5), (81,51), (51,13), (25,0)):
                    windows = [{s[56-offset:56-offset+length] for s in contexts[w]}
                               for w in states]
                    if any(not words or any(set(w)-set("ACGT") for w in words)
                           for words in windows):
                        continue
                    ids = []
                    for mask, words in zip(states.values(), windows):
                        i = len(probes) + 1
                        probes[i] = (gene, mask, known, diag, sid, length, gidx)
                        ids.append(i)
                        for word in sorted(words):
                            print(word, i, gidx, file=dst)
                    choices.append(ids)
                sites[sid] = choices
            anchors[gidx] = (gene, common)
        limit = len(probes)
        raw_anchors = {}
        for gidx, (gene, words) in anchors.items():
            for w in sorted(words):
                i = limit + len(raw_anchors) + 1
                raw_anchors[i] = gene, gidx
                print(w, i, gidx, file=dst)
    if not probes:
        return {}, 0
    checked = tmp / "screened.tsv"
    subprocess.run([scanner, "genomic-screen", raw, tmp/"genomes.fa", checked], check=True)
    masks = list(map(int, checked.read_text().splitlines()))
    keep = {}
    need_anchor = set()
    for options in sites.values():
        lengths = set()
        for ids in options:
            length = probes[ids[0]][5]
            if length in lengths:
                continue
            shared = any(masks[i].bit_count() != 1 for i in ids)
            if shared and length != 25:
                continue
            lengths.add(length)
            for i in ids:
                keep[i] = (*probes[i], shared)
                if shared:
                    need_anchor.add(probes[i][6])
    with raw.open() as src, (tmp/"probes.tsv").open("w") as dst:
        for line in src:
            w, i, gidx = line.split()
            i, gidx = int(i), int(gidx)
            if i in keep or (i > limit and gidx in need_anchor and masks[i].bit_count() == 1):
                dst.write(line)
    return keep, limit


def fragment_classes(probes, limit, args, tmp, scanner, evidence=None):
    """Select one window length per site and count each fragment once for phasing."""
    def scan(i):
        result = tmp / f"{i}.contrast"
        subprocess.run([scanner, "genomic-scan", tmp / "probes.tsv", args.fq1[i],
                        args.fq2[i] if args.fq2 else "-", result, str(limit)], check=True)
        return result

    classes = defaultdict(Counter)
    if not any(p[3] for p in probes.values()):
        return classes
    signatures = Counter()
    depth = Counter()
    with ThreadPoolExecutor(min(args.threads, len(args.fq1))) as pool:
        for path in pool.map(scan, range(len(args.fq1))):
            with path.open() as src:
                for line in src:
                    n, *hits = map(int, line.split())
                    signatures[tuple(hits)] += n
    for hits, n in signatures.items():
        for i in hits:
            if i <= limit:
                depth[probes[i][4:6]] += n
    lengths = {}
    for (sid, length), n in depth.items():
        # Prefer long locus-specific context once enough fragments span it.
        rank = (n >= 10, length if n >= 10 else n, length)
        lengths[sid] = max(lengths.get(sid, ()), rank)
    selected = {i: p for i, p in probes.items() if lengths.get(p[4], (0,))[-1] == p[5]}
    votes = Counter()
    for hits, n in signatures.items():
        obs = {}
        for i in hits:
            if i not in selected:
                continue
            gene, mask, known, diag, sid, length, gidx, shared = selected[i]
            if shared and limit + 1 + gidx not in hits:
                continue
            obs[sid] = i if sid not in obs else None
        by_gene = {}
        for i in obs.values():
            if i is None:
                continue
            votes[i] += n
            gene, mask, known, diag = selected[i][:4]
            yes, no, informative = by_gene.get(gene, (-1, 0, False))
            by_gene[gene] = yes & mask, no | (known ^ mask), informative or diag
        for gene, (yes, no, informative) in by_gene.items():
            if informative and yes:
                classes[gene][yes, no] += n
    if evidence is not None:
        sites = defaultdict(list)
        for i, (gene, mask, known, diag, sid, length, _, shared) in selected.items():
            if diag and not shared:
                sites[gene, sid, length].append((mask, votes[i]))
        for (gene, sid, length), states in sites.items():
            evidence[gene].append((sid, length, states))
    return classes


def dosage(names, sites):
    """Return contradictory pair masks for well-supported local genotype contrasts."""
    import math
    forbidden = [0] * len(names)
    informative = 0
    for sid, length, states in sites:
        if length < 51 or len(states) < 2:
            continue
        ordered = sorted(states, key=lambda x: -x[1])
        (a, x), (b, y) = ordered[:2]
        total = x+y
        if total < 20 or sum(n for _, n in ordered[2:]) > 0.03 * total:
            continue
        # Effective depth is capped to limit the influence of PCR duplication.
        # Compare a 0.5% error model to an imbalanced two-copy model.
        fraction = max(0.12, y / total)
        llr = (y * math.log(fraction / 0.005) +
               x * math.log((1-fraction) / 0.995)) * min(1, 100/total)
        if llr <= -math.log(100) and y/total <= 0.02:
            allowed = (a, a)
        elif llr >= math.log(100) and y >= 5 and y/total >= 0.08:
            allowed = (a, b)
        else:
            continue
        informative += 1
        known = sum(mask for mask, _ in states)
        for i in range(len(names)):
            bit = 1 << i
            if known & bit:
                partner = allowed[1] if allowed[0] & bit else allowed[0] if allowed[1] & bit else 0
                forbidden[i] |= known & ~partner
    return forbidden, informative


def infer(names, groups, classes, forbidden=None):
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
        if forbidden and forbidden[i] & (1 << j):
            continue
        support = yes[i] | yes[j]
        if len(groups) == 1 and i != j:
            x, y = weight(yes[i] & no[j]), weight(yes[j] & no[i])
            if min(x, y) < max(5, 0.08 * (x + y)):
                continue
        pair = (i,) if i == j else (i, j)
        pairs.append((weight(support), pair, support, no[i] & no[j]))
    # A candidate must defeat every alternative leading to a different call.
    # Partial records stay in contention when no opposing sequence is known.
    if not pairs:
        return [], 0, 0, 0, ""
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
    evidence = defaultdict(list)
    classes = fragment_classes(probes, limit, args, tmp, scanner, evidence)
    status_by_gene = {}
    with (stage / "four_field.tsv").open("w") as audit:
        print("gene", "coding_allele_1", "coding_allele_2", "genomic_records",
              "tested_pairs", "retained_pairs", "informative_fragments",
              "best_explained", "result", "retained_alleles", "intron_fragments", "covered_intron_markers", "indexed_intron_markers", "dosage_sites", "long_sites", sep="\t", file=audit)
        for row in rows:
            gene = row["gene"]
            a, b = row["allele_1"], row["allele_2"]
            row.update(coding_allele_1=a, coding_allele_2=b)
            if not a:
                continue
            n = sum(len(references[x]) for x in (a, b) if x)
            observed = sum(classes[gene].values())
            tested = retained = explained = informative = 0
            survivors = ""
            flag = blocked[gene] or "NO_CONTRAST"
            if gene in models:
                names, groups, _ = models[gene]
                flag = "NO_COVERAGE"
                if observed:
                    forbidden, informative = dosage(names, evidence[gene])
                    decision, retained, tested, explained, survivors = infer(
                        names, groups, classes[gene], forbidden)
                    flag = "UNRESOLVED" if tested else "DOSAGE_CONFLICT"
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
                  informative, sum(length > 25 for _, length, _ in evidence[gene]),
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
