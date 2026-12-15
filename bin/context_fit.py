"""Joint coding haplotypes from locus-anchored contiguous genomic contexts."""

from collections import Counter, defaultdict
from pathlib import Path
import subprocess

from genomic_index import PANEL


def partition(index, fragments):
    """Each mate can anchor its partner. A conflicting locus rules out a fragment."""
    masks = list(map(int, (index / "probe_masks.tsv").read_text().split()))
    groups = defaultdict(Counter)
    for signature, count in fragments.items():
        mask = (1 << 64) - 1
        for i in signature:
            mask &= masks[i]
        if mask.bit_count() == 1 and mask.bit_length() <= len(PANEL):
            groups[PANEL[mask.bit_length() - 1]][signature] += count
    return groups


def extend(index, panel, contexts, fragments, counts, valid, phase):
    """Attach locus-filtered 51-mers and physically phased pairs to coding profiles."""
    anchored = partition(index, fragments) if fragments else {}
    offset = max(valid)
    combined = {}
    for g, labels, rows in contexts:
        windows, coding = panel[g]
        positions = {}
        for _, row in rows:
            for j, k in enumerate(row, len(windows)):
                if k:
                    positions[k] = j if positions.get(k, j) == j else None
        for ids, n in anchored.get(g, {}).items():
            hits = []
            for k in ids:
                j = positions.get(k)
                if j is not None:
                    counts[offset + k] += n
                    hits.append((j, offset + k))
            if len(hits) >= 2:
                hits.sort()
                for i, (a, x) in enumerate(hits):
                    for b, y in hits[i+1:]:
                        link = phase.setdefault(g, {}).setdefault((a, b), Counter())
                        link[(x << 32) | y] += n
        valid.update(offset+k for k in positions)
        # Keep each physical reference intact. Different records with identical
        # observed contexts provide the same evidence, regardless of multiplicity.
        by_name = defaultdict(set)
        for name, row in rows:
            by_name[name].add(tuple(offset + k if k else 0 for k in row))
        combined[g] = windows + labels, [(name, row + context) for name, row in coding
                                         for context in sorted(by_name[name])]
        offset += max(positions, default=0)
    return combined, anchored_coding(index, anchored) if anchored else Counter()


def anchored_coding(index, anchored):
    """Count a coding word once per locus-resolved fragment, including across mates."""
    rc = str.maketrans("ACGT", "TGCA")
    words = {}
    with (index / "markers.tsv").open() as src:
        for line in src:
            word, gene, key, mask = line.split()
            if int(mask).bit_count() > 1:
                words[gene, word] = int(key)
    within = {}
    with (index / "probes.tsv").open() as src:
        for line in src:
            seq, key, gi = line.split()
            gene = PANEL[int(gi)]
            if not anchored.get(gene):
                continue
            ids = set()
            for i in range(len(seq)-24):
                word = seq[i:i+25]
                k = words.get((gene, min(word, word.translate(rc)[::-1])))
                if k:
                    ids.add(k)
            within[gene, int(key)] = ids
    support = Counter()
    for gene, signatures in anchored.items():
        for ids, n in signatures.items():
            seen = set()
            for k in ids:
                seen.update(within.get((gene, k), ()))
            for k in seen:
                support[k] += n
    return support


def phase_forest(edges):
    """Retain independent links, preferring deeper, more diverse observations."""
    roots = {}
    def root(i):
        while i in roots:
            i = roots[i]
        return i

    for _, i, j, obs, total in sorted(edges, key=lambda r: (-r[0], r[1], r[2])):
        left, right = root(i), root(j)
        if left != right:
            roots[right] = left
            yield (i, j), {pair: n / total for pair, n in obs.items()}, min(1, total / 20)


def exon_combinations(pair, windows, rows):
    """Find alternative phase arrangements with the same two sequences per exon."""
    if len(pair) != 2:
        return []
    a, b = (rows[name] for name in pair)
    if 0 in a or 0 in b:
        return []
    starts = [i for i, w in enumerate(windows)
              if not i or w.split('.')[0] != windows[i-1].split('.')[0]]
    spans = list(zip(starts, starts[1:] + [len(a)]))
    if sum(a[i:j] != b[i:j] for i, j in spans) < 2:
        return []
    # Only observed reference combinations are eligible. The partner is
    # determined by the other copy at each position.
    candidates = defaultdict(list)
    for name, row in rows.items():
        if row in (a, b) or 0 in row:
            continue
        if all(row[i:j] in (a[i:j], b[i:j]) for i, j in spans):
            candidates[row].append(name)
    swaps = []
    for r, names in candidates.items():
        other = tuple(x + y - z for x, y, z in zip(a, b, r))
        if r < other and other in candidates:
            swaps.extend((x, y) for x in names for y in candidates[other])
    return swaps


def genomic_support(options, records, files, out):
    """Compare exon phase using physically linked flanks of individual references."""
    names = {a for pair in options for a in pair}
    refs = [(a, row) for a in sorted(names) for row in sorted(records[a])]
    groups, states = defaultdict(list), defaultdict(int)
    for i, (name, row) in enumerate(refs):
        bit = 1 << i
        groups[name].append(bit)
        for k in row:
            states[k] |= bit
    full = (1 << len(refs)) - 1
    spec = out / "projection.tmp"
    spec.write_text("P " + " ".join(str(k) for k, m in states.items() if m != full))
    votes = Counter()
    try:
        tool = Path(__file__).with_name("evapipe-confirm")
        proc = subprocess.run([tool, spec, *files], capture_output=True, text=True, check=True)
        for line in proc.stdout.splitlines():
            n, *ids = map(int, line.split())
            mask = full
            for k in ids:
                mask &= states[k]
            if mask:
                votes[mask] += n
    finally:
        spec.unlink(missing_ok=True)
    # The best physical pair explains a fragment once if either copy matches
    # all its words. Duplicate references cannot add votes.
    def explained(bits):
        return sum(n for mask, n in votes.items() if mask & bits)
    best = {}
    for pair in options:
        a, b = pair
        best[pair] = max((x | y for x in groups[a] for y in groups[b]), key=explained)
    return votes, best


def resolve_phase(index, panel, results, files, out):
    """Include genomic linkage in the initial diploid choice before local review."""
    from fragment_fit import convincing
    plans = {}
    for g, r in results.items():
        pair = tuple(r["double"])
        if len(pair) != 2 or "evaluate" not in r:
            continue
        windows, rows = panel[g]
        options = exon_combinations(pair, windows, dict(rows))
        cost = r["contradictions"]
        options = [p for p in options if sum(map(cost, p)) <= sum(map(cost, pair))
                   and r["evaluate"](p, raw=True)[0] >= r["evaluate"](pair, raw=True)[0]]
        if options:
            plans[g] = [pair, *options]
    if not plans or not (index / "genomic.tsv").exists():
        return
    records = {n: set() for options in plans.values() for p in options for n in p}
    # Discard flanks shared with any other locus, including uncalled genes.
    owners = {}
    with (index / "genomic.tsv").open() as src:
        for line in src:
            name, *ids = line.split()
            g = name.split("*")[0]
            row = tuple(map(int, ids))
            for k in row:
                if owners.setdefault(k, g) != g:
                    owners[k] = None
            if name in records:
                records[name].add(row)
    for name, rows in records.items():
        records[name] = {tuple(k for k in row if owners[k]) for row in rows} - {()}
    for g, options in plans.items():
        options = [p for p in options if all(records[n] for n in p)]
        r = results[g]
        if len(options) < 2 or options[0] != tuple(r["double"]):
            continue
        votes, best = genomic_support(options, records, files, out)
        ranked = sorted(options, key=lambda p: -sum(n for m, n in votes.items() if m & best[p]))
        a, b = ranked[:2]
        x = sum(n for m, n in votes.items() if m & best[a] and not m & best[b])
        y = sum(n for m, n in votes.items() if m & best[b] and not m & best[a])
        r["genomic_margin"] = x, y
        if convincing(x, y):
            r["double"] = list(a)
            r["double_score"], r["alternatives"] = r["evaluate"](a)
        r["switches"] = [p for p in ranked if set(p) != set(r["double"])]
