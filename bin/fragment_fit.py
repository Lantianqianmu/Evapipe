"""Competitive, fragment-level comparisons of typed differences in candidate pairs."""

import json
import subprocess
from pathlib import Path

_RC = str.maketrans("ACGT", "TGCA")


def vocabulary(row, windows, words, word_ids):
    """Recover all indexed words in overlapping exon windows, in either orientation."""
    vocab = set()
    prev = None
    for marker, pos in zip(row, windows):
        if marker:
            word = words[marker]
            vocab.add(word_ids[word])
            # Canonical 25-mers have no strand. Require exact agreement of the
            # 18 shared bases before using the six intervening 25-mer starts.
            if prev and prev[0] == (pos[0], pos[1] - 7):
                for left in prev[1]:
                    for right in (word, word.translate(_RC)[::-1]):
                        if left[7:] == right[:-7]:
                            joined = left + right[-7:]
                            for i in range(1, 7):
                                k = joined[i : i + 25]
                                index = word_ids.get(min(k, k.translate(_RC)[::-1]))
                                if index is not None:
                                    vocab.add(index)
            prev = pos, (word, word.translate(_RC)[::-1])
        else:
            prev = None
    return vocab


class FragmentComparisons:
    def __init__(self, index, models, background):
        self.index = index
        self.words, self.word_ids = {}, {}
        self.decoys = {}
        for line in (index / "markers.tsv").read_text().splitlines():
            word, _, raw_id, raw_mask = line.split()
            marker = int(raw_id)
            self.words[marker] = word
            canonical = self.word_ids.setdefault(word, marker)
            mask = int(raw_mask) & ~2047
            while mask:
                bit = mask & -mask
                self.decoys.setdefault(bit, set()).add(canonical)
                mask ^= bit
        self.windows = {}
        self.rows = {}
        for gene, (windows, rows) in models.items():
            self.windows[gene] = [tuple(map(int, w.split("."))) for w in windows]
            for name, row in rows:
                if name not in self.rows or row.count(0) < self.rows[name].count(0):
                    self.rows[name] = row
        self.vocabs = {}
        self.bg = list(dict.fromkeys(background))
        self.tests = {}
        self.features = []

    def vocab(self, name, row=None):
        if row is None and name in self.vocabs:
            return self.vocabs[name]
        v = vocabulary(
            self.rows[name] if row is None else row,
            self.windows[name.split("*")[0]],
            self.words,
            self.word_ids,
        )
        if row is None:
            self.vocabs[name] = v
        return v

    def add(self, first, second, partner=None):
        if not first or not second or first == second:
            return
        key = first, second, partner
        if key in self.tests:
            return
        a, b = self.rows[first], self.rows[second]
        va, vb = self.vocab(first), self.vocab(second)
        common_a = a if 0 not in b else [x if y else 0 for x, y in zip(a, b)]
        common_b = b if 0 not in a else [y if x else 0 for x, y in zip(a, b)]
        left = (va if common_a is a else self.vocab(first, common_a)) - vb
        right = (vb if common_b is b else self.vocab(second, common_b)) - va
        if not left or not right:
            return
        self.tests[key] = len(self.features)
        self.features.append(
            (va & vb if partner else (va | vb) - left - right, left, right)
        )

    def count(self, files, dest, *, genomic=False, exclusive=False):
        tool = Path(__file__).resolve().with_name("evapipe-confirm")
        options = list(self.tests)
        backgrounds = {}
        competitors = []
        for (a, _, partner), (_, left, right) in zip(options, self.features):
            if genomic:
                # Genomic anchor sets already exclude the other chromosome
                # and homologous loci, including loci without a call.
                competitors.append([])
                continue
            gene = a.split("*")[0]
            labels = [name for name in self.bg if name.split("*")[0] != gene]
            if partner and partner != ".":
                labels.append(partner)
            ids = []
            for words in [*(self.vocab(n) for n in labels), *self.decoys.values()]:
                # Establish fragment origin from flanking sequence before the
                # tested variant can vote for a replacement on this chromosome.
                if partner:
                    words = words - left - right
                key = frozenset(words)
                ids.append(backgrounds.setdefault(key, len(backgrounds)))
            competitors.append(ids)
        spec = dest / "fragment-model.tmp"
        with spec.open("w") as out:
            print(len(backgrounds), len(options), file=out)
            for words in backgrounds:
                print(len(words), *sorted(words), file=out)
            for (_, _, partner), bins, ids in zip(options, self.features, competitors):
                print(2 if exclusive else int(bool(partner)), len(ids), *ids, file=out)
                for words in bins:
                    print(len(words), *sorted(words), file=out)
        try:
            proc = subprocess.run(
                [tool, spec, *files], capture_output=True, text=True, check=True
            )
            counts = [
                tuple(map(int, line.split())) for line in proc.stdout.splitlines()
            ]
            if len(counts) != len(options):
                raise ValueError("incomplete fragment comparison")
            return dict(zip(options, counts))
        finally:
            spec.unlink(missing_ok=True)


def unique_support(index, panel, final, files, out, exon_calls):
    """Count unopposed fragments only for the actual reported pair."""
    model = FragmentComparisons(index, panel, [a for pair in final.values() for a in pair])
    unique = {}
    for gene, pair in final.items():
        if len(pair) != 2:
            continue
        if gene in exon_calls:
            unique[gene] = exon_calls[gene]["support"]
        else:
            model.add(*pair)
    if model.tests:
        votes = model.count(files, out, exclusive=True)
        with (out / "fragment_evidence.tsv").open("a") as f:
            for (a, b, _), values in votes.items():
                gene = a.split("*")[0]
                unique[gene] = values[:2]
                print(gene, a, b, "UNIQUE", *values, sep="\t", file=f)
    return unique


def genomic_votes(model, evidence, files, out):
    """Phase tied DRB substitutions using independent genomic sequence."""
    tied = [
        key for key, (x, y, unassigned) in evidence.items()
        if key[0].startswith("DRB") and key[2] and not x and not y and unassigned >= 5
    ]
    if not tied or not (model.index / "genomic.tsv").is_file():
        return {}
    if not json.loads((model.index / "manifest.json").read_text()).get("genomic"):
        return {}
    wanted = {name for key in tied for name in key if name != "."}
    flanks = {name: set() for name in wanted}
    by_gene = {}
    with (model.index / "genomic.tsv").open() as src:
        for line in src:
            name, *ids = line.split()
            gene = name.split("*")[0]
            markers = set(map(int, ids))
            by_gene.setdefault(gene, set()).update(markers)
            if name in flanks:
                flanks[name].update(markers)
    features = []
    for key in tied:
        a, b, partner = key
        if partner != "." and not flanks[partner]:
            continue
        shared = flanks[a] & flanks[b]
        if partner != ".":
            shared.difference_update(flanks[partner])
        for gene, markers in by_gene.items():
            if gene != a.split("*")[0]:
                shared.difference_update(markers)
        if shared:
            _, left, right = model.features[model.tests[key]]
            features.append((key, (shared, left, right)))
    if not features:
        return {}
    model.tests = {key: i for i, (key, _) in enumerate(features)}
    model.features = [bins for _, bins in features]
    return model.count(files, out, genomic=True)


def distance(a, b):
    common = [(x, y) for x, y in zip(a, b) if x and y]
    return sum(x != y for x, y in common) / max(1, len(common)) if common else 1.0


def neighbours(seed, rows, counts, catalog, challenge=False):
    """Shortlist local substitutions with observed alternate markers."""
    parent = rows[seed]
    family = seed.split(":")[0] + ":"
    choices = []
    supported = []
    rescue = []
    locus = seed.split("*")[0] + "*"
    for name, row in rows.items():
        if name == seed or not name.startswith(locus if challenge else family):
            continue
        diffs = [
            (i, x, y) for i, (x, y) in enumerate(zip(parent, row)) if x and y and x != y
        ]
        if not diffs or diffs[-1][0] - diffs[0][0] > 5:
            continue
        recurrence = catalog.get(name, 0)
        missing = row.count(0)
        if max(counts[y] for _, _, y in diffs) < 2 or not name.startswith(family):
            # The first pass can assign all diagnostic fragments to another
            # locus. Compare recurrent near matches on the original signatures,
            # including local differences that cross a first-field boundary.
            if challenge and recurrence >= 2 and missing <= parent.count(0):
                rescue.append((-recurrence, missing, name))
            continue
        if not challenge or recurrence >= 2:
            choices.append((-recurrence, missing, name))
        if challenge and recurrence < 2:
            # A rare allele may be absent from both initial fits. Admit
            # strongly enriched alternatives independently of catalog size.
            left = sum(counts[x] for _, x, _ in diffs)
            right = sum(counts[y] for _, _, y in diffs)
            if max(counts[y] for _, _, y in diffs) >= 5 and right >= 2 * max(1, left):
                supported.append((-(right + 1) / (left + right + 2), missing, name))
    shortlist = sorted(choices)[:12] + sorted(supported)[:4] + sorted(rescue)[:6]
    return [candidate[-1] for candidate in shortlist]


def convincing(agree, disagree):
    # Require the lower 95% Wilson bound to exceed an even split.
    return (
        agree >= 5
        and agree >= 2 * disagree
        and (agree - disagree) ** 2 > 3.8416 * (agree + disagree)
    )


def reconcile_pairs(model, original, result, files, out):
    """Recheck simultaneous replacements against both possible partners."""
    plans = {}
    model.tests.clear()
    model.features.clear()
    model.bg = [a for pair, _, _ in result.values() for a in pair]
    for g, (new, _, _) in result.items():
        old = original[g]
        if len(old) != 2 or len(new) != 2 or set(old) & set(new):
            continue
        plans[g] = old, new
        for a in (old[0], new[0]):
            for b in (old[1], new[1]):
                model.add(a, b)
                model.add(old[0], new[0], b)
                model.add(old[1], new[1], a)
    if not plans:
        return
    evidence = model.count(files, out)
    phased = genomic_votes(model, evidence, files, out)
    with (out / "fragment_evidence.tsv").open("a") as f:
        for source, prefix in ((evidence, "JOINT/"), (phased, "JOINT_GENOMIC/")):
            for (a, b, other), values in source.items():
                print(a.split("*")[0], a, b, prefix + (other or "."), *values,
                      sep="\t", file=f)
    for g, (old, new) in plans.items():
        winner = old
        best = (0, 0, ())
        for a in (old[0], new[0]):
            for b in (old[1], new[1]):
                x, y, _ = evidence.get((a, b, None), (0, 0, 0))
                if min(x, y) < max(5, 0.03 * (x + y)):
                    continue
                # Each change needs independent evidence conditional on the
                # other member of this combination. Never sum correlated votes.
                margins = []
                for i, (candidate, partner) in enumerate(((a, b), (b, a))):
                    if old[i] == candidate:
                        continue
                    key = old[i], candidate, partner
                    left, right, _ = evidence.get(key, (0, 0, 0))
                    if left == right == 0:
                        left, right, _ = phased.get(key, (0, 0, 0))
                    if not convincing(right, left):
                        break
                    margins.append((right - left) ** 2 / (right + left))
                else:
                    rank = (len(margins), min(margins, default=0), tuple(sorted((a, b))))
                    if rank > best:
                        best, winner = rank, [a, b]
        if set(winner) != set(new):
            result[g][2].append("JOINT_PAIR_REVISED")
            result[g] = winner, None, result[g][2]


def refine_calls(
    index, panel, primary, sensitive, counts, catalog, files, out, metrics
):
    background = [n for pair in primary.values() for n in pair]
    model = FragmentComparisons(index, panel, background)
    plans = {}
    accessory = {"DRB3", "DRB4", "DRB5"}
    active = sum(bool(primary.get(g)) for g in accessory)
    for g, called in primary.items():
        if not called:
            continue
        alternative = list(sensitive[g]["double"])
        if g in accessory and active > 1:
            alternative = sensitive[g]["single"][:1]
        if len(called) == 2 and len(alternative) == 2:
            a, b = called
            x, y = alternative

            def dist(n, m):
                return distance(model.rows[n], model.rows[m])

            if dist(a, y) + dist(b, x) < dist(a, x) + dist(b, y):
                alternative.reverse()
        elif len(called) == 1:
            alternative.sort(
                key=lambda n: distance(model.rows[called[0]], model.rows[n])
            )
        slots = []
        for i in range(max(len(called), len(alternative))):
            old = called[i] if i < len(called) else None
            new = alternative[i] if i < len(alternative) else None
            seed = old or new
            partner = (
                called[1 - i] if len(called) == 2 else called[0] if i == 1 else None
            )
            options = []
            if new and new != old:
                options.append(new)
            # New minority haplotypes and competing subtypes can differ at a
            # single base. Challenge them on their common typed sequence.
            if new and (not old or (new != old and g in accessory)):
                options.extend(neighbours(new, model.rows, counts, catalog))
            options = list(
                dict.fromkeys(n for n in options if n not in (seed, partner))
            )
            for n in options:
                model.add(seed, n, partner)
            if partner:
                for n in [seed, *options]:
                    model.add(partner, n)
            slots.append((old, seed, partner, options))
        plans[g] = slots
    evidence = model.count(files, out)
    with (out / "fragment_evidence.tsv").open("a") as f:
        for (a, b, other), values in evidence.items():
            print(a.split("*")[0], a, b, other or "", *values, sep="\t", file=f)
    result = {}
    for g, slots in plans.items():
        chosen = []
        tags = []
        for old, seed, partner, options in slots:
            if not old and partner:
                # Establish the proposed second copy before searching adjacent
                # subtypes. Selecting the largest among weak alternatives can
                # otherwise turn paralog carryover into a second chromosome.
                major, minor, _ = evidence.get((partner, seed, None), (0, 0, 0))
                if minor < 5 or minor < 0.08 * (major + minor):
                    continue
            best = seed
            strongest = 0
            for alt in options:
                x, y, _ = evidence.get((seed, alt, partner), (0, 0, 0))
                if convincing(y, x):
                    advantage = (y - x) ** 2 / (x + y)
                    if advantage > strongest:
                        strongest, best = advantage, alt
            if not old and partner:
                major, minor, _ = evidence.get((partner, best, None), (0, 0, 0))
                if minor < 5 or minor < 0.08 * (minor + major):
                    continue
            if best not in chosen:
                chosen.append(best)
        result[g] = chosen, None, tags
    result, ambiguities = challenge_nearby(model, result, counts, catalog, files, out)
    reconcile_pairs(model, primary, result, files, out)
    # Verify the final two copies against each other, using the updated sample
    # background in case another locus changed during proposal selection.
    model.bg = list(
        dict.fromkeys(n for chosen, _, _ in result.values() for n in chosen)
    )
    model.tests.clear()
    model.features.clear()
    for chosen, _, _ in result.values():
        if len(chosen) == 2:
            model.add(*chosen)
    support = model.count(files, out)
    with (out / "fragment_evidence.tsv").open("a") as f:
        for (a, b, _), values in support.items():
            print(a.split("*")[0], a, b, "FINAL", *values, sep="\t", file=f)
    for g, (chosen, _, tags) in list(result.items()):
        pair = None
        if len(chosen) == 2 and (*chosen, None) in support:
            a, b, _ = support[tuple(chosen) + (None,)]
            pair = (a, b)
            if min(pair) < 5 or min(pair) < 0.03 * sum(pair):
                chosen = [chosen[int(b > a)]]
                tags.append("LOW_SECOND_FRAGMENT_SUPPORT")
        if metrics["assigned." + g] < 5:
            chosen = []
            tags.append("LOW_LOCUS_FRAGMENT_SUPPORT")
        if set(chosen) != set(primary[g]):
            tags.append("FRAGMENT_REFINED")
        result[g] = chosen, pair, tags
    return result, ambiguities


def challenge_nearby(model, result, counts, catalog, files, out):
    """Test neighbouring haplotypes even when both initial fits picked the same allele."""
    model.bg = [name for pair, _, _ in result.values() for name in pair]
    model.tests.clear()
    model.features.clear()
    plans = []
    for gene, (pair, _, _) in result.items():
        for i, seed in enumerate(pair):
            partner = pair[1 - i] if len(pair) == 2 else "."
            # Reopen recurrent neighbours and marker-enriched rare alternatives.
            rivals = [
                n
                for n in neighbours(seed, model.rows, counts, catalog, challenge=True)
                if n != partner
            ]
            if partner != "." and rivals:
                model.add(partner, seed)
            for n in rivals:
                model.add(seed, n, partner)
                if partner != ".":
                    model.add(partner, n)
            plans.append((gene, i, seed, partner, rivals))
    evidence = model.count(files, out)
    with (out / "fragment_evidence.tsv").open("a") as f:
        for (a, b, other), values in evidence.items():
            print(a.split("*")[0], a, b, other or "", *values, sep="\t", file=f)
    phased = genomic_votes(model, evidence, files, out)
    with (out / "fragment_evidence.tsv").open("a") as f:
        for (a, b, partner), values in phased.items():
            print(a.split("*")[0], a, b, "GENOMIC/" + partner, *values, sep="\t", file=f)
    ambiguities = {}
    for g, i, seed, partner, rivals in plans:
        pair, _, tags = result[g]
        substitutes = []
        unresolved = []
        preserve_seed = False
        required_share = 0.03
        if partner != ".":
            major, original, _ = evidence.get((partner, seed, None), (0, 0, 0))
            if original < 5 or original < required_share * (major + original):
                # A missing or weak seed is a proposed additional chromosome.
                # Replacing its label cannot lower the copy-admission threshold.
                required_share = 0.08
        for name in rivals:
            x, y, tied = evidence.get((seed, name, partner), (0, 0, 0))
            if partner != ".":
                major, minor, _ = evidence.get((partner, name, None), (0, 0, 0))
                if minor < 5 or minor < required_share * (major + minor):
                    continue
            linked = phased.get((seed, name, partner))
            if linked and (convincing(*linked[:2]) or convincing(linked[1], linked[0])):
                x, y, _ = linked
                if "GENOMIC_PHASE_SUPPORT" not in tags:
                    tags.append("GENOMIC_PHASE_SUPPORT")
            if convincing(y, x):
                substitutes.append(((y - x) ** 2 / (x + y), catalog.get(name, 0), name))
            elif x == y == 0 and tied >= 5 and name.split(":")[0] == seed.split(":")[0]:
                # A lack of phase alone cannot promote a candidate with no
                # supporting markers to a new displayed representative.
                windows = [
                    (counts[a], counts[b])
                    for a, b in zip(model.rows[seed], model.rows[name])
                    if a and b and a != b
                ]
                if not any(right >= 2 for _, right in windows):
                    continue
                # Hard assignment can retain a substantial minority of the
                # tied fragments. Do not demote a seed supported consistently
                # across the variant just because a rival has more records.
                # Use the strongest single window, never sum overlapping votes.
                if max(left for left, _ in windows) >= 0.08 * tied and all(
                    convincing(left, right) for left, right in windows
                ):
                    preserve_seed = True
                unresolved.append(name)
        if substitutes:
            winner = max(substitutes)[-1]
            if winner not in pair:
                pair[i] = winner
        elif unresolved:
            # All diagnostic fragments tie with the other chromosome or a
            # homologous locus. Keep the full local equivalence set. Catalog
            # multiplicity only orders the displayed representatives.
            group = sorted(
                {seed, *unresolved},
                key=lambda n: (-catalog.get(n, 0), model.rows[n].count(0), n),
            )
            if preserve_seed:
                group.remove(seed)
                group.insert(0, seed)
            if group[0] not in pair or group[0] == seed:
                pair[i] = group[0]
                ambiguities[g, pair[i]] = group
                if "UNPHASED_LOCAL_VARIANT" not in tags:
                    tags.append("UNPHASED_LOCAL_VARIANT")
    return result, ambiguities
