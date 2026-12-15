"""Diploid likelihood inputs built from complete, physically linked 51-mer signatures."""

from array import array
from collections import Counter, defaultdict
import ctypes
import math
import re
import gzip
from pathlib import Path

from genomic_index import PANEL


def profiles(path):
    with gzip.open(path, "rt") as src:
        gene = None
        for line in src:
            name, raw, *extra = line.rstrip().split("\t")
            if name.startswith("@"):
                if gene:
                    yield gene, labels, rows
                gene, labels, rows = name[1:], raw.split(), []
            else:
                rows.append((name, tuple(map(int, raw.split())), tuple(map(int, extra[0].split())) if extra else ()))
        if gene:
            yield gene, labels, rows


def signatures(files):
    # Intern class numbers once per run. Millions of fragment signatures
    # can share the same few hundred thousand Python integers.
    class ClassIDs(dict):
        def __missing__(self, key):
            value = self[key] = int(key)
            return value

    marker = ClassIDs().__getitem__
    evidence = defaultdict(Counter)
    metrics = Counter()
    for path in files:
        with open(path) as src:
            for line in src:
                if line[0] == "#":
                    key, value = line[1:].split()
                    metrics[key] += int(value)
                else:
                    n, g, *ids = line.split()
                    evidence[PANEL[int(g)]][tuple(map(marker,ids))] += int(n)
    return evidence, metrics


def masks(rows, signatures):
    """One compatibility set per fragment, including both mates."""
    codes = defaultdict(int)
    for i, (_, row, extra) in enumerate(rows):
        bit = 1 << i
        for k in (*row, *extra):
            if k:
                codes[k] |= bit
    votes = Counter()
    for ids, n in signatures.items():
        cover = -1
        for k in ids:
            cover &= codes[k]
            if not cover:
                break
        if cover > 0:
            votes[cover] += n
    return votes


def search(rows, votes, fraction=.03):
    n = len(rows)
    stride = (n+63)//64 * 8
    ordered = votes.most_common()
    states = bytearray().join(mask.to_bytes(stride, "little") for mask, _ in ordered)
    weights = array("Q", (n for _, n in ordered))
    gaps = array("I",(row.count(0) for name,row,_ in rows))
    answer = array("I",[0])*4
    support = array("Q",[0])*n
    ties = array("Q",[0])*65536
    function = ctypes.CDLL(str(Path(__file__).with_name("evapipe-joint.so"))).evapipe_joint
    function.restype = ctypes.c_uint64
    function.argtypes = [ctypes.c_uint]*2 + [ctypes.c_void_p]*6 + [ctypes.c_uint,ctypes.c_double,ctypes.c_double]
    score = function(n,len(ordered),ctypes.addressof(ctypes.c_char.from_buffer(states)),
                     *(a.buffer_info()[0] for a in [weights,gaps,answer,support,ties]),
                     len(ties),fraction,1/math.log(199))
    a,b,s,t = answer
    return score,a,b,s,support,[(v>>32,v&0xffffffff) for v in ties[:t]]

def nearest_templates(templates):
    """Find all closest backgrounds with bit-parallel Hamming distances."""
    keys = list(templates)
    all_bits = (1 << len(keys)) - 1
    by_site = [defaultdict(int) for _ in keys[0]]
    for i, key in enumerate(keys):
        bit = 1 << i
        for site, marker in zip(by_site, key):
            site[marker] |= bit

    def nearest(query):
        # Each bit is one background. Binary addition increments exactly
        # the columns with a known mismatch at this position.
        planes = [0] * len(by_site).bit_length()
        for site, marker in zip(by_site, query):
            if not marker:
                continue
            carry = all_bits ^ (site[0] | site.get(marker, 0))
            j = 0
            while carry:
                planes[j], carry = planes[j] ^ carry, planes[j] & carry
                j += 1
        distance, active = 0, all_bits
        for plane in reversed(planes):
            zeros = active & ~plane
            distance = 2 * distance + (not zeros)
            active = zeros or active
        matches = []
        while active:
            bit = active & -active
            matches.append(keys[bit.bit_length()-1])
            active ^= bit
        return distance, matches
    return nearest


def local_candidates(labels, rows, counts, shared):
    """Compare measured states at homologous positions before the diploid search."""
    coding = [i for i,l in enumerate(labels) if l.split('.')[1].isdigit()]
    maxima = [max(map(counts.__getitem__, states))
              for states in zip(*(r for _,r,_ in rows))]
    # Allow three weak windows because adjacent 51-mers overlap.
    # Shared words can vanish when whole fragments fail locus assignment.
    # Treat their absence as uninformative for every library and gene.
    def conflicts_inside_span(row):
        # Windows at a truncated reference or amplicon end have progressively
        # fewer possible read starts. Test absence only between measured states.
        first = next((i for i,k in enumerate(row) if counts[k]), len(row))
        last = next((i for i in reversed(range(len(row))) if counts[row[i]]), -1)
        if last < first:
            first, last = 0, len(row) - 1
        return sum(first <= i <= last and row[i] not in shared and maxima[i] >= 20
                   and counts[row[i]] * 50 < maxima[i] for i in coding if row[i])

    conflicts = [conflicts_inside_span(row) for _,row,_ in rows]
    widths = [sum(bool(r[i]) for i in coding) for _,r,_ in rows]
    max_width = max(widths)
    limit = min(c for w,c in zip(widths,conflicts) if w >= .95*max_width) + 3
    kept = [t for t,c in zip(rows,conflicts) if c <= limit]

    # Compare partial alleles on compatible backgrounds. Keep the original gaps
    # for completeness ranking and never replace a measured marker.
    missing = min(r.count(0) for _,r,_ in rows)
    # Require local novelty relative to viable, near-complete physical records.
    # Check every offset. A marker can already occur on the other chromosome
    # or at a different coordinate on the proposed background.
    observed = {k for _,r,e in kept if r.count(0) <= missing+5 for k in (*r,*e)}
    templates = defaultdict(list)
    for _,r,extra in rows:
        if r.count(0) <= missing + 5:
            templates[tuple(r[i] for i in coding)].append((r,extra))
    nearest = nearest_templates(templates)
    new = []
    for name,row,extra in kept:
        if row.count(0) <= missing + 5:
            new.append((name,row,extra))
            continue
        comparable = [(j,i) for j,i in enumerate(coding) if row[i]]
        best, backgrounds = nearest(row[i] for i in coding)
        projected = set()
        if 2 <= best <= 2 * math.ceil(51/7):
            for key in backgrounds:
                # Only propagate a local variant supported across overlapping
                # windows. A novel or unobserved reference alone is insufficient.
                changed = [i for j,i in comparable if key[j] and key[j] != row[i]]
                supported = [i for i in changed if counts[row[i]] >= 5
                             and counts[row[i]]*20 >= maxima[i]]
                # A shared segment may originate on the other chromosome.
                # Do not extend a partial record across a contradicted variant.
                if len({row[i] for i in supported} - observed) < 2:
                    continue
                if any(row[i] not in shared and i not in supported and maxima[i] >= 20
                       for i in changed):
                    continue
                for ref, other in templates[key]:
                    removed = {x for x,y in zip(ref,row) if y and x!=y}
                    added = {x for x,y in zip(ref,row) if x and not y}
                    projected.add(tuple(sorted((set(other)|added)-removed)))
        for background in sorted(projected) or [()]:
            new.append((name,row,tuple(set(extra).union(background))))
    return new, sorted(maxima[i] for i in coding)


def frequencies(path):
    """Exact allele names only. Unknown population frequencies stay unknown."""
    from decimal import Decimal, InvalidOperation
    result = {}
    if path:
        with open(path) as src:
            for n,line in enumerate(src,1):
                if line.startswith("#") or not line.strip():
                    continue
                fields = line.strip().split("\t")
                if fields == ["allele","frequency"]:
                    continue
                try:
                    name, value = fields
                    name = name.removeprefix("HLA-")
                    p = Decimal(value)
                    if not (p.is_finite() and 0 <= p <= 1 and "*" in name and name not in result):
                        raise ValueError
                except (ValueError, InvalidOperation):
                    raise ValueError(f"{path}:{n}: expected unique allele and frequency in [0,1]") from None
                result[name] = p
    return result


def decide(rows, pairs, freq, truncated=False):
    """Deduplicate physical profiles by genotype. Compare missingness only on ties."""
    candidates = {}
    for a,b in pairs:
        key = tuple(sorted(set((rows[a][0],rows[b][0]))))
        gaps = rows[a][1].count(0) + rows[b][1].count(0)
        choice = gaps,a,b
        if key not in candidates or choice < candidates[key]:
            candidates[key] = choice
    minimum = min(v[0] for v in candidates.values())
    tied = sorted(k for k,v in candidates.items() if v[0]==minimum)
    flags = []
    if len(tied)>1 or truncated:
        flags.append("AMBIGUOUS_TYPE")
    if truncated:
        flags.append("TIES_TRUNCATED")
    elif len(tied)>1 and all(name in freq for pair in tied for name in pair):
        prior = {p:freq[p[0]]*freq[p[-1]] for p in tied}
        if len(set(prior.values()))>1:
            top = max(prior.values())
            tied = [p for p in tied if prior[p]==top]
            flags.append("FREQUENCY_TIEBREAK")
    # Numerical field order is presentation only. An unresolved representative
    # never acquires evidence because it happens to sort first.
    def display_key(pair):
        return sorted(tuple(int(v) if v.isdigit() else v for v in re.split(r"(\d+)", name))
                      for name in pair)
    winner = min(tied,key=display_key)
    finalists = set(tied)
    others = {}
    for key,(gaps,_,_) in candidates.items():
        if key != winner:
            others[key] = ("coding_incomplete" if gaps > minimum else
                           "coding_tie" if key in finalists else "coding_frequency")
    return candidates[winner][1:], others, flags
