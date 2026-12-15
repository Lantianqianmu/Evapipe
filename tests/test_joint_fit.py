import csv
import itertools
import math
import random
import subprocess
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

from fixture_reference import reference

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bin"))
from joint_fit import decide, frequencies, masks, search, nearest_templates, local_candidates


class JointTest(unittest.TestCase):
    def test_nearest_partial_templates(self):
        rng = random.Random(53)
        templates = [tuple(rng.randrange(5) for _ in range(24)) for _ in range(173)]
        choose = nearest_templates(templates)
        for _ in range(40):
            q = [rng.randrange(7) for _ in range(24)]
            scores = [sum(x!=y for x,y in zip(q,t) if x and y) for t in templates]
            self.assertEqual(choose(q),(min(scores),[t for t,s in zip(templates,scores) if s==min(scores)]))

    def test_unassigned_shared_words_are_not_negative_evidence(self):
        labels = [f"1.{i}" for i in range(5)]
        rows = [("a",(1,2,3,4,5),()),("b",(6,7,8,9,10),())]
        counts = Counter({i:100 for i in range(1,6)})
        self.assertEqual(local_candidates(labels,rows,counts,{6,7,8,9})[0],rows)
        self.assertEqual(local_candidates(labels,rows,counts,set())[0],rows[:1])

    def test_truncated_reference_ends_are_censored(self):
        labels = [f"1.{i}" for i in range(10)]
        rows = [("a",tuple(range(1,11)),()),("b",tuple(range(11,21)),())]
        counts = Counter({k:100 for k in range(1,11)})
        counts.update({k:40 for k in range(14,18)})
        self.assertEqual(local_candidates(labels,rows,counts,set())[0],rows)
        counts[11] = counts[20] = 40
        self.assertEqual(local_candidates(labels,rows,counts,set())[0],rows[:1])

    def test_partial_profile_cannot_borrow_across_a_contradicted_variant(self):
        labels = [f"1.{i}" for i in range(20)]
        rows = [("a",tuple(range(1,21)),()),("b",(101,102,103,104,5)+(0,)*15,())]
        counts = Counter({k:100 for k in range(1,21)})
        counts.update({101:20,102:20,103:1,104:0})
        self.assertFalse(local_candidates(labels,rows,counts,set())[0][1][2])
        counts.update({103:20,104:20})
        self.assertEqual(set(local_candidates(labels,rows,counts,set())[0][1][2]),set(range(6,21)))

    def test_partial_profile_cannot_reuse_a_known_state_off_grid(self):
        labels = [f"1.{i}" for i in range(20)]
        rows = [("a",tuple(range(1,21)),(101,102,103,104)),
                ("b",(101,102,103,104,5)+(0,)*15,())]
        counts = Counter({k:100 for k in range(1,21)})
        counts.update({i:30 for i in range(101,105)})
        self.assertEqual(local_candidates(labels,rows,counts,set())[0],rows)

    def test_skewed_mixture_preserves_supported_minor_profile(self):
        rows = [("a",(1,),()),("b",(2,),())]
        for x,y in [(890,110),(110,890)]:
            score,a,b,*_ = search(rows,Counter({1:x,2:y,3:120}))
            self.assertEqual({a,b},{0,1})
            self.assertEqual(score,1120)
        # The same imbalance confined to a small part of an otherwise
        # indistinguishable pair cannot by itself justify a second call.
        _,a,b,*_ = search(rows,Counter({1:890,2:110,3:50000}))
        self.assertEqual(a,b)
        _,a,b,*_ = search(rows,Counter({1:980,2:20,3:120}))
        self.assertEqual(a,b)

    def test_search_against_exhaustive_pairs(self):
        rng = random.Random(61)
        for size in [4,7,32,65]:
            records = [(str(i), (i+1,), ()) for i in range(size)]
            votes = Counter({rng.randrange(1,1<<size):rng.randrange(1,50) for _ in range(74)})
            explained,a,b,s,support,_ = search(records,votes)
            singles = [sum(v for m,v in votes.items() if m>>i&1) for i in range(size)]
            self.assertEqual(list(support),singles)
            self.assertEqual(singles[s],max(singles))
            cost = 1/math.log(199)
            def likelihood(i,j):
                total = sum(n for m,n in votes.items() if m&(1<<i|1<<j))
                x,y = total-singles[j],total-singles[i]
                if i!=j and min(x,y)<max(5,.03*(x+y)):
                    return -1
                shared = total-x-y
                px,py = (x+shared/2)/total,(y+shared/2)/total
                return total+cost*(x*math.log(px)+y*math.log(py))
            expected = max(likelihood(i,j) for i,j in itertools.combinations_with_replacement(range(size),2))
            self.assertAlmostEqual(likelihood(a,b),expected)
            self.assertEqual(explained,sum(n for m,n in votes.items() if m&(1<<a|1<<b)))

    def test_paired_evidence_and_missing_reference(self):
        rows = [('a',(1,2),()),('b',(3,4),()),('c',(1,4),()),('d',(3,2),())]
        for a,b in [(0,1),(2,3)]:
            votes = masks(rows,{rows[a][1]:33,rows[b][1]:25,(1,):8,(2,4):9})
            self.assertEqual(sum(votes.values()),66)
            score,x,y,*_ = search(rows,votes)
            self.assertEqual({x,y},{a,b})
            self.assertEqual(score,66)

    def test_frequency_is_last_and_unknown_is_not_zero(self):
        rows = [('A*01:01',(1,2),()),('A*02:01',(1,2),()),('A*03:01',(1,0),())]
        pairs = [(0,0),(1,1),(2,2)]
        freq = {'A*01:01':.02,'A*02:01':.2,'A*03:01':.7}
        chosen,alts,flags = decide(rows,pairs,freq)
        self.assertEqual(chosen,(1,1))
        self.assertEqual(alts[('A*01:01',)], 'coding_frequency')
        self.assertEqual(alts[('A*03:01',)], 'coding_incomplete')
        self.assertIn('FREQUENCY_TIEBREAK',flags)
        self.assertEqual(decide(rows,[(0,0),(2,2)],freq)[0],(0,0))
        for partial in [{},{'A*02:01':.9}]:
            self.assertNotIn('FREQUENCY_TIEBREAK',decide(rows,pairs,partial)[2])
        self.assertNotIn('FREQUENCY_TIEBREAK',decide(rows,pairs,freq,True)[2])
        self.assertEqual(decide(rows,[(0,1),(1,2)],freq)[0],(0,1))

    def test_bad_frequency_table(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td)/'freq.tsv'
            for raw in ['A*01:01\tNaN','A*01:01\t1.9','A*01:01\t.2\nA*01:01\t.3']:
                p.write_text(raw)
                with self.assertRaises(ValueError):
                    frequencies(p)

    def test_mode_specific_spanning_windows_and_frequency_tie(self):
        rng = random.Random(80)
        dna = ''.join(rng.choices('ACTG',k=460))
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            archive = reference(d,[(n,dna,(140,320)) for n in ('A*01:01:01','A*02:01:01')])
            cli = [sys.executable,ROOT/'evapipe']
            subprocess.run([*cli,'index',archive,'-o',d/'idx'],check=True)
            fq = d/'reads'
            cmd = [*cli,'genotype','--fq',fq,'-i',d/'idx','-o',d/'out','-g','A']
            for flags in [[],['--cdna','--gdna']]:
                self.assertEqual(subprocess.run(cmd+flags,capture_output=True).returncode,2)
            freq = d/'freq'
            freq.write_text('allele\tfrequency\nA*01:01:01\t0.01\nA*02:01:01\t0.30\n')
            def run(mode,read,*flags):
                fq.write_text(''.join(f'@r{i}\n{read}\n+\n{"I"*len(read)}\n' for i in range(10)))
                p = subprocess.run([*cmd,mode,*flags],check=True,capture_output=True,text=True)
                with (d/'out/evapipe_calls.tsv').open() as src:
                    return next(csv.DictReader(src,delimiter='\t')),p.stderr
            spliced = dna[109:140]+dna[320:354]
            intron = dna[180:260]
            self.assertFalse(run('--gdna',spliced)[0]['allele_1'])
            self.assertFalse(run('--cdna',intron)[0]['allele_1'])
            self.assertEqual(run('--gdna',intron)[0]['score'],'100.0')
            row,err = run('--cdna',spliced,'--fields','4','--frequencies',freq)
            self.assertIn('FREQUENCY_TIEBREAK',err)
            self.assertIn('cDNA',err)
            self.assertEqual(row['allele_1'],'A*02:01:01')
            self.assertIn('A*01:01:01',(d/'out/alternative_calls.tsv').read_text())
