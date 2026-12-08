import itertools,unittest
from final_study.methods import select
from minimizer import _hash64
from syncmer import syncmers

def rank(x):
 code=0
 for b in x:code=code*4+'ACGT'.index(b)
 return _hash64(code,(1<<(2*len(x)))-1)
class ClosedTests(unittest.TestCase):
 def test_exact_scalar_oracle_and_gap(self):
  for word in itertools.product('ACGT',repeat=6):
   seq=''.join(word);k=4;s=2
   expected=[]
   for p in range(len(seq)-k+1):
    sub=seq[p:p+k];values=[rank(sub[j:j+s]) for j in range(k-s+1)]
    t=min(range(len(values)),key=values.__getitem__)
    if t in (0,k-s):expected.append((p,sub))
   actual=select(seq,dict(method='closed_syncmer',k=k,s=s,t=0))
   self.assertEqual(actual,expected)
   starts=[p for p,_ in actual]
   self.assertTrue(all(b-a<=k-s for a,b in zip(starts,starts[1:])))
   for a in range(len(seq)-k+1-(k-s)+1):
    self.assertTrue(any(a<=p<a+k-s for p in starts))
 def test_canonical_counterexample(self):
  seq='ACAT';k=3;s=1
  canonical=sorted(set(syncmers(seq,k,s,0,True))|set(syncmers(seq,k,s,k-s,True)))
  self.assertEqual(canonical,[])
  self.assertEqual([p for p,_ in select(seq,dict(method='closed_syncmer',k=k,s=s))],[1])
 def test_ambiguous_boundaries(self):
  seq='ACATNACAT';seeds=select(seq,dict(method='closed_syncmer',k=3,s=1))
  self.assertEqual([p for p,_ in seeds],[1,6])
if __name__=='__main__':unittest.main()
