import unittest
from final_study.queries import make_families,instance
class QueryTests(unittest.TestCase):
 def test_invalid_regions(self):
  with self.assertRaises(ValueError):make_families('N'*600,[0,600],1,42)
  with self.assertRaises(ValueError):make_families('A'*600,[-1,600],1,42)
 def test_paired_nested(self):
  a=make_families('ACGT'*1000,[1000,4000],4,29387)
  self.assertEqual(a,make_families('ACGT'*1000,[1000,4000],4,29387))
  for f in a:
   self.assertTrue(1000<=f['source_start']<=3500)
   self.assertEqual(instance(f,500,0)[0],f['source'])
   for p in (0,.005,.04,.1,.2):
    full,ev=instance(f,500,p)
    self.assertEqual(instance(f,25,p)[0],full[:25])
    self.assertEqual(sum(a!=b for a,b in zip(full,f['source'])),len(ev))
   self.assertTrue(set(instance(f,500,.04)[1])<=set(instance(f,500,.2)[1]))
if __name__=='__main__':unittest.main()
