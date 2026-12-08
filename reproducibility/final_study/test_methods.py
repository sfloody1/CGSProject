import unittest
import numpy as np
from final_study.methods import train,select,encode_vectorized,bpe,DNA

class MethodsTests(unittest.TestCase):
    def test_reference_record_boundary(self):
        from final_study.methods import fasta
        from pathlib import Path
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'two.fasta';p.write_text('>a\nACG\n>b\nTAA\n')
            with self.assertRaises(ValueError):fasta(p)
    def test_manual_training(self):
        self.assertEqual(train(['AAAA'],1),[('A','A')])
        self.assertEqual(train(['A','A'],3),[])
        self.assertEqual(train(['ANAA'],1),[])
        self.assertEqual(train(['ACAC','GTGT'],1),[('A','C')])
    def test_manual_encode(self):
        self.assertEqual(encode_vectorized('AAAAA',[('A','A')]),[(0,'AA'),(2,'AA'),(4,'A')])
        self.assertEqual(encode_vectorized('AAANAAA',[('A','A')]),[(0,'AA'),(2,'A'),(4,'AA'),(6,'A')])
        self.assertEqual(encode_vectorized('uut',[('T','T')]),[(0,'TT'),(2,'T')])
    def test_random_oracle(self):
        rng=np.random.default_rng(61723)
        for trial in range(50):
            corpus=[''.join(rng.choice(list('ACGTN'),size=300)) for _ in range(2)]
            merges=train(corpus,64)
            for _ in range(4):
                s=''.join(rng.choice(list('ACGTN'),size=200))
                expected=[(p,x) for p,x in bpe.encode(s,merges) if set(x)<=DNA]
                self.assertEqual(encode_vectorized(s,merges),expected)
    def test_dense_oracle(self):
        rng=np.random.default_rng(761)
        corpus=[''.join(rng.choice(list('ACGT'),size=3000))]
        merges=train(corpus,256)
        for s in corpus+[''.join(rng.choice(list('ACGT'),size=1000)), 'A'*101, 'AC'*200]:
            self.assertEqual(encode_vectorized(s,merges),bpe.encode(s,merges))
    def test_invalid_spans(self):
        for cfg in [dict(method='minimizer',k=3,w=2),dict(method='syncmer',k=3,s=2,t=0)]:
            seq='ACGTANACGT'
            a=select(seq,cfg)
            self.assertEqual(a,select(seq,cfg))
            self.assertTrue(all(seq[p:p+len(s)]==s and 'N' not in s for p,s in a))
            self.assertEqual(select('',cfg),[])
    def test_fragment_independence(self):
        cfg=dict(method='minimizer',k=3,w=3)
        self.assertEqual(select('AAA',cfg),[])
        self.assertNotEqual(select('AAAAAA',cfg),[])
    def test_json_model_adapter(self):
        import json,tempfile
        from pathlib import Path
        from final_study.run import get_model
        with tempfile.TemporaryDirectory() as d:
            Path(d,'fixture.json').write_text(json.dumps([['A','A']]))
            model=get_model(d,dict(method='bpe',model_hash='fixture'))
            self.assertEqual(select('AAAA',dict(method='bpe'),model),[(0,'AA'),(2,'AA')])

if __name__=='__main__': unittest.main()
