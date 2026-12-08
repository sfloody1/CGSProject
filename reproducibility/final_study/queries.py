"""Paired source families; final outcomes never enter query construction."""
import hashlib,json
from pathlib import Path
import numpy as np

def make_families(reference,region,n,seed,max_length=500):
    lo,hi=region
    if lo<0 or hi>len(reference) or hi-lo<max_length: raise ValueError('Invalid source region')
    if max_length<1 or n<0: raise ValueError('Invalid sample dimensions')
    longest=run=0
    for base in reference[lo:hi]:
        run=run+1 if base in 'ACGT' else 0
        longest=max(longest,run)
        if longest>=max_length:break
    if longest<max_length:raise ValueError('No eligible callable source interval')
    rng=np.random.Generator(np.random.PCG64(seed))
    out=[]
    for family in range(n):
        while True:
            start=int(rng.integers(lo,hi-max_length+1))
            source=reference[start:start+max_length]
            if set(source)<=set('ACGT'):break
        # Shared uniforms across rates create nested substitution masks. The
        # alternative base is fixed within a family, always unlike ancestral base.
        uniforms=rng.random(max_length)
        choices=rng.integers(0,3,size=max_length)
        alternatives=''.join([x for x in 'ACGT' if x!=b][int(c)] for b,c in zip(source,choices))
        out.append(dict(family_id=family,source_start=start,source=source,
                        substitution_uniforms=uniforms.tolist(),alternative_bases=alternatives))
    return out

def instance(family,length,p):
    if not 0<=p<=1 or length<0 or length>len(family['source']):raise ValueError('Invalid query condition')
    source=family['source'][:length]
    changed=[i for i in range(length) if family['substitution_uniforms'][i]<p]
    query=list(source)
    for i in changed:query[i]=family['alternative_bases'][i]
    return ''.join(query),changed

def save_families(path,families):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('w') as f:
        for x in families:f.write(json.dumps(x,sort_keys=True,separators=(',',':'))+'\n')
    return hashlib.sha256(path.read_bytes()).hexdigest()
