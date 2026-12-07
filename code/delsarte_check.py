"""Delsarte LP check in J(v,k) for every parameter set in the screen logs: forced inner distribution a
(n_j column plus the block itself), aQ_j via Eberlein polynomials, exact. usage: python delsarte_check.py logs/*.tsv"""
import csv,sys
from fractions import Fraction as F
from math import comb
seen=set()
for f in sys.argv[1:]:
  for z in csv.DictReader(open(f),delimiter='\t'):
    if not z['v'] or z['v'].startswith('#'): continue
    v,k,b=int(z['v']),int(z['k']),int(z['b'])
    a={int(p.split(':')[0]):int(p.split(':')[1]) for p in z['n_j'].split(',')}
    key=(v,k,b,tuple(sorted(a.items())))
    if key in seen: continue
    seen.add(key)
    a[k]=a.get(k,0)+1
    assert sum(a.values())==b,(v,k,b)
    # distances d=k-x; Eberlein
    E=lambda i,j: sum((-1)**h*comb(j,h)*comb(k-j,i-h)*comb(v-k-j,i-h) for h in range(i+1))
    kk=lambda i: comb(k,i)*comb(v-k,i)
    m=lambda j: comb(v,j)-(comb(v,j-1) if j else 0)
    aQ=[sum(F(c*m(j)*E(k-x,j),kk(k-x)) for x,c in a.items()) for j in range(min(k,v-k)+1)]
    neg=[(j,float(t)) for j,t in enumerate(aQ) if t<0]
    zero=[j for j,t in enumerate(aQ) if t==0]
    print(v,k,b,z['srg'],'zeros',zero[:8],'NEG' if neg else 'ok',neg[:3])
