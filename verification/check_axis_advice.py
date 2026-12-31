from math import comb,exp,log,cos
from numpy import arange, array
from scipy.linalg import expm
import numpy as np
n=8
for M in (1,4,16):
    L=max(1,n/M)
    rows=[]
    for k in range(n//2+1):
        d=n-2*k+1
        m=comb(n,k)-(comb(n,k-1) if k else 0)
        x=arange(1,d)
        a=np.diag(np.sqrt(x*(d-x)),1)
        rot=expm((a-a.T)/(2*M**.5))
        p=rot**2@np.exp(-k-arange(d))/(1+exp(-1))**n
        assert abs(p@arange(d)/p.sum() - ((d-1)/2*(1-cos(M**-.5)) +
                cos(M**-.5)*(np.exp(-arange(d))@arange(d))/np.exp(-arange(d)).sum()))<1e-10
        for l in range(d):
            rows.extend([(k+2*log(1+l/L),k,l,p[l])]*m)
    assert len(rows)==2**n
    assert abs(sum(a[-1] for a in rows)-1)<1e-12
    energy=sum(x[-1]*e for x,e in zip(sorted(rows),sorted(i.bit_count() for i in range(2**n))))
    assert energy>=n/(1+exp(1))-1e-10
    print(M,round(energy,6))
