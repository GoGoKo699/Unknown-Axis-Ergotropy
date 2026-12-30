"""Verify isotropic slot populations and count passive ranks (NumPy)."""
from math import comb, log, exp, sqrt, erf, erfc, sinh, pi
from statistics import NormalDist
import numpy as np

rng=np.random.default_rng(307)
for d,m in [(2,2),(3,5),(5,11)]:
    rows=[]
    for a in range(d):
        for s in range(m):
            b=np.zeros((d,m),complex)
            for j in range(d):
                b[j,(j+s)%m]=np.exp(2j*pi*a*j/d)/sqrt(d)
            rows.append(b.ravel())
    M=np.array(rows)
    np.testing.assert_allclose(M@M.conj().T,np.eye(d*m),atol=1e-12)
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    rho=A@A.conj().T
    rho=rho/np.trace(rho)
    output=M.conj()@np.kron(rho,np.eye(m)/m)@M.T
    np.testing.assert_allclose(np.diag(output),1/(d*m),atol=1e-12,rtol=0)

def regret(n,beta):
    q=1/(1+exp(beta))
    index=0
    space=1
    weight=0.
    energy=0.
    # Sector ranks can exceed double precision. Sum each occupied
    # intersection using log population and the exact integer count.
    for k in range(n//2+1):
        d=n+1-2*k
        m=comb(n,k)-(comb(n,k-1) if k else 0)
        remain=m*d
        logprob=k*log(q)+(n-k)*log(1-q)
        logprob+=log((1-exp(-beta*d))/(1-exp(-beta))/d)
        while remain:
            count=min(space,remain)
            mass=exp(log(count)+logprob)
            weight+=mass
            energy+=mass*index
            remain-=count
            space-=count
            if space==0:
                index+=1
                space=comb(n,index) if index<=n else 0
    assert index==n+1 and abs(weight-1)<1e-10
    return energy-n*q

for n in [64,256,1024,2048]:
    value=regret(n,1)
    print(n,'regret',round(value,5),'minus log(n)',round(value-log(n),5))
    assert -1.8<value-log(n)<-1.3

b=2.
normal=NormalDist()
def integrand(y):
    tail=erfc(y/sqrt(2))+sqrt(2/pi)*y*exp(-y*y/2)
    density=sqrt(2/pi)*y*y*exp(-y*y/2)
    return exp(-b*b/8)*sinh(b*y/2)/(b*y/2)*normal.inv_cdf(tail)*density
limit=b/4+.5*sum(integrand((i+.5)/1000) for i in range(10000))/1000
value=regret(1024,b/32)/32
print('Weak polarization:',value,'limiting quadrature:',limit)
assert abs(value-limit)<.01
