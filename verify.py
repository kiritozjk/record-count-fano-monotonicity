from fractions import Fraction as F
from math import comb
c=lambda j:F(comb(2*j,j),4**j)
a=lambda j:(2*j+1)*c(j)
count=0
for N in range(2,33):
    for i in range(9):
        t=F(i,8);p=1-t
        probs=[comb(N,j)*t**j*p**(N-j) for j in range(N+1)]
        law=[sum(probs[j]*F(comb(2*j-m+1,j),2**(2*j-m+1)) for j in range(m-1,N+1)) for m in range(1,N+2)]
        assert sum(law)==1
        mu=sum(m*v for m,v in enumerate(law,1))
        second=sum(m*m*v for m,v in enumerate(law,1))
        assert mu==sum(v*a(j) for j,v in enumerate(probs))
        assert second==2*(1+N*t)-mu
        K=[comb(N-1,k)*t**k*p**(N-1-k) for k in range(N)]
        y=sum(v*c(k+1) for k,v in enumerate(K))
        Ew=sum(k*v*c(k+1) for k,v in enumerate(K))/y
        Efrac=sum(F(k,2*k+1)*v*c(k+1) for k,v in enumerate(K))/y
        x=(N-1)*t
        assert mu/y==2+2*Ew+t and x-Ew==(1-t)*Efrac
        D=2*mu/y-2*(1+N*t)-mu*mu
        assert D==2+2*x-4*(1-t)*Efrac-mu*mu
        assert D>=F(1,4)
        count+=1
mu=a(3);der=3*c(3)
assert F(6)/(mu-1)-6*der/(mu-1)**2-der==F(729,5776)
p=F(1,6)
assert (1-p*p)/(2*(3-p))==F(35,204)>F(1,6)
for N,v in [(4,F(359,16384)),(5,F(16903,65536)),(6,F(560487,1048576))]:
    assert 2*N+4-(a(N)+1)**2==v
print('Exact mixture/derivative checks:',count)
print('One-step counterexample, N=3 derivative and three endpoint values passed.')
