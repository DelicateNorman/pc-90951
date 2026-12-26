"""Exact expansions and directional certificate. No third-party imports."""
from fractions import Fraction as F
from math import comb, factorial as fac
from itertools import product

def choose(x,k):
    out=F(1)
    for j in range(k):out*=F(x-j,j+1)
    return out

def azi(n): # cos(phi)^(2n)
    return F(comb(2*n,n),4**n)
def wall(i,j): # int z^(2i)(1-z^2)^j dz
    return sum(F((-1)**l*comb(j,l),2*i+2*l+1) for l in range(j+1))
def direction(i,j,m): # E[c^(2i+m)(1-c^2)^j cos(phi)^(2j)]
    return azi(j)*sum(F(2*(-1)**l*comb(j,l),2*i+2*l+m+2) for l in range(j+1))
def convolution(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c

def spheroid(modes):
    # Modes are tuples (sign, azimuth group). For diffuse redraw
    # the groups are independent. For a reflection they coincide.
    moments=[F(0)]*4
    same=modes[0][1]==modes[1][1]
    for k,l in product(range(4),repeat=2):
        if k+l>3:continue
        # Expand two geometric denominators. Their terms are
        # (-tau)^k U1^(2k), (-tau)^l U2^(2l).
        for a,b in product(range(2*k+1),range(2*l+1)):
            if (a+b)%2 or (not same and a%2):continue
            j=(a+b)//2;i=k+l-j
            coeff=4*(-1)**(k+l)*comb(2*k,a)*comb(2*l,b)
            coeff*=modes[0][0]**a*modes[1][0]**b
            if same:
                coeff*=direction(i,j,2)
            else:
                coeff*=direction(k-a//2,a//2,1)*direction(l-b//2,b//2,1)
            # w^3 from the two numerators and surface measure.
            for r in range(i+1):
                for s in range(4-k-l-r):
                    moments[k+l+r+s]+=coeff*comb(i,r)*choose(F(3,2)-k-l,s)*wall(i+s,j)
    scale=[F(9,16)*choose(F(1,2),j)/(2*j+1) for j in range(4)]
    return convolution(scale,moments)[:4]

def cubic():
    marginal=spheroid(((1,0),(1,0)))
    mirror=spheroid(((1,0),(-1,0)))
    diffuse=spheroid(((1,0),(1,1)))
    assert marginal==[F(9,8),0,F(1,40),-F(3,140)]
    assert mirror==[F(9,8),0,-F(3,40),F(23,420)]
    assert diffuse==[1,0,F(1,1125),-F(2,1575)]
    for p in [0,F(1,4),F(233,683),1]:
        v=[a+p*b+(1-p)*c for a,b,c in zip(marginal,mirror,diffuse)]
        assert v==[2+(1+p)*F(1,8),0,F(233-683*p,9000),F(353*p-143,6300)]
        print("p",p,"second",v[2],"third",v[3])
        if p==F(233,683):
            assert v[2]==0 and v[3]==F(-257,71715)
            assert marginal[2]+p*mirror[2]+(1-p)*marginal[2]!=0

def certificate():
    coeff=[-F(3,10),F(8,5),-3,-F(1,2),F(26,5)]
    twice=sum(2*F(v,2*i+1) for i,v in enumerate(coeff))
    assert twice==F(88,315)
    def moment(i,j): # h^(2i)(1-h^2)^j E[c^(2i) t1^(2j)]
        val=F(fac(i)*fac(j),fac(i+j+1))*azi(j)
        return [F(0)]*(2*i)+[val*(-1)**(s//2)*comb(j,s//2) if s%2==0 else F(0)
                                for s in range(2*j+1)]
    def add(x,y,scale):
        for i,a in enumerate(y):x[i]+=scale*a
    def average(x):
        out=[F(0)]*(2*len(x)-1)
        for i,v in enumerate(x):
            for j in range(i+1):
                add(out,moment(i-j,j),v*comb(2*i,2*j))
        return out
    m=average(coeff)
    norm=[F(0)]*17
    add(norm,m,2)
    add(norm,average(convolution(coeff,coeff)),F(4,5))
    add(norm,convolution(m,m),-F(3,10))
    # Expand the two odd parts directly, before taking conditional average.
    for i,vi in enumerate(coeff):
        for j,vj in enumerate(coeff):
            for a in range(1,2*i+1,2):
                for b in range(1,2*j+1,2):
                    t=(a+b)//2
                    add(norm,moment(i+j-t,t),F(8,15)*vi*vj*comb(2*i,a)*comb(2*j,b))
    assert norm[0]==F(11789,163840)
    def bound(poly,threshold):
        assert len(poly)==16
        checks=[]
        for b in (0,1):
            a=[sum(poly[j]*comb(j,i)*b**(j-i)/2**j for j in range(i,16))
               for i in range(16)]
            checks.extend(sum(a[j]*comb(i,j)/comb(15,j) for j in range(i+1))
                          for i in range(16))
        if max(checks)>threshold:raise ValueError('coefficient bound fails')
        return max(checks)
    slope=F(61,40)
    result=bound(norm[1:],slope)
    assert result==F(35786216136259,23482368000000)
    gap=twice-norm[0]-slope/30-F(5,32)
    assert gap==F(16897,51609600)
    print("largest Bernstein coefficient",result,"diameter margin",gap)
    for change,limit in [(0,F(3,2)),(F(1,50),slope)]:
        bad=norm[1:]
        bad[0]+=change
        try:bound(bad,limit)
        except ValueError:pass
        else:raise AssertionError("bad certificate accepted")
    print("two invalid Bernstein certificates rejected")

def spectral():
    # Directly expand P_j(2z^2-1) via the terminating hypergeometric
    # expression. Divide 1-P_j by 1-z term by term, then integrate.
    H=F(0)
    for j in range(1,55):
        H+=F(1,j)
        T=-4*sum((-1)**i*comb(j,i)*comb(j+i,i)*wall(0,i-1) for i in range(1,j+1))
        assert T<=16*H
        if j<=4:assert T==[0,8,8,F(32,3),F(32,3)][j]
        lam=j*(j+1)
        f=F(9,16)*(lam+2-4*H)
        g=F(9,16)*(F(2,2*j+1)-F(2,3))**2
        d=F(9,32)*(4*lam-16+T)
        for p in (F(1,4),F(233,683)):
            q=(1+p)*f+(1-p)*g-p*d
            assert (q==0 if j==1 or (j==2 and p==F(233,683)) else q>0)
    print("Legendre and spectral checks through degree",j)

if __name__=='__main__':
    cubic()
    spectral()
    certificate()
