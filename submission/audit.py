"""Independent Cartesian angular and localized-perturbation diagnostics."""
from mpmath import mp
mp.dps=55
half=mp.mpf('0.5')
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mul(x,t):return tuple(a*t for a in x)
def add(x,y):return tuple(a+b for a,b in zip(x,y))

def spheroid(tau,order):
    # Start from a stretched unit sphere. Construct an orthonormal frame
    # directly, then intersect the quadratic surface along the two rays.
    stretch=1/mp.sqrt(1+tau)
    Q=lambda x:(x[0],x[1],x[2]*(1+tau))
    nodes,w=mp.gauss_quadrature(order,'legendre')
    zlist=[((z+1)/2,v/2) for z,v in zip(nodes,w)]
    angles=[(mp.cos(2*mp.pi*j/(2*order)),mp.sin(2*mp.pi*j/(2*order))) for j in range(2*order)]
    area=mean=same=mirror=diffuse=0
    for z,wz in zlist:
        x=(mp.sqrt(1-z*z),0,z*stretch)
        n=Q(x)
        norm=mp.sqrt(dot(n,n))
        n=mul(n,-1/norm)
        a=(n[2],0,-n[0])
        wt=wz*norm*stretch
        area+=wt
        mu=0
        def chord(v):
            length=-2*dot(Q(x),v)/dot(Q(v),v)
            y=add(x,mul(v,length))
            assert length>0 and abs(dot(y,Q(y))-1)<mp.mpf('1e-48')
            return length
        for c,wc in zlist:
            for cs,sn in angles:
                t=mul((a[0]*cs,sn,a[2]*cs),mp.sqrt(1-c*c))
                u=add(mul(n,c),t)
                v=add(mul(n,c),mul(t,-1))
                p,q=chord(u),chord(v)
                factor=2*c*wc/len(angles)
                mu+=factor*p
                same+=wt*factor*p*p
                mirror+=wt*factor*p*q
        diffuse+=wt*mu*mu
        mean+=wt*mu
    assert abs(mean-4*stretch/3)<mp.mpf('1e-37')
    prob=mp.mpf(233)/683
    return (same+prob*mirror+(1-prob)*diffuse)*area/(mean*mean)-2-(1+prob)/8

def main():
    expected=-mp.mpf(257)/71715
    x=mp.mpf('0.0001')
    for n in (9,12):
        pos,neg=spheroid(x,n),spheroid(-x,n)
        assert pos<0<neg
        c=(pos-neg)/(2*x**3)
        assert abs(c-expected)<mp.mpf('1e-9')
        print("Cartesian order",n,"central cubic",mp.nstr(c,12))
    for a in (8,16,32,64):
        b=mp.mpf(10)**(-a)
        # y = 20 b (exp(t)-1). Direct quadrature of the localized energy
        # after resolving the peak on the logarithmic scale.
        u=mp.log(1+2/(20*b))
        energy=mp.quad(lambda t:(1-mp.exp(-t))*(1-10*b*mp.expm1(t)),[0,u])
        ratio=energy/mp.log(1/b)
        assert 0<ratio<1 and (1-ratio)*mp.log(1/b)<5
        print("cap 10^-"+str(a),"energy ratio",mp.nstr(ratio,10))
if __name__=="__main__":main()
