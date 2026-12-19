"""Separate tensor Newton-Cotes evaluation of the cell majorant and negative controls."""
import math
from itertools import product
import numpy as np
import enclose as e
def audit(i,j):
    U=9/11
    p=(i+1)/48
    g=1-(i/48)**2
    w=U*p
    Q=j/48
    d=1-U*U
    C=g/(1-U)-(1+U)/U*Q**2
    assert C>=0
    t=np.concatenate([np.linspace(0.,2.,49),*[np.linspace(a,2*a,13)[1:] for a in [2,4,8]]])
    y=np.linspace(-1,1,49)
    dr=np.diff(t)[:,None]
    delta=(dr**2+48**-2)/4
    vals={}
    for a,b,c in product([0,1],repeat=3):
        r=t[a:a+84,None]
        v=y[None,b:b+48]
        q=Q+c/48
        z=r*v+q
        s=r*r*(1-v*v)+z*z-delta
        H=g+d*s
        D=(s+1-2*w*z)*(s+1+2*w*z)
        vals[a,b,c]=(np.abs(z),1/(H*D))
    def integrate(h):
        # Boole for degree four in r, Simpson for degree two in y.
        s=0.
        for x,k in enumerate([7,32,12,32,7]):
            r=t[:-1,None]+dr*x/4
            for y,l in enumerate([1,4,1]):
                a0=b0=0.
                for (a,b,c),(A,B) in vals.items():
                    u=(x/4 if a else 1-x/4)*(y/2 if b else 1-y/2)*(h if c else 1-h)
                    a0+=u*A;b0+=u*B
                s+=k*l*np.sum(dr/24*(r*r+C)*a0*b0)/(90*6)
        return s
    L,M,R=[integrate(t) for t in (0,.5,1)]
    core=max(L,R,2*M-(L+R)/2)
    tail=1/((1-U)*((16-Q-1/48)**2-max(4*w*w-2,0)))
    f=2*w*math.sqrt(1-w*w) if 2*w*w<1 else 1
    ans=(f/3.1415926*(core+tail))**2
    v=float(e.bound(48,i,j,2,2))
    assert abs(v-ans)<2e-13,(i,j,ans,v)
    print(i,j,'square difference',abs(v-ans))
for t in [(0,0),(0,75),(22,44),(29,0),(37,16),(38,16),(39,17),(47,0),(47,15)]:
    audit(*t)
assert e.bound(48,47,16,2,2)==0
# A coarse grid should not be accepted just for being cheap.
assert e.bound(8,6,2,2,2)>1
# The same construction at mass ratio 5.5 loses the margin.
e.a,e.b=11,13
e.U=e.F(11,13)
e.d=1-e.U**2
assert e.bound(48,38,17,2,2)>1
print("boundary, coarse and high-mass controls passed")
