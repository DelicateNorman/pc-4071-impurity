"""Uniform normalized contact bound.  All certificate comparisons are rational."""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
assert __debug__
# U = a/b controls u = alpha/(1+alpha)
a,b=9,11
U=F(a,b)
d=1-U**2
S=10**18
PI_LO=F(31415926,10000000)
def ceildiv(x,y):
    assert y>0
    return -((-x)//y)

def bound(D,I,Q,radstep,ystep):
    # p in [I,I+1]/D, q in [Q,Q+1]/D. All radial and angular endpoints also /D.
    P=I+1
    G=D**2-I**2
    L=a*(b-a)
    C=a*b*G-(a+b)*(b-a)*Q**2
    if C<0:return F(0)
    w=U*P/D
    pref2=min(w*w,F(1,2))
    pref2=4*pref2*(1-pref2)
    y0=16-F(Q+1,D)
    assert y0>10
    tail=1/((1-U)*(y0**2-max(0,4*w*w-2)))
    assert D%(2*radstep)==0 and 2*D%ystep==0
    edges=list(range(0,2*D,radstep))
    for i in [2,4,8]:
        edges+=list(range(i*D,2*i*D,2*i*radstep))
    edges.append(16*D)
    # Accumulate four endpoint products; the two mixed terms will be averaged.
    sums=[0,0,0,0]
    Xscale=4*D**3
    factor=S*Xscale**3*b**4
    def vertex(R,Y,T,h):
        Z=R*Y+D*T
        X=4*D*(R**2+T**2)+8*R*Y*T-D*(h**2+1)
        H=4*D*b*b*G+(b*b-a*a)*X
        A=b*(Xscale+X)
        B=8*a*P*Z
        assert H>0 and A>abs(B)
        V=ceildiv(factor,H*(A*A-B*B))
        return V,abs(Z)
    for R,R1 in zip(edges,edges[1:]):
        h=R1-R
        # 60 L D^2 times the integrals of L_i L_k (r^2 + C/(L D^2))
        X=L*(20*R*R+10*R*h+2*h*h)+20*C
        Y=L*(10*R*R+10*R*h+3*h*h)+10*C
        Z=L*(20*R*R+30*R*h+12*h*h)+20*C
        def strip(t):
            return [vertex(r,t,q,h) for q in (Q,Q+1) for r in (R,R1)]
        left=strip(-D)
        for t in range(-D+ystep,D+1,ystep):
            right=strip(t)
            # For the inverse denominator at a specified q endpoint, fold in
            # the angular Gram matrix 6 int L_j L_l = [[2,1],[1,2]].
            for i in (0,2):
                lo,hi=left[i][0],right[i][0]
                lo1,hi1=left[i+1][0],right[i+1][0]
                A,B=2*lo+hi,lo+2*hi
                M,N=2*lo1+hi1,lo1+2*hi1
                c0,c1=X*A+Y*M,X*B+Y*N
                c2,c3=Y*A+Z*M,Y*B+Z*N
                for k in (0,2):
                    sums[i+k//2]+=h*(c0*left[k][1]+c1*right[k][1]+
                                      c2*left[k+1][1]+c3*right[k+1][1])
            left=right
    top=max(2*sums[0],sums[1]+sums[2],2*sums[3])
    core=F(top*ystep,2*360*L*D**6*S)
    return pref2*((core+tail)/PI_LO)**2

def run(D):
    assert D==48 and U==F(9,11) and d==1-U**2
    top=F(0)
    who=None
    counts=Counter()
    for i in range(D):
        for j in range(2*D):
            if j*j*d>U*(D*D-i*i):continue
            v=bound(D,i,j,2,2)
            counts['tried']+=1
            if v>top:
                top=v;who=i,j
        if i%8==7:print('row',i,'peak ppm',isqrt(top.numerator*10**12//top.denominator),who,flush=True)
    print('max squared',top,'at',who,counts)
    assert counts['tried']==2908 and who==(38,16)
    assert top<F(956,1000)**2
    print('All boxes: relative cost < 0.956 for alpha <= 9/2')
if __name__=='__main__':run(48)
