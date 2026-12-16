"""Checks for Cyclic-Clifford-Orbits.pdf. Python standard library.
Written by ChatGPT for the FatManLean project. Python 3.9 or newer.
"""
from math import comb, factorial, gcd, prod
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
import sys
if not __debug__: raise RuntimeError("Enable assertions.")

def all_pairs(n):
    assert n>=0 and n%2==0
    return prod(range(1,n,2))

def incl(s):
    a=[1]
    for l in s:
        b=[0]*(len(a)+l//2)
        for i,v in enumerate(a):
            for j in range(l//2+1):
                b[i+j]+=v*(-1)**j*comb(l,2*j)*all_pairs(2*j)
        a=b
    return sum(v*all_pairs(sum(s)-2*i) for i,v in enumerate(a))

@lru_cache(None)
def rec(s):
    # Pair one prescribed stub of the largest group with a stub
    # of another group. Sort remaining sizes to merge subproblems.
    if not s:return 1
    if s[-1]>sum(s[:-1]):return 0
    ans=0
    for i,c in enumerate(s[:-1]):
        a=list(s)
        a[-1]-=1
        a[i]-=1
        ans+=c*rec(tuple(sorted(x for x in a if x>0)))
    return ans

def pair_count(s):
    t=tuple(sorted(i for i in s if i))
    a=incl(t)
    assert a==rec(t),(s,a,rec(t))
    return a

MEAN=[0,32,634,10200,121000,800000]
SD=[69,4108,215000,9600000,320000000,6100000000]

def factor(d):
    p=2
    while p*p<=d:
        if d%p==0:
            k=0
            while d%p==0:
                k+=1
                d//=p
            yield p,k
        p=3 if p==2 else p+2
    if d>1:yield d,1

def local(p,k):
    # Count over Smith types, cross-check by a closed formula.
    L=sum((1 if j==0 else p**j+p**(j-1))*p**b
          for b in range(k+1) for j in range(k-b+1))
    assert L==1+sum((i+1)*p**i+i*p**(i-1) for i in range(1,k+1))
    return L

def threshold(d):
    if d<4: raise ValueError("Use d >= 4")
    facts=list(factor(d))
    p=facts[0][0]
    B=prod(local(p,k) for p,k in facts)
    a=d//max(gcd(2,d),gcd(3,d))
    assert a>=2
    target=(400*(B-1))**2
    n=1
    def rank(n):return min(a**n,p**(2*n)-1)
    while rank(n)<target:n+=1
    assert rank(n-1)<target<=rank(n)
    return B,n


from math import isqrt
def C(b):
    return prod((e+1)*p**e-e*p**(e-1) for p,e in factor(b))
def B(b):return prod(local(p,e) for p,e in factor(b))
def summatory():
    for p in (2,3,5,7,11,17):
        for a in range(1,16):
            assert sum(C(p**min(i,j)) for i in range(a+1) for j in range(a+1))==local(p,a)
    for b in range(1,4097):
        div=[i for i in range(1,b+1) if b%i==0]
        assert sum(C(gcd(i,j)) for i in div for j in div)==B(b)
        assert C(b)<=b*b and C(b)**2<=4*b**3
    # For p>=11 the geometric majorant works from a=1. For p>=2
    # from a=11 it works and successive ratios of (a+1)/p^(a/2) fall.
    assert (2*12)**2<11*10**2 and (3*12)**2<2**11
    prodmax=prod(max(F(local(p,a)**2,p**(3*a)) for a in range(11)) for p in (2,3,5,7))
    assert prodmax<25
    print('Pair-count identities through 4096. Product of local maxima squared',prodmax,'<25 PASS')
    lim=isqrt(16*2**17)
    bad=[d for d in range(4,lim+1) if threshold(d)[1]>28]
    assert bad==[6] and 2**14>400*B(3)
    print('4 through',lim,'base test exceptions',bad,'separate compressed dimension inequality PASS')
    # The group-theoretic compression is an argument in the text.
    r=F(1,2)+sum(F(2,400)**k*(MEAN[k]+F(SD[k],400)) for k in range(6))
    assert r==F(1175089,1280000) and r<F(93,100)
    assert r+F(4,160000)<1
    print('One-group normalized expectation bound',r,'PASS')

def stars():
    for degrees,mean,sd in [((1,2,3),(0,2,2),(6,6,6)),((2,4,6),MEAN,SD)]:
        for k in range(1,max(degrees)+1):
            cnt=0
            for a in product(degrees,repeat=k+1):
                if a[0]<k:continue
                cnt+=1
                u=(a[0]-k,)+tuple(x-1 for x in a[1:])
                e=pair_count(u) if sum(u)%2==0 else 0
                v=pair_count(u+u)-e*e
                c2=F(comb(a[0],k)**2,prod(factorial(l) for l in a))
                if k==1:assert c2*e*e==int(a[0]==a[1])
                else:
                    # In the pure lift at most two degrees per ordinary group.
                    loss=2**(k+1) if degrees[0]==2 else 1
                    assert c2*e*e*loss<=mean[k-1]**2
                assert c2*v<=sd[k-1]**2
            print('Wick',degrees,'s',k,'ordered tuples',cnt,'PASS')

def upper(x):
    # Square root rounded UP to a rational using the integer square root.
    r=10**24
    y=F(isqrt(x.numerator*r*r//x.denominator)+1,r)
    assert y*y>x
    return y
def low():
    # At h=2 no mixed quadratics. The powers used at h>=3 are
    # decreasing even after multiplication by h^(15/2).
    for h in (2,3):
        m=2*h*h*upper(F(h))
        u=F(2,2**28) if h==2 else F(32,h**25)
        b=4*m*6*upper(u)+8*((4*m)**2+(4*m)**3)*u
        # Strict rational upper bounds used in Section 9, before display rounding.
        limit={2:29084,3:5190}[h]
        assert b<F(limit,10**6)<F(3,100)
        print('Section 9 h=%d error majorant < 0.%06d PASS'%(h,limit))
        assert m*6*upper(u)<F(1,100)
    tail=2*prod(range(1,32,2))*2**15* F(1,16**32) * 2
    assert tail<F(1,1000)
    assert 32**2<=4**5 and 363**4<3**23
    fail=16*(F(1,4**5)+F(1,4*4**4))
    assert fail<F(1,25)
    # A new stack changes by at most 2*k^(5/4)*k^-9 in operator
    # norm. For the Gram keep entrywise movement <= 5*k^-9.
    assert 2*4**2*2*(F(1,4**5)+F(5,4**9))<F(1,10)
    print('Low-stage correction, matrix tail, Gram constants PASS')
def lift():
    # n>=28, l=w-1>=2, d>=4*l^(17/2), d<4*w^(17/2).
    # Check sufficient power comparisons at their worst endpoints.
    assert 46*3**14 < 3**24
    assert 46*3**56 < 3**60
    # j>=w^(5/2), op <=46*j^(-24); use total mixed <=48*j^(-24)
    assert 48*3**56<3**60 and 48*3**14<3**24
    # For W: 2*l^(2n+1)*D^(-1/2); for charge <=3:
    # 2*l^(n+1/2)*(3/d)^(n/2). Compare even against w^(-2n).
    assert 2*3**56*2**57 < (4**14*2**119)
    assert 2*3**56*2**29*3**14 < (4**14*2**119)
    assert 4*2**57<4**14*2**119//1000
    # n=28 w=3. m*delta, q*sqrt(delta), P*sqrt(eta)
    # all decrease with w. Upper bound m by 2 B(d).
    mdelta=160*upper(upper(F(3**3)))*F(1,3**16)
    qdelta=4*9*upper(F(3))*upper(F(2,3**28))
    pp=(1+F(2,57))*F(1,4**7)*upper(F(1,2**7))
    S=mdelta+qdelta+pp
    W=upper(mdelta)+upper(qdelta)+pp
    assert S<F(33,10**6) and W<F(73,10000)
    E=sum(b*(4*S)**k+a*(4*W)**k for k,(b,a) in enumerate(zip(SD,MEAN),1))
    assert E<F(60796,10**6)<F(63,1000)
    print('Section 15 w=3 n=28 error majorant < 0.060796 PASS')
    assert 3*E+F(1,4)+2*F(4,25)<1
    print('Pure lift, S < 33/1000000, W < 73/10000, E < 63/1000 PASS')
    print('Total exclusion probability <',3*F(63,1000)+F(1,4)+2*F(4,25),'PASS')


def review():
    import hashlib, pathlib, subprocess, tempfile
    root=pathlib.Path(__file__).resolve().parent
    for line in (root/'SHA256SUMS.txt').read_text().splitlines():
        digest,name=line.split('  ',1)
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:
            raise SystemExit('Hash mismatch: '+name)
    output=subprocess.check_output([sys.executable,'-B',str(root/'verify.py')],text=True)
    with tempfile.TemporaryDirectory() as d:
        for n in ['pairs','split']:
            binary=pathlib.Path(d)/n
            subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra',str(root/(n+'.cpp')),'-o',str(binary)],check=True)
            output+=subprocess.check_output([str(binary)],text=True)
    if output!=(root/'checks.txt').read_text():
        print(output)
        raise SystemExit('Output differs from checks.txt')
    print('SHA-256 inventory and all three programs matched. The general proof still needs review.')

if __name__=='__main__':
    if sys.argv[1:]==['--replay']:review()
    elif len(sys.argv)==1:
        summatory(); stars(); low(); lift()
    else:raise SystemExit('Usage: python3 -B verify.py [--replay]')
