"""Rational check of the angle-window supplement at selected angles only."""
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm

def dot(x, y):
    return sum(a*b for a,b in zip(x,y))

def inverse_rows(T, J):
    n=len(J)
    M=[[F(T[i][j]) for j in J]+[F(i==j) for j in J] for i in J]
    for c in range(n):
        pivot=next((k for k in range(c,n) if M[k][c]),None)
        if pivot is None:
            return
        M[c],M[pivot]=M[pivot],M[c]
        M[c]=[x/M[c][c] for x in M[c]]
        for k in range(n):
            if k!=c and M[k][c]:
                M[k]=[x-M[k][c]*y for x,y in zip(M[k],M[c])]
    for row in M:
        m=lcm(*(x.denominator for x in row[n:]))
        eta=[0]*len(T)
        for j,x in zip(J,row[n:]):
            eta[j]=int(x*m)
        yield eta

def check(a,v):
    d=len(a)
    I=range(d)
    A=[[a[i]*v[j]-v[i]*a[j] for j in I] for i in I]
    B=[[dot(x,y) for y in A] for x in A]
    w=dot(a,a)*dot(v,v)-dot(a,v)**2
    assert w>0 and all(A[i][j] for i,j in combinations(I,2))
    N=max(F(B[i][i]+abs(B[i][j]),abs(A[i][j])) for i in I for j in I if i!=j)
    templates=[s for s in product((-1,0,1),repeat=d) if any(s)]
    assert all(dot(s,a) or dot(s,v) for s in templates)
    supports=[s for s in templates if sum(map(abs,s))>=2]
    def matrix(n):
        p,q=n.as_integer_ratio()
        D=p*p+w*q*q
        T=[[D*(i==j)+2*q*(p*A[i][j]-q*B[i][j]) for j in I] for i in I]
        assert all(dot(x,y)==D**2*(i==j) for i,x in enumerate(T) for j,y in enumerate(T))
        return T,D

    hits=[]
    for sign in (-1,1):
        T,D=matrix(sign*N)
        hits.extend((sign,s) for s in supports if sum(map(abs,s))==2
                    and max(abs(dot(r,s)) for r in T)<=D)
    assert hits
    for ratio in [F(1000001,1000000),F(2)]:
        for sign in (-1,1):
            T,D=matrix(sign*N*ratio)
            remaining=set(supports)
            for size in range(1,d+1):
                for J in combinations(I,size):
                    for eta in inverse_rows(T,J):
                        b=[dot(eta,col) for col in zip(*T)]
                        bound=D*sum(map(abs,eta))
                        def excludes(s):
                            terms=[x*y for x,y in zip(b,s)]
                            return (min(terms)>=0 or max(terms)<=0) and abs(sum(terms))>bound
                        remaining={s for s in remaining if not excludes(s)}
                if not remaining:
                    break
            assert not remaining,(a,v,ratio,sign,next(iter(remaining)))
    print(d,N,hits[0],4*len(supports))
    return 4*len(supports)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    total=sum(check([1]*d,[2**i for i in range(d)]) for d in range(2,8))
    total+=check([3,1,1,3,5],[1,2,4,8,16])
    total+=check([1]*6,[101,202,304,408,516,632])
    print('total',total)
