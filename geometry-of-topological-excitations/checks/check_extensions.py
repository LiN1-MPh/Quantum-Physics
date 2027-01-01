"""Exercise the prime-index proof for small finite quadratic groups, with exact
phases in Q/Z. No external dependencies. Run beside check_flags.py.
"""
from fractions import Fraction as F
from itertools import product
from operator import xor
from check_flags import subgroups

def build(n,plus,q):
    # Work with integer labels, zero denotes the group identity.
    op=[[plus(i,j) for j in range(n)] for i in range(n)]
    val=[q(i)%1 for i in range(n)]
    return op,val

def characters(op):
    # Start with the trivial character on {0}; add one generator at a time.
    G=set(range(len(op)))
    H={0}
    maps=[{0:F(0)}]
    while H!=G:
        x=min(G-H)
        cosets=[0,x]
        y=op[x][x]
        while y not in H:
            cosets.append(y)
            y=op[y][x]
        m=len(cosets)
        maps=[{op[t][h]:(c[h]+j*(c[y]+k)/m)%1
               for j,t in enumerate(cosets) for h in H}
              for c,k in product(maps,range(m))]
        H=set(maps[0])
    assert len(maps)==len(op)
    return maps

def mul(op,k,x):
    i=0
    for _ in range(k):
        i=op[i][x]
    return i

def inspect(G):
    op,q=G
    elems=range(len(op))
    assert q[0]==0 and all(op[0][i]==i and 0 in op[i] for i in elems)
    assert all(op[a][b]==op[b][a] for a,b in product(elems,repeat=2))
    assert all(op[a][op[b][c]]==op[op[a][b]][c] for a,b,c in product(elems,repeat=3))
    B=[[(q[op[i][j]]-q[i]-q[j])%1 for j in elems] for i in elems]
    assert all(B[i][i]==(2*q[i])%1 for i in elems)
    # Verify bilinearity on a generating set rather than all triples.
    known={0}
    todo=set(elems)-known
    while todo:
        g=min(todo)
        assert all(B[t][op[u][g]]==(B[t][u]+B[t][g])%1
                   for t,u in product(elems,repeat=2))
        H=set(known)
        y=g
        while y not in H:
            known.update(op[y][h] for h in H)
            y=op[g][y]
        todo=set(elems)-known
    R=frozenset(i for i in elems if not any(B[i]))
    return B,R

def extend(G,p,record):
    op,q=G
    n=len(op)
    B,R=inspect(G)
    assert len(R)%p==0
    chars=characters(op)
    chi=next(c for c in chars if any(c[r]!=0 for r in R) and
             all((p*c[r])%1==0 for r in R))
    a=next(i for i in range(n) if all(B[i][j]==(p*chi[j])%1 for j in range(n)))
    if p==2 and all(chi[r]==q[r] for r in R):
        chi=next(c for c in chars if all(c[r]==q[r] for r in R) and
                 all((2*u)%1==0 for u in c.values()))
        a=0
        record.add("parity")
    elif p==2 and q[a]!=chi[a]:
        r=next(i for i in R if chi[i]!=q[i])
        a=op[a][r]
        record.add("sign correction")
    elif p==2:record.add("order two")
    else:record.add("odd prime")
    u=next((q[a]+j)/(p*p) for j in range(p*p)
           if (2*p*(q[a]+j)/(p*p))%1==chi[a])
    def add(i,j):
        s,b=divmod(i,n)
        t,c=divmod(j,n)
        v=op[b][c]
        if s+t>=p:v=op[v][a]
        return ((s+t)%p)*n+v
    def val(i):
        s,b=divmod(i,n)
        return q[b]+s*chi[b]+s*s*u
    E=build(n*p,add,val)
    assert mul(E[0],p,n)==a
    B1,R1=inspect(E)
    assert all(B1[n][i]==chi[i] for i in range(n))
    assert R1==frozenset(r for r in R if not chi[r])
    return E

def test(G,record):
    B,R=inspect(G)
    P=G
    k=len(R)
    while k>1:
        p=next(x for x in range(2,k+1) if k%x==0)
        P=extend(P,p,record)
        k//=p
    op,q=P
    Bp,Rp=inspect(P)
    assert len(Rp)==1
    assert len(q)==len(G[0])*len(R)
    A=frozenset(range(len(G[0])))
    assert q[:len(A)]==G[1]
    sub=subgroups(R,lambda x,y:op[x][y])
    for K in sub:
        D=frozenset(x for x in range(len(q)) if all(not Bp[x][u] for u in K))
        assert D>=A and len(D)*len(K)==len(q)
        assert all(op[x][y] in D for x,y in product(D,repeat=2))
        assert {x for x in D if all(not Bp[x][y] for y in D)}==set(K)
        assert len({tuple(Bp[x][u] for u in A) for x in D})==len(A)//len(K)
    return len(sub)

if __name__=="__main__":
    record=set()
    cases=[]
    for n in (2,3,4,5,6,8):
        for m in range(2*n):
            if (m*n)%2:continue
            cases.append(build(n,lambda a,b:(a+b)%n,lambda i:F(m*i*i,2*n)))
    for a,b,c in product(range(4),range(4),range(2)):
        cases.append(build(4,xor,lambda x:F(a*(x&1)+b*(x>>1)+2*c*(x&1)*(x>>1),4)))
    hits=sum(test(G,record) for G in cases)
    assert record=={"odd prime","parity","order two","sign correction"}
    print("Quadratic groups checked",len(cases),"subgroup tests",hits)
    print("Extension branches",sorted(record))
    print("All checks passed.")
