"""Independent small checks of subgroup chains, transfer networks, gluing ranks and simple channels.

Pure Python 3.9+. All Fourier calculations use exact arithmetic in F_97;
the sample group exponents divide 96. This is a finite test, not a proof.
"""
from itertools import product, permutations
from math import comb
from functools import reduce
from operator import mul, xor

def subgroups(A, plus):
    """Generate the subgroup lattice by adding a generator."""
    ans={frozenset({0})}
    todo=list(ans)
    while todo:
        H=todo.pop()
        for g in A-H:
            U=set(H)
            x=g
            while x not in H:
                U.update(plus(x,u) for u in H)
                x=plus(x,g)
            V=frozenset(U)
            if V not in ans:
                ans.add(V)
                todo.append(V)
    return ans

def chains(A,plus):
    subs=subgroups(A,plus)
    return [(s,n,k) for k in subs for n in subs if n<=k for s in subs if s<=n]

def smaller(f,g):
    s,n,k=f
    S,N,K=g
    return s<=S and n<=N and k>=K

def check_order(A,plus):
    F=chains(A,plus)
    assert {f for f in F if not any(smaller(f,g) and f!=g for g in F)}=={
        (H,H,H) for H in subgroups(A,plus)}
    for f in F:
        for g in F:
            bounds={k for k in F if smaller(f,k) and smaller(g,k)}
            allowed=f[1]|g[1]<=f[2]&g[2]
            assert bool(bounds)==allowed
            if bounds:
                small=lambda i: frozenset(plus(s,t) for s in f[i] for t in g[i])
                least=(small(0),small(1),f[2]&g[2])
                assert least in bounds and all(smaller(least,k) for k in bounds)
    return len(F)

def flag_orbits(r,odd):
    A=frozenset(range(2**r))
    unseen=set(chains(A,xor))
    marked=len(unseen)
    maps=[]
    for basis in permutations(A-{0},r):
        phi=[reduce(xor,(basis[j] for j in range(r) if v>>j&1),0) for v in range(len(A))]
        if len(set(phi))==len(A) and (not odd or all(phi[v]%2==v%2 for v in A)):
            maps.append(phi)
    dims=set()
    while unseen:
        f=next(iter(unseen))
        inv=tuple(map(len,f))
        if odd: inv+= (next(j for j,H in enumerate(f+(A,)) if any(a%2 for a in H)),)
        assert inv not in dims
        dims.add(inv)
        for phi in maps:
            unseen.discard(tuple(frozenset(phi[v] for v in H) for H in f))
    assert len(dims)==(4*comb(r+2,3) if odd else comb(r+3,3))
    if r==2: assert marked==22
    print("F2^%d"%r, "parity" if odd else "ordinary","flags",marked,"orbits",len(dims))

def forest():
    # Compare subgroup closure of all pair moves against subtree conditions.
    A=frozenset(range(4))
    flags=chains(A,xor)
    tests=0
    for m in range(1,6):
        charges=[v+(reduce(xor,v,0),) for v in product(A,repeat=m-1)]
        for par in product(*(range(-1,i) for i in range(m))):
            def ancestors(i):
                z=[]
                while i!=-1:
                    z.append(i)
                    i=par[i]
                return z
            parents=list(map(ancestors,range(m)))
            all_s=[]
            for t in charges:
                s=list(t)
                for i in reversed(range(m)):
                    p=par[i]
                    if p!=-1:s[p]^=s[i]
                all_s.append((t,s))
            for se,ne,k in flags:
                actual={0}
                for i in range(m):
                    for j in range(i):
                        # Any two separated disks, or any ancestor and descendant.
                        for a in (ne if j in parents[i] else se):
                            code=(a<<(2*i))^(a<<(2*j))
                            actual.update({x^code for x in actual})
                expected={sum(c<<(2*i) for i,c in enumerate(t)) for t,s in all_s
                          if all(w in (se if par[i]==-1 else ne) for i,w in enumerate(s))}
                assert expected==actual
                tests+=1
    print('forests with subgroup labels checked',tests)

def rank97(M):
    p={}
    for v in M:
        v=list(v)
        while True:
            i=next((k for k,u in enumerate(v) if u%97),None)
            if i is None:break
            if i not in p:
                u=pow(v[i],-1,97)
                p[i]=[(u*x)%97 for x in v]
                break
            v=[(a-v[i]*b)%97 for a,b in zip(v,p[i])]
    return len(p)

def reps(A,K,plus):
    out=[]
    avail=set(A)
    while avail:
        z=min(avail)
        out.append(z)
        avail-={plus(z,k) for k in K}
    return out

def check_channels(A,plus,R,se,k,h,cycles,rows):
    """Fourier-transform actual returned moves into primitive idempotents.

    Enumerate the dual of A/se using a perfect pairing independent of the
    winding pairing under test. Compute every idempotent on every target
    reading, then check disjointness and predicted fiber sizes.
    """
    if plus is xor:
        pair=lambda x,y: pow(-1,bin(x&y).count('1'),97)
    else:
        n=len(A)
        primitive=next(u for u in range(1,97) if pow(u,n,97)==1
                       and all(pow(u,j,97)!=1 for j in range(1,n)))
        pair=lambda x,y: pow(primitive,x*y,97)
    dual=[u for u in A if all(pair(u,t)==1 for t in se)]
    assert len(dual)**h==len(cycles)==len(rows)
    inv_size=pow(len(rows),-1,97)
    seen=[0]*len(rows[0])
    for xi in product(dual,repeat=h):
        coeffs=[pow(reduce(mul,(pair(a,b) for a,b in zip(xi,x)),1),-1,97)
                for x in cycles]
        values=[sum(c*v for c,v in zip(coeffs,col))*inv_size%97
                for col in zip(*rows)]
        assert set(values)<={0,1}
        survives=all(pair(u,r)==1 for u in xi for r in R)
        assert sum(values)==((len(R)//len(k))**h if survives else 0)
        seen=[a+b for a,b in zip(seen,values)]
    assert set(seen)=={1}

def gluing(name,n,plus,neg,B):
    A=frozenset(range(n))
    R=frozenset(x for x in A if all(B(x,y)==1 for y in A))
    flags=chains(R,plus)
    assert all(B(x,y)==B(y,x) and B(plus(x,z),y)==B(x,y)*B(z,y)%97
               for x,y,z in product(A,repeat=3))
    for h in (1,2,3):
        for se,ne,k in flags:
            # Enumerate transfers at the k=h+1 seam strips and impose pair moves.
            unused={d for d in product(A,repeat=h+1) if reduce(plus,d,0)==0}
            rows=[]
            cycles=[]
            dst=list(product(reps(A,k,plus),repeat=h))
            while unused:
                x=unused.pop()
                def read(t):
                    return tuple(reduce(mul,(B(a,b) for a,b in zip(t,z)),1)%97 for z in dst)
                y=read(x)
                rows.append(y)
                cycles.append(x[:-1])
                todo=[x]
                while todo:
                    t=todo.pop()
                    for i in range(h):
                        for u in se:
                            w=list(t)
                            w[i]=plus(t[i],u)
                            w[-1]=plus(t[-1],neg(u))
                            w=tuple(w)
                            if w in unused:
                                assert read(w)==y
                                unused.remove(w)
                                todo.append(w)
            check_channels(A,plus,R,se,k,h,cycles,rows)
            dims=(len(rows),rank97(rows),len(dst))
            assert dims==((n//len(se))**h,(n//len(R))**h,(n//len(k))**h)
            assert (dims[0]==dims[1]==dims[2])==(se==k==R)
            if name=='symmetric Z2' and h==1:
                print(name,'subgroup orders',tuple(map(len,(se,ne,k))),'source/rank/target',dims)
    print(name,'radical order',len(R),'gluing maps and simple-channel decompositions checked',3*len(flags))

if __name__=="__main__":
    for r in range(1,4):
        for odd in (False,True):flag_orbits(r,odd)
    for n in (2,4):check_order(frozenset(range(n)),xor)
    forest()
    gluing('symmetric Z2',2,xor,lambda x:x,lambda x,y:1)
    gluing('symmetric F2^2',4,xor,lambda x:x,lambda x,y:1)
    gluing('toric code',4,xor,lambda x:x,lambda x,y:pow(-1,(x>>1)*(y&1)+(x&1)*(y>>1),97))
    gluing('double semion',4,xor,lambda x:x,lambda x,y:pow(-1,(x>>1)*(y>>1)+(x&1)*(y&1),97))
    gluing('rank-one pairing',4,xor,lambda x:x,lambda x,y:pow(-1,(x&1)*(y&1),97))
    for n,x in ((3,35),(4,-1),(4,22)):
        gluing('cyclic '+str(n)+' root '+str(x),n,lambda a,b:(a+b)%n,
               lambda a:-a%n,lambda a,b:pow(x,a*b,97))
    print("All checks passed.")
