"""Independent small finite checks for the open-chain perturbation. Only NumPy."""
import numpy as np
from itertools import product
from decimal import Decimal as D, localcontext

def high_precision(L,g):
    """Power iteration in the even sector and positive LDL pivots, 82 digits."""
    with localcontext() as ctx:
        ctx.prec=82
        g=D(str(g))
        even=[j for j in range(1<<L) if bin(j).count('1')%2==0]
        # L-H is entrywise positive on the diagonal in use except at all-ones.
        # Add 1 to remove any concern about periodicity.
        diag={j:2*(L-bin(j).count('1'))+1 for j in even}
        ng={j:[j^(3<<i) for i in range(L-1)] for j in even}
        v={j:D(1) for j in even}
        for it in range(5000):
            w={j:diag[j]*v[j]+g*sum(v[k] for k in ng[j]) for j in even}
            d=w[0]
            w={j:w[j]/d for j in even}
            diff=max(abs(v[j]-w[j]) for j in even)
            v=w
            if diff<D('1e-68'):break
        assert diff<D('1e-68')
        norm=sum(x*x for x in v.values()).sqrt()
        n=1<<(L//2)
        A=[[v.get(int(format(i,'0'+str(L//2)+'b')[::-1],2)*n+j,D(0))/norm
            for j in range(n)] for i in range(n)]
        assert max(abs(A[i][j]-A[j][i]) for i in range(n) for j in range(n))<D('1e-63')
        pivots=[]
        for k in range(n):
            h=A[k][k]
            assert h>D('1e-45')
            pivots.append(h)
            for i in range(k+1,n):
                for j in range(k+1,n):A[i][j]-=A[i][k]*A[j][k]/h
        return min(pivots)

def xor_rank(vectors):
    p={}
    for v in vectors:
        while v:
            c=v.bit_length()
            if c in p: v ^= p[c]
            else: p[c]=v;break
    return len(p)

def geometry(L):
    n=2*L*L
    def h(i,j):return 1<<(j%L*L+i%L)
    def v(i,j):return 1<<(L**2+j%L*L+i%L)
    def star(i,j):return h(i-1,j)^h(i,j)^v(i,j-1)^v(i,j)
    def face(i,j):return h(i,j)^h(i,j+1)^v(i,j)^v(i+1,j)
    A=[star(i,j) for j in range(L) for i in range(L)]
    B=[face(i,j) for j in range(L) for i in range(L)]
    C=[sum(h(i,j) for i in range(L)) for j in range(L)]
    D=[sum(v(i,j) for i in range(L)) for j in range(L)]
    def dot(u,v):return bin(u&v).count('1')%2
    assert xor_rank(A+D)+xor_rank(B+C)==n
    assert xor_rank(A)+xor_rank(B)==n-2
    assert all(not dot(s,t) for s in A+D for t in B+C)
    for j in range(L):
        a,b=0,0
        for i in range(L):a^=star(i,j);b^=face(i,j)
        assert a==D[j-1]^D[j] and b==C[j]^C[(j+1)%L]
        for i in range(L-1):
            t={j*L+i,j*L+i+1}
            assert {k for k,s in enumerate(A) if dot(s,h(i,j))}==t
            assert {k for k,s in enumerate(B) if dot(s,v(i+1,j))}==t
    # In the half strip, all commuting X / Z monomials come from the left halves.
    cols=range(1,L//2-1)
    E=[edge(i,j) for edge in [h,v] for j in range(L) for i in cols]
    for F,G in ((C,[star(i,j) for j in range(L) for i in range(L//2)]
                 +[v(i+1,j) for j in range(L) for i in range(L//2-1)]),
                (D,[face(i,j) for j in range(L) for i in range(L//2)]
                 +[h(i,j) for j in range(L) for i in range(L//2-1)])):
        allowed=len(E)-xor_rank([f&sum(E) for f in F])
        realized=xor_rank(G)+len(E)-xor_rank(G+E)
        assert allowed==realized
    return n,len(E)

def chain(L,g):
    N=2**L
    idx=np.arange(N)
    H=np.diag(np.array([2*bin(i).count('1')-L for i in range(N)],float))
    for j in range(L-1):
        H[idx,idx^(3<<j)]-=g
    e,U=np.linalg.eigh(H)
    s=np.linalg.svd(np.eye(L)-g*np.eye(L,k=1),compute_uv=False)
    jw=sorted(sum(w*t for w,t in zip(signs,s)) for signs in product([-1,1],repeat=L))
    assert np.max(np.abs(jw-e)) < 3e-12
    assert e[1]-e[0] >= 2*(1-g)-1.e-12
    psi=U[:,0]*np.sign(U[0,0])
    assert np.linalg.norm(psi[[i for i in range(N) if bin(i).count('1')%2]])<1e-12
    # Flip the order of the high bits to realize reflection.
    u=L//2
    v=psi.reshape(2**u,2**u)[[int(format(i,'0'+str(u)+'b')[::-1],2) for i in range(2**u)]]
    assert np.linalg.norm(v-v.T)<2e-12
    vals=np.linalg.eigvalsh(v)
    if np.min(vals)<1e-10:
        print("Decimal check, smallest LDL pivot",format(high_precision(L,g),'.9E'))
    else:
        assert np.min(vals)>0
    return e[1]-e[0],np.min(vals),np.linalg.matrix_rank(v)

if __name__=='__main__':
    for L in (6,8,12,16): print('geometry',L,*geometry(L))
    print("L    g    first gap    min reflected eigenvalue   rank")
    for L in (2,4,6,8):
        for g in (.55,.85):
            gap,sv,rank=chain(L,g)
            print(L,g,format(gap,'.8f'),format(sv,'.7e'),rank)
