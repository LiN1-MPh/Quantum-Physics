"""Square-cell homology, crossing labels and relative fill tests. Standard library only."""
from itertools import product

def rank(rows):
    v={}
    for x in rows:
        while x:
            k=x.bit_length()
            if k in v:x ^= v[k]
            else:v[k]=x;break
    return len(v)

def square_faces(F,period=None):
    def pt(i,j):return (i%period,j%period) if period else (i,j)
    def h(i,j):return ('h',*pt(i,j))
    def v(i,j):return ('v',*pt(i,j))
    def border(i,j):return {h(i,j),v(i+1,j),h(i,j+1),v(i,j)}
    B=[border(i,j) for i,j in sorted(F)]
    E=sorted(set.union(*B))
    index={x:i for i,x in enumerate(E)}
    vec=lambda es:sum(1<<index[e] for e in es)
    boundary=[vec(es) for es in B]
    vertex={}
    for k,(o,i,j) in enumerate(E):
        for p in (pt(i,j),pt(i+(o=='h'),j+(o=='v'))):
            vertex[p]=vertex.get(p,0)^(1<<k)
    return vec,boundary,list(vertex.values()),len(E)

def pairing(x,y):return bin(x&y).count('1')%2

def inspect(name,F,loops,arcs,period=None):
    vec,B,D,n=square_faces(F,period)
    h=n-rank(D)-rank(B)
    z=[vec(x) for x in loops]
    d=[vec(x) for x in arcs]
    assert all(not pairing(v,b) for v in D for b in B+z)
    assert all(not pairing(a,b) for a in d for b in B)
    assert rank(z+B)==rank(B)+h and h==len(z)==len(d)
    m=[[pairing(x,y) for x in z] for y in d]
    assert m==[[int(i==j) for j in range(h)] for i in range(h)]
    vals=[]
    for a in product(range(2),repeat=h*2):
        s,t=(sum(a[i+offset]*z[i] for i in range(h)) for offset in (0,h))
        vals.append(tuple(1-2*pairing(co,x) for x in (t,s) for co in d))
    assert len(set(vals))==4**h
    # The commuting character projections isolate each single label.
    for i,pat in enumerate(vals):
        take=set(range(len(vals)))
        for j,r in enumerate(pat):
            take={k for k in take if vals[k][j]==r}
        assert take=={i}
    print(name,'b1',h,'crossings',len(m)*2,'classes',len(vals))
    return vec,B

def plane(k):
    F=set(product(range(7+5*k),range(11)))
    holes=[];loops=[];arcs=[]
    for i in range(k):
        a,b=2+5*i,4
        hole=set(product(range(a,a+3),range(b,b+3)))
        holes.append(hole)
        F-=hole
        loops.append({('h',x,y) for x in range(a,a+3) for y in (b,b+3)} |
                     {('v',x,y) for y in range(b,b+3) for x in (a,a+3)})
        arcs.append({('h',a+1,j) for j in range(0,b+1)})
    inspect('disk with '+str(k)+' holes',F,loops,arcs)
    for i,hole in enumerate(holes):
        vec,B,D,n=square_faces(F|hole)
        assert n-rank(B)-rank(D)==k-1
        for j,w in enumerate(loops):
            assert (rank(B+[vec(w)])==rank(B))==(i==j)

def punctured():
    n=11
    F=set(product(range(n),repeat=2))-set(product(range(4,7),repeat=2))
    loops=[{('h',i,0) for i in range(n)},{('v',0,i) for i in range(n)}]
    cuts=[{('h',5,i) for i in range(n) if i not in (5,6)},
          {('v',i,5) for i in range(n) if i not in (5,6)}]
    inspect('punctured torus',F,loops,cuts,n)

def permutation(n):
    def h(i,j):return ('h',i%n,j%n)
    def v(i,j):return ('v',i%n,j%n)
    def star(i,j):return {h(i-1,j),h(i,j),v(i,j-1),v(i,j)}
    def face(i,j):return {h(i,j),h(i,j+1),v(i,j),v(i+1,j)}
    pi={h(i,j):v(i+1,j) for i,j in product(range(n),repeat=2)}
    pi.update({v(i,j):h(i,j+1) for i,j in product(range(n),repeat=2)})
    assert set(pi)==set(pi.values())
    for i,j in product(range(n),repeat=2):
        assert {pi[u] for u in star(i,j)}==face(i,j)
        assert {pi[u] for u in face(i,j)}==star(i+1,j+1)
    print('dual edge permutation',n,len(pi))

if __name__=='__main__':
    for k in range(5):plane(k)
    punctured()
    permutation(9)
