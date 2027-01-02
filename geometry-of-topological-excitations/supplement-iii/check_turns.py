"""Independent finite tests for the turn tables in the supplement.

All computations use faces, ordered corners and binary row operations.
No spin labels, Kasteleyn orientations or angular data are used as input.
Python 3.9 or newer, standard library only. Run without -O.
"""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product


def cyc(w):
    return list(zip(w, w[1:] + w[:1]))


def turns(w):
    return [(w[i-2], w[i-1], w[i]) for i in range(len(w))]


def circuits():
    """Check the two parity identities, including directed edge counts."""
    for name, left, right in (
        ("K3,3", ["0315", "0324", "1524"], ["031524", "032415"]),
        ("K5", ["234", "0123", "0134", "0142"], ["01234", "01342", "01423"]),
    ):
        for w in left+right:
            assert len(set(w)) == len(w)
            if name == "K3,3":
                assert all((u < "3") != (v < "3") for u, v in cyc(w))
        for kind in (cyc, turns):
            assert (Counter(t for w in left for t in kind(w)) ==
                    Counter(t for w in right for t in kind(w)))
        assert (len(left)-len(right)) % 2
        print(name, "equal directed turns and edges in", len(left), "vs", len(right), "cycles")


def ring(edges):
    nxt = dict(edges)
    assert len(edges) == len(nxt)
    u = min(nxt)
    seq = [u]
    while nxt[seq[-1]] != u:
        assert nxt[seq[-1]] not in seq
        seq.append(nxt[seq[-1]])
    assert len(seq) == len(edges) >= 3
    return tuple(seq)


def boundary(faces):
    ed = {e for w in faces for e in cyc(w)}
    return ring([e for e in ed if e[::-1] not in ed])


def dual(faces):
    table = defaultdict(list)
    owner = {e:i for i, face in enumerate(faces) for e in cyc(face)}
    assert len(owner) == sum(map(len, faces))
    for (u, v), i in owner.items():
        table[u].append((i, owner[v, u]))
    return [ring(z) for z in table.values()]


def lattice(n=5, triangles=True):
    faces = []
    for i, j in product(range(n), repeat=2):
        a,b,c,d = [((i+x)%n)*n+(j+y)%n for x,y in [(0,0),(1,0),(1,1),(0,1)]]
        faces += [(a,b,c),(a,c,d)] if triangles else [(a,b,c,d)]
    return faces


def double_torus():
    tor = lattice()
    r,s,t = tor[0]
    glue = {r:r,s:t,t:s}
    return tor[1:] + [tuple(glue.get(x, x+100) for x in f) for f in tor[1:]]


def sphere():
    # The octahedron has the cube as dual.
    return [((0,2,3),(0,3,4),(0,4,5),(0,5,2)),
            ((1,3,2),(1,4,3),(1,5,4),(1,2,5))]


def span(rows, n, rhs=1):
    """Dimension and consistency of a binary affine system."""
    echelon = {}
    for value in rows:
        bit = rhs
        while value:
            k = value.bit_length()
            if k not in echelon:
                echelon[k] = (value, bit)
                break
            v, b = echelon[k]
            value ^= v
            bit ^= b
        if not value:
            assert bit == 0
    return n-len(echelon)


def check(name, faces, genus):
    around = defaultdict(list)
    nb = defaultdict(set)
    owner = {}
    for i, face in enumerate(faces):
        for v, w in cyc(face):
            assert (v,w) not in owner
            owner[v,w] = i
            nb[v].add(w)
            around[v].append(i)
    assert len(nb) - len(owner)//2 + len(faces) == 2-2*genus
    corners = {p:i for i,p in enumerate((a,v,b) for v in nb
                                         for a,b in permutations(sorted(nb[v]),2))}
    n = len(corners)

    def row(path):
        return sum(1 << corners[t] for t in turns(path))

    def dimension(paths):
        return span((row(p) for p in paths), n)

    # Sheet relabelings as vectors in the space of ordered turn bits.
    gauge = defaultdict(int)
    for (a,v,b),j in corners.items():
        gauge[a,v] |= 1 << j
        gauge[v,b] |= 1 << j
    rank = n-span(gauge.values(), n, 0)
    assert rank == len(owner)-1
    short = set(faces)
    for (a,b),i in owner.items():
        j = owner[b,a]
        short.add(boundary([faces[i],faces[j]]))
    short |= {w[::-1] for w in short}
    # Keep one positive orientation. Index faces, pairs and full stars
    # once each. Other sectors retain their centers and starting positions.
    balanced = [ring(cyc(w)) for w in faces]
    balanced += [boundary([faces[i],faces[owner[b,a]]])
                 for (a,b),i in owner.items() if a<b]
    balanced += [boundary([faces[i] for i in I]) for I in around.values()]
    long_blocks = []
    tests = set()
    for v, incident in around.items():
        # Consecutive sectors from the cyclic order of faces at v.
        order = ring([(owner[v,u],owner[u,v]) for u in nb[v]])
        assert set(order) == set(incident)
        m = len(order)
        for k in range(m):
            for r in range(1, m+1):
                ids = (order+order)[k:k+r]
                path = boundary([faces[i] for i in ids])
                assert (v in path) == (r < m)
                tests.add(path)
                if 3 <= r < m:
                    long_blocks.append(path)
    assert {q for p in tests for q in turns(p)} == set(corners)
    assert all(bin(h & row(w)).count("1") % 2 == 0
               for h in gauge.values() for w in tests)
    d = dimension(tests)
    assert d-rank == 2*genus
    # The affine equations have exactly one relation. Check its
    # complete support and independently verify the predicted nullity.
    budget = n-len(owner)+1-2*genus
    rows = balanced+long_blocks
    assert len(rows)==len(set(rows))==len(tests)==budget+1
    assert set(rows)==tests and n-d==budget
    v=0
    for p in balanced:
        v ^= row(p)
    assert v==0 and len(balanced)%2==0
    assert dimension(rows[1:])==d
    assert {q for p in rows[1:] for q in turns(p)}==set(corners)
    # Fundamental cycles of a spanning tree have enough independent
    # additional answers to leave just the gauge directions.
    paths={min(nb):[min(nb)]}
    queue=list(paths)
    for v in queue:
        for w in sorted(nb[v]):
            if w not in paths:
                queue.append(w)
                paths[w]=paths[v]+[w]
    all_rows=[row(p) for p in rows[1:]]
    for a,b in owner:
        if a>=b:
            continue
        x,y=paths[a],paths[b]
        j=0
        while j<min(len(x),len(y)) and x[j]==y[j]:
            j+=1
        cycle=x[j-1:]+y[j:][::-1]
        if len(cycle)>2:
            assert len(set(cycle))==len(cycle)
            all_rows.append(row(cycle))
    assert span(all_rows,n,0)==rank
    extra = ""
    if all(len(x)==3 for x in nb.values()):
        weak = dimension(short)
        expected = int(all(len(w)%2 == 0 for w in faces))
        assert weak-d == expected
        # A single star rules out the spurious class on even-faced meshes.
        assert dimension(short | {boundary([faces[i] for i in around[min(nb)]])}) == d
        extra = ", extra bit without rims = " + str(weak-d)
    print(f"{name}: {n} turns, affine dimension {d}, gauge rank {rank}, "
          f"{2**(d-rank)} classes, min tests {budget}, joint {n-rank}" + extra)


def multivalued():
    rels = [(u,v) for u,v in product((1,2,3), repeat=2)]
    def compose(a, b):
        return tuple((b[0] if u & 1 else 0) | (b[1] if u & 2 else 0) for u in a)
    good = 0
    for a,b,c in product(rels,repeat=3):
        if compose(compose(a,b),c) == (2,1):
            good += 1
            assert all(sorted(z) == [1,2] for z in (a,b,c))
    assert good == 4
    print("Triangle: 729 triples of total binary relations, 4 without a closed lift")


def query_check():
    """Compute connected components by merging disks with the outside.

    This checks the packing/decoding step, conditional on the fill formula.
    """
    for g in range(1,7):
        for k in range(1,g+2):
            cap = min(k,g)
            seen = set()
            for vals in product((0,1), repeat=2*g):
                counts = []
                recovered = []
                for p in range(0,2*g,cap):
                    block = vals[p:p+cap]
                    assert len({j%g for j in range(p,p+len(block))}) == len(block)
                    components = {0}
                    label = 1
                    for i,test in enumerate(block):
                        for _ in range(1<<i):
                            components.add(label if test else 0)
                            label += 1
                    assert label <= 1<<k
                    b = len(components)
                    counts.append(1<<b)
                    recovered.extend(((b-1)>>j)&1 for j in range(len(block)))
                assert tuple(recovered) == vals
                assert len(counts) == (2*g+cap-1)//cap
                seen.add(tuple(counts))
            assert len(seen) == 1<<(2*g)
    print("Regional rank queries: all records and block budgets through genus 6")


def collar_checks():
    """Enumerate all arrows on pairs of lines for both cuts.

    Multiplicities count the groupoid arrows between each ordered pair.
    The comparison sends every arrow to 1 in the chosen line basis.
    """
    for bit, shape in product((0,1), ("circle", "strip")):
        if shape == "circle":
            pairs = list(product((0,1), repeat=3))
            sub = [(0,t,t) for t in (0,1)]
            def degree(x,y,z):
                return (x,y^z) if bit else (x^y^z,)
        else:
            pairs = list(product((0,1), repeat=2+bit))
            sub = [(x,y,x^y) if bit else (x^y,x^y) for x,y in product((0,1),repeat=2)]
            def degree(*v):
                return (sum(v)%2,)
        arrows = Counter((p,tuple(x^y for x,y in zip(p,d))) for p in pairs for d in sub)
        assert all(degree(*p) == degree(*q) for p,q in arrows)
        assert len(set(degree(*p) for p in pairs)) == 2**(1+(shape=="circle")*bit)
        faithful = all(m == 1 for m in arrows.values())
        full = all(arrows[p,q] for p in pairs for q in pairs if degree(*p)==degree(*q))
        assert faithful == (shape == "circle" or bool(bit))
        assert full == (shape == "strip" or bool(bit))
        end = arrows[pairs[0],pairs[0]]
        assert end == (2-bit if shape=="strip" else 1)
        print(f"q_spin={bit}, {shape} cut: full={full}, faithful={faithful}, blank dimension={end}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that all tests are enabled.")
    circuits()
    multivalued()
    four = [(0,1,2),(0,2,3),(0,3,1),(1,3,2)]
    eight = [f for half in sphere() for f in half]
    check("Tetrahedron", four, 0)
    check("Cube", dual(eight), 0)
    check("Octahedron", eight, 0)
    check("Square torus", lattice(triangles=False), 1)
    check("Honeycomb torus", dual(lattice()), 1)
    check("Triangular torus", lattice(), 1)
    check("Genus two", dual(double_torus()), 2)
    check("Genus two (mixed valences)", double_torus(), 2)
    query_check()
    collar_checks()
