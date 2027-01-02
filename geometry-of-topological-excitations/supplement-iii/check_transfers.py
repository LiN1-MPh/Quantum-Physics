#!/usr/bin/env python3
"""Independent finite checks for 'When an Annulus Enables Charge Transfer'.

Run with Python 3.10+ and NumPy.  Coordinates of a face mean its lower-left
corner.  A missing arrow is -1.  Use a small *multigraph* torus for exhaustive
enumeration and larger, ordinary tori for winding and geometry.  No finite
enumeration is used as a proof of a thermodynamic or spectral-flow assertion.
"""
from collections import Counter, defaultdict, deque
from itertools import product
from math import sqrt
from random import Random

import numpy as np


DIRS = ((1, 0), (0, 1), (-1, 0), (0, -1))
EMPTY = -1
ALPHABET = tuple(range(-1, 8))


def step(v, d, n):
    return ((v[0] + d[0]) % n, (v[1] + d[1]) % n)


def compatible(a, b):
    return a != EMPTY and b != EMPTY and (b - a) % 8 in (0, 1, 7)


def sites(n):
    return list(product(range(n), repeat=2))


def edges(n):
    """Primal positive edges and dual sites on their two sides."""
    for x, y in sites(n):
        yield (x, y), ((x + 1) % n, y), (x, y), (x, (y - 1) % n)
        yield (x, y), (x, (y + 1) % n), (x, y), ((x - 1) % n, y)


def cyclic_directions(path, n):
    seq = []
    for u, v in zip(path, path[1:] + path[:1]):
        d, = [k for k in range(4) if step(u, DIRS[k], n) == v]
        seq.append(d)
    return seq


def turn(a, b):
    assert (b - a) % 4 != 2
    return (b - a + 1) % 4 - 1


def lifted_cycle(path, n):
    dirs = cyclic_directions(path, n)
    labels = [dirs[0]]
    for a, b in zip(dirs, dirs[1:]):
        labels.append((labels[-1] + turn(a, b)) % 8)
    assert compatible(labels[-1], labels[0])
    assert len(set(path)) == len(path)
    return dict(zip(path, labels))


def check_cycles(n=4):
    """Exhaust *unoriented* simple cycles by canonical start and orientation."""
    counts = Counter()
    lifted = Counter()

    def visit(path):
        start, last = path[0], path[-1]
        for direction in DIRS:
            v = step(last, direction, n)
            if v == start and len(path) >= 4 and path[1] < last:
                dirs = cyclic_directions(path, n)
                wind = tuple(sum(DIRS[k][j] for k in dirs) // n for j in (0, 1))
                turns = sum(turn(a, b) for a, b in zip(dirs, dirs[1:] + dirs[:1]))
                if wind == (0, 0):
                    assert abs(turns) == 4 and turns % 8 != 0
                    counts["contractible"] += 1
                else:
                    assert turns == 0
                    counts["essential"] += 1
                for sx, sy in product(range(2),repeat=2):
                    if (turns//4 + sx*wind[0] + sy*wind[1]) % 2 == 0:
                        assert wind != (0,0)
                        lifted[sx,sy] += 1
            elif v > start and v not in path:
                visit(path + [v])

    for v in sites(n):
        visit([v])
    assert min(counts.values()) > 0
    print(f"{n}x{n} simple dual cycles (both orientations identified):",
          dict(sorted(counts.items())))
    assert len(lifted) == 4 and lifted[0,0] == counts["essential"]
    print("4x4 liftable cycles by spin holonomy:",dict(sorted(lifted.items())))
    return counts


def check_patch():
    """Every nonempty 2 x 3 open filling has a terminal arrow."""
    box = list(product(range(2), range(3)))
    empty_index = len(box)
    near = [[box.index(w) if w in box else empty_index
             for w in [(x + dx, y + dy) for dx, dy in DIRS]] for x, y in box]
    checked = 0
    for a in product(ALPHABET, repeat=6):
        b = a + (EMPTY,)
        terminal = any(k != EMPTY and not compatible(k, b[near[i][k % 4]])
                       for i, k in enumerate(a))
        assert terminal or all(k == EMPTY for k in a)
        checked += 1
    # Without the direction lift the clockwise or counterclockwise square freezes.
    dirs = [0, 1, 2, 3]
    assert all((v-u) % 4 == 1 for u, v in zip(dirs, dirs[1:] + dirs[:1]))
    assert not compatible(3, 0)
    print(f"2x3 vacant-boundary patch: {checked} fillings; no nonempty sink-free filling")
    return checked


class UF:
    def __init__(self, size):
        self.parent = list(range(size))
        self.weight = [1] * size

    def find(self, i):
        while self.parent[i] != i:
            self.parent[i] = self.parent[self.parent[i]]
            i = self.parent[i]
        return i

    def union(self, i, j):
        i, j = self.find(i), self.find(j)
        if i != j:
            if self.weight[i] < self.weight[j]:
                i, j = j, i
            self.parent[j] = i
            self.weight[i] += self.weight[j]


def frozen(a, n):
    """Use the infinite-forward-path criterion, independently of erasure."""
    out = {}
    for f, lab in a.items():
        if lab == EMPTY:
            continue
        path, v = set(), f
        while v not in path:
            path.add(v)
            w = step(v, DIRS[a[v] % 4], n)
            if not compatible(a[v], a.get(w, EMPTY)):
                break
            v = w
        else:
            out[f] = lab
    return out


def primal_components(n, locked):
    graph = {v: [] for v in sites(n)}
    for u, v, f, g in edges(n):
        if f not in locked and g not in locked:
            graph[u].append(v)
            graph[v].append(u)
    comp = {}
    for v in graph:
        if v in comp:
            continue
        comp[v] = v
        frontier = [v]
        while frontier:
            for w in graph[frontier.pop()]:
                if w not in comp:
                    comp[w] = v
                    frontier.append(w)
    return comp


def worst_set(n, guard):
    """Identify essential components from period defects on the lifted graph."""
    remaining = set(sites(n)) - set(guard)
    worst = set()
    while remaining:
        root = remaining.pop()
        coords = {root: root}
        stack = [root]
        winding = False
        while stack:
            v = stack.pop()
            for dx, dy in DIRS:
                w = step(v, (dx, dy), n)
                xy = (coords[v][0]+dx, coords[v][1]+dy)
                if w in remaining:
                    remaining.remove(w)
                    coords[w] = xy
                    stack.append(w)
                elif w in coords and coords[w] != xy:
                    winding = True
        if winding:
            worst.update(coords)
    return worst
def exhaustive_graph():
    """Enumerate all states and elementary transitions on the 2x2 multitorus.

    The two orientations of a coordinate wrapping through two cells are
    distinct parallel edges. Auxiliary bits, being free, are suppressed.
    """
    n = 2
    pts = sites(n)
    configurations = list(product(ALPHABET, repeat=4))
    number = {a: i for i, a in enumerate(configurations)}
    component = UF(16 * len(configurations))
    locks = []
    for word, idx in number.items():
        a = dict(zip(pts, word))
        locks.append(frozen(a, n))
        for i, lab in enumerate(word):
            if lab == EMPTY:
                continue
            v = step(pts[i], DIRS[lab % 4], n)
            if not compatible(lab, a[v]):
                target = word[:i] + (EMPTY,) + word[i+1:]
                dst = number[target]
                for bits in range(16):
                    component.union(16*idx + bits, 16*dst + bits)
        for u, v, f, g in edges(n):
            if a[f] == a[g] == EMPTY:
                mask = (1 << pts.index(u)) | (1 << pts.index(v))
                for bits in range(16):
                    component.union(16*idx + bits, 16*idx + (bits ^ mask))
    # Compare both partitions as equivalence relations, not just their sizes.
    labels, inverse = {}, {}
    for idx, locked in enumerate(locks):
        pc = primal_components(n, locked)
        masks = defaultdict(int)
        for i, v in enumerate(pts):
            masks[pc[v]] |= 1 << i
        for bits in range(16):
            charge = tuple((bits & m).bit_count() % 2 for m in masks.values())
            label = (tuple(sorted(locked.items())), charge)
            r = component.find(16*idx + bits)
            assert labels.setdefault(label, r) == r
            assert inverse.setdefault(r, label) == label
    count_pairs = 0
    for guardmask in range(16):
        guard = {f for k, f in enumerate(pts) if (guardmask >> k) & 1}
        valid = [idx for idx, word in enumerate(configurations)
                 if all(word[pts.index(f)] == EMPTY for f in guard)]
        fm = worst_set(n, guard)
        assert any(set(locks[i]) == fm for i in valid)
        assert all(set(locks[i]) <= fm for i in valid)
        pc = primal_components(n, fm)
        for i in range(4):
            for j in range(i):
                pair = (1 << i) | (1 << j)
                brute = all(component.find(idx*16) == component.find(idx*16 + pair)
                            for idx in valid)
                assert brute == (pc[pts[i]] == pc[pts[j]])
                count_pairs += 1
    print(f"2x2 multitorus: {16*len(number)} states, {len(labels)} sectors, "
          f"{count_pairs} guard/pair tests; exact partition match")
    return len(labels)


def square_path(r, n):
    p = [(x, -r) for x in range(-r, r)] + [(r, y) for y in range(-r, r)]
    p += [(x, r) for x in range(r, -r, -1)] + [(-r, y) for y in range(r, -r, -1)]
    return [(x % n, y % n) for x, y in p]


def guard_ring(r, n):
    path = square_path(r, n)
    segments = {frozenset(e) for e in zip(path, path[1:] + path[:1])}
    return {f for u, v, a, b in edges(n)
            if frozenset((u, v)) in segments for f in (a, b)}


def vertical(n, x):
    return [(x % n, y) for y in range(n)]


def detour(n, x):
    # Identical away from the little square, with a choice of left or right.
    start = n//2
    p = [(-1, y) for y in range(-start, -4)]
    d = 1 if x > -1 else -1
    p += [(j, -4) for j in range(-1, x, d)]
    p += [(x, y) for y in range(-4, 3)]
    p += [(j, 3) for j in range(x, -1, -d)]
    p += [(-1, y) for y in range(3, start)]
    return [(j % n, y % n) for j, y in p]


def sector_of_strip(wall1, wall2, n, seed):
    cuts = {frozenset(e) for path in (wall1, wall2)
            for e in zip(path, path[1:] + path[:1])}
    graph = defaultdict(list)
    for u, v, f, g in edges(n):
        if frozenset((f, g)) not in cuts:
            graph[u].append(v)
            graph[v].append(u)
    visited, stack = {seed}, [seed]
    while stack:
        for x in graph[stack.pop()]:
            if x not in visited:
                visited.add(x)
                stack.append(x)
    for u, v, f, g in edges(n):
        assert ((u in visited) != (v in visited)) == (frozenset((f, g)) in cuts)
    return visited


def wall_energy(a, n):
    assert EMPTY not in a.values()
    return sum(int(n//2 in f or
                   not compatible(ell, a.get(step(f, DIRS[ell % 4], n), EMPTY)))
               for f, ell in a.items())


def reversible_clear(a, n, r):
    # Every active record is reversed in check_geometry, including its predicate.
    inside = {(x % n, y % n) for x in range(-r, r) for y in range(-r, r)}
    active = set(a).intersection(inside)
    records = []
    while active:
        marked = []
        for f in sorted(active):
            ell = a[f]
            w = step(f, DIRS[ell % 4], n)
            if not compatible(ell, a.get(w, EMPTY)):
                records.append((f, a.pop(f)))
                marked.append(f)
        assert marked
        active.difference_update(marked)
    return records
def check_geometry(n=40, r=7, trials=256):
    def norm2(v, dual):
        return max(abs(2*((x+n//2) % n - n//2) + int(dual)) for x in v)

    i, j, jsep = (0, 0), (r, 0), (11, 0)
    outer = vertical(n, -13)
    detours = [detour(n, x) for x in (3, -4)]
    patterns = [lifted_cycle(outer, n) | lifted_cycle(path, n) for path in detours]
    strips = [sector_of_strip(outer, wall, n, (n-9, 0)) for wall in detours]
    ring = guard_ring(r, n)
    assert len(ring) > 0
    across = {f for f in sites(n) if 2*r-3 <= norm2(f, True) <= 2*r+3}
    ring_matter = {v for v in sites(n) if 2*r-3 <= norm2(v, False) <= 2*r+3}
    core = {v for v in sites(n) if norm2(v, False) <= 2}
    assert ring <= across
    assert core <= strips[0] and not (core & strips[1])
    assert jsep not in strips[0] and jsep not in strips[1]
    assert strips[0].intersection(ring_matter) == strips[1].intersection(ring_matter)
    common = [{f:a[f] for f in across if f in a} for a in patterns]
    assert common[0] == common[1] and common[0]
    for a in patterns:
        assert all(norm2(f, True) > 3 for f in a)
        assert frozen(a, n) == a
        assert wall_energy(a, n) == 2
        assert set(a) & ring
    test = primal_components(n, worst_set(n, ring))
    assert test[i] == test[j] and test[i] != test[jsep]
    small = {f for f in sites(n) if norm2(f, True) <= 3}
    other = {((x + jsep[0]) % n, y) for x, y in small}
    pairtest = primal_components(n, worst_set(n, small | other))
    assert pairtest[i] != pairtest[jsep]
    # Remove the two wall crossings. The first wall pair is a counter-witness.
    cut = ring - set(patterns[0])
    after = primal_components(n, worst_set(n, cut | small))
    assert after[i] != after[j]  # endpoints on opposite sides in this detour
    for f, parity_d, parity_y in product((0, 1), (-1, 1), (-1, 1)):
        j1 = 1-f-f*parity_y*parity_d
        j2 = 1-f+f*parity_y
        assert j1*j2 == 1-f-f*parity_d
        assert (j1*j2 == -1) == (bool(f) and parity_d == 1)
    # Both graph membership and a local synthesis with restored spectators.
    random = Random(765408)
    edge_info = {frozenset((u, v)):(a,b) for u, v, a, b in edges(n)}
    path = [(x, 0) for x in range(r+1)]
    for _ in range(trials):
        a = {f: random.randrange(8) for f in sites(n)
             if f not in ring and random.random() < 0.94}
        a.update(lifted_cycle(outer, n))
        matter = {v for v in sites(n) if random.randrange(2)}
        initial = dict(a)
        src = set(matter)
        records = reversible_clear(a, n, r)
        for u, v in zip(path, path[1:]):
            f, g = edge_info[frozenset((u, v))]
            assert f not in a and g not in a
            matter.symmetric_difference_update((u, v))
        for f, ell in reversed(records):
            assert f not in a
            assert not compatible(ell, a.get(step(f, DIRS[ell % 4], n), EMPTY))
            a[f] = ell
        assert a == initial and matter ^ src == {i, j}
    # Restricted subspace: two disk parities times clean/activated wall register.
    z = np.diag([1., -1.])
    x = np.array([[0., 1.], [1., 0.]])
    u = np.kron(np.diag([1., 0.]), x) + np.kron(np.diag([0., 1.]), np.eye(2))
    w = np.kron(x, np.eye(2))
    pd = np.kron(np.eye(2), z)
    a = u.T @ pd @ u
    assert np.linalg.norm(a @ w - w @ a, 2) == 2
    print(f"{n}x{n} geometry: nested yes, separated no, cut ring no; "
          f"{trials} reversible trials, wall costs 2 and final costs 4; signal norm 2")
def exact_leaf(n, guard):
    """Construct a maximizing assignment with no access to the oracle sector test."""
    rest = set(sites(n)) - set(guard)
    lab = {}
    while rest:
        base = rest.pop()
        parent = {base: None}
        coords = {base: base}
        todo = deque([base])
        bad = None
        while todo:
            u = todo.popleft()
            for d in DIRS:
                v = step(u, d, n)
                pos = (coords[u][0]+d[0], coords[u][1]+d[1])
                if v in rest:
                    rest.remove(v)
                    parent[v] = u
                    coords[v] = pos
                    todo.append(v)
                elif v in coords and pos != coords[v]:
                    bad = (u, v)
        if bad is None:
            continue
        def parents(v):
            out = []
            while v is not None:
                out.append(v)
                v = parent[v]
            return out
        left, right = map(parents, bad)
        while left[-1] == right[-1]:
            common = left.pop()
            right.pop()
            if not left or not right:
                break
        cycle = left + [common] + right[::-1]
        lab.update(lifted_cycle(cycle, n))
        todo = deque(cycle)
        while todo:
            u = todo.popleft()
            for k, d in enumerate(DIRS):
                v = step(u, d, n)
                if v in parent and v not in lab:
                    lab[v] = (lab[u] + turn(lab[u] % 4, (k + 2) % 4)) % 8
                    todo.append(v)
        assert set(parent) <= set(lab)
    return lab


def complete_guard_check(n=4):
    pts = sites(n)
    counts = Counter()
    for bitmask in range(1 << (n*n)):
        guard = {p for j, p in enumerate(pts) if (bitmask >> j) & 1}
        lab = exact_leaf(n, guard)
        assert set(lab) == worst_set(n, guard)
        assert set(lab).isdisjoint(guard) and frozen(lab, n) == lab
        counts[bool(lab)] += 1
    print(f"{n}x{n} all {sum(counts.values())} control masks: "
          f"{counts[True]} with nonempty maximal frozen completion")
    return counts


def block_test():
    """Exact rotation recipe on an open block, using numerical diagonalization.

    Two neighboring faces, two matter qubits on their shared edge, two
    auxiliary bits, and three symbols per face (vacant, E, N).  Exterior
    faces stay vacant. There is a genuine conditional arrow move.  This
    reduced block is not substituted for the full torus in the theorem.
    """
    alphabet = (-1, 0, 1)
    words = list(product(alphabet, alphabet, (0,1), (0,1), (0,1), (0,1)))
    key = {a:k for k, a in enumerate(words)}
    dim = len(words)

    def toggle(a, move):
        b = list(a)
        if move == "matter":
            if a[:2] != (-1,-1):
                return None
            b[4] ^= 1
            b[5] ^= 1
            face = 0
        elif move in ("aux0", "aux1"):
            face = int(move[-1])
        else:
            face, lab = move
            if a[face] not in (-1, lab):
                return None
            if face == 0 and lab == 0 and compatible(0, a[1]):
                return None
            b[face] = lab if a[face] == -1 else -1
        b[2+face] ^= 1
        return tuple(b)

    def energy(a, lam):
        n = a[4] + a[5] + 8*(a[2]+a[3])
        n += int(a[0] != -1) + int(a[1] != -1)
        if a[0] == 0 and compatible(0, a[1]):
            n -= lam
        return n

    t = 17/60
    v = np.eye(dim, dtype=complex)
    move_pairs = []
    transitions = ["aux0", "aux1"] + list(product((0,1),(0,1))) + ["matter"]
    for move in transitions:
        b = np.zeros((dim, dim))
        for i, a in enumerate(words):
            y = toggle(a, move)
            if y is not None:
                j = key[y]
                b[j,i] = 1
                move_pairs.append((i,j))
                assert toggle(y,move) == a
        assert np.array_equal(b, b.T)
        rot = np.eye(dim) - 2*t*t/(1+t*t)*(b@b) - 2j*t/(1+t*t)*b
        v = rot @ v
    vh = v.T.conj()
    assert np.max(np.abs(vh @ v - np.eye(dim))) < 1e-12
    swap = np.zeros((dim, dim))
    for k, x in enumerate(words):
        swap[key[x[:4]+(x[5],x[4])], k] = 1
    leap = 0.5*(np.eye(dim) - swap)
    assert np.allclose(leap @ leap, leap)
    for lam in [0,1]:
        d = np.array([energy(a, lam) for a in words])
        h = (v * d) @ vh
        assert np.max(np.abs(np.linalg.eigvalsh(h) - np.sort(d))) < 1e-10
        direct = []
        for i,j in move_pairs:
            delta = abs(int(d[i]) - int(d[j]))
            assert 3 <= delta <= 13 and 2*delta % 17
            direct.append(abs(h[i,j]))
        assert min(direct) > 1e-8
        hm = h + sqrt(2)/1000 * (v @ leap @ vh)
        ground = v[:, key[(-1,-1,0,0,0,0)]]
        for matrix in [h,hm]:
            vals = np.linalg.eigvalsh(matrix)
            assert abs(vals[0]) < 1e-10 and abs(vals[1] - 1) < 1e-10
            assert np.linalg.norm(matrix @ ground) < 1e-10
        print(f"{dim}-state kinetic block, lambda={lam}: "
              f"gap 1 before and after exchange, smallest assisted entry {min(direct):.6g}")



def square_spin_tube(n=6):
    """Enumerate possible simple walls inside two narrow tubes for all spin twists."""
    bits = {(x,y):[] for x,y in product(range(2),repeat=2)}
    for direction in [0,1]:
        transverse = 1-direction
        allowed = {f for f in sites(n) if f[transverse] in {0,1,n-1,n-2}}
        allowed -= set(product((0,n-1),repeat=2))  # interior test disk
        # The unguarded set is a connected annular strip with a small disk removed.
        incident = {p:[step(p,d,n) for d in DIRS if step(p,d,n) in allowed]
                    for p in allowed}
        cycles = Counter()
        for start in sorted(allowed):
            stack = [([start], set([start]), 0, 0, None, None)]
            while stack:
                path, seen, disp, turns, first, last = stack.pop()
                for v in incident[path[-1]]:
                    if v < start:
                        continue
                    k, = [l for l in range(4) if step(path[-1], DIRS[l], n)==v]
                    nextdisp = disp+DIRS[k][direction]
                    if v == start:
                        if len(path) >= 4 and path[1] < path[-1]:
                            t = turns+turn(last,k)+turn(k,first)
                            assert t % 4 == 0 and nextdisp % n == 0
                            cycles[(t//4, nextdisp//n)] += 1
                    elif v not in seen:
                        stack.append((path+[v],seen|{v},nextdisp,
                                      turns+(0 if last is None else turn(last,k)),
                                      k if first is None else first, k))
        assert cycles and any(w for (_,w) in cycles)
        for hol in bits:
            can_freeze = any((t+w*hol[direction]) % 2 == 0 for (t,w) in cycles)
            lock = set()
            if can_freeze:
                # Two explicit parallel walls remain, one on either side of i.
                for row in (1,n-2):
                    loop = [(t,row) if direction == 0 else (row,t) for t in range(n)]
                    assert set(loop) <= allowed
                    lifted_cycle(loop,n)
                    assert hol[direction] == 0
                    lock.update(loop)
            pc = primal_components(n, lock)
            outside = (0,n//2) if direction == 0 else (n//2,0)
            bits[hol].append(int(pc[0,0] == pc[outside]))
        print(f"6x6 guarded tube {direction}: {sum(cycles.values())} simple cycles tested")
    for hol, result in bits.items():
        assert hol == tuple(result)
    print("Transfer records, meridian and longitude:",bits)


def sphere_cube():
    """Enumerate tangent-lift sign tables and all simple cycles of a cubical sphere.

    Each vertex of the dual cube is given a positive cyclic ordering of
    half-edges. The sign e(u,v) compares the lift from u with the lift of the
    reverse half-edge at v followed by a positive half turn. Reversing adds
    one. At v, add one when the positive interval between half-edge indices
    wraps through the chosen index zero. The actual tangent turn is this
    interval minus pi. A face must have nontrivial total monodromy.
    """
    pts = list(product((0,1), repeat=3))
    def flip(p,k):
        q=list(p)
        q[k] ^= 1
        return tuple(q)
    adjacent = {}
    for p in pts:
        order=(0,1,2) if sum(p)%2==0 else (0,2,1)
        adjacent[p] = [flip(p,k) for k in order]
    e_index = {e:i for i,e in enumerate(sorted((p,q) for p in pts for q in adjacent[p] if p<q))}
    cycles=[]
    for p in pts:
        stack=[[p]]
        while stack:
            path=stack.pop()
            for v in adjacent[path[-1]]:
                if v == p and len(path)>=3 and path[1]<path[-1]:
                    mask,sign=0,0
                    for a,b,c in zip(path[-1:]+path[:-1],path,path[1:]+path[:1]):
                        mask |= 1 << e_index[min(a,b),max(a,b)]
                        sign ^= int(a>b)
                        sign ^= int(adjacent[b].index(c)<adjacent[b].index(a))
                    cycles.append((len(path),mask,sign))
                elif v > p and v not in path:
                    stack.append(path+[v])
    faces=[c for c in cycles if c[0]==4]
    assert len(faces)==6 and len(cycles)==28
    valid = 0
    for table in range(1<<len(e_index)):
        def locked(c):
            return ((table & c[1]).bit_count()+c[2])%2==0
        if not any(map(locked, faces)):
            valid += 1
            assert not any(map(locked, cycles))
    assert valid == 128
    print(f"Cubical sphere: {valid} frame choices, all {len(cycles)} simple cycles obstructed")


def arf_check():
    for g in range(1,5):
        e=o=0
        for a in range(1<<g):
            for b in range(1<<g):
                total = 0
                for x in range(1<<g):
                    for y in range(1<<g):
                        q=((x & a) ^ (y & b) ^ (x & y)).bit_count() % 2
                        total += (-1)**q
                assert total==2**g*(-1)**((a & b).bit_count()%2)
                if total>0:
                    e+=1
                else:
                    o+=1
        assert e==2**(g-1)*(2**g+1) and o==2**(g-1)*(2**g-1)
        print(f"genus {g}: Arf sign +1 on {e} records, -1 on {o}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertion checks remain active.")
    cycles = check_cycles()
    assert cycles == {"contractible":2912, "essential":11792}
    assert check_patch() == 9**6
    assert exhaustive_graph() == 5442
    complete_guard_check()
    check_geometry()
    block_test()
    sphere_cube()
    square_spin_tube()
    arf_check()
    print("All checks passed.")


if __name__ == "__main__":
    main()
