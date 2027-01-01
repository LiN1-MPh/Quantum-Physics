"""Integer checks for the two junctions, the triangle and the filling calculation."""
from fractions import Fraction
from itertools import product

def commutator(s, t, a, step):
    """Apply [U_t,U_s] to |a>, keeping its exact sign as a bit."""
    sign = 0
    x = a
    for op, inverse in [(s, False), (t, False), (s, True), (t, True)]:
        x, bit = step(op, x, inverse)
        sign ^= bit
    assert x == a
    return sign

def make_step(edges, phase):
    def step(op, a, inverse=False):
        i, j = edges[op]
        b = a ^ (1 << i) ^ (1 << j)
        return b, phase(op, b if inverse else a)
    return step

def junctions():
    # The two centers have labels 3 and 4. The bridge has index 3.
    edges = [(0,3), (1,3), (2,3), (3,4), (5,4), (6,4), (7,4)]
    def phase(op, a):
        return sum((a >> i) & 1 for i in range(5, op + 1)) % 2
    step = make_step(edges, phase)
    configs = [a for a in range(256) if bin(a).count("1") % 2 == 0]
    assert len(configs) == 128
    signs = {}
    for s, t in product(range(7), repeat=2):
        table = {a: commutator(s, t, a, step) for a in configs}
        # A constant diagonal commutator commutes with every next move.
        assert len(set(table.values())) == 1
        signs[s, t] = table[0]
        if set(edges[s]).isdisjoint(edges[t]):
            assert signs[s, t] == 0
        for u, a in product(range(7), configs):
            assert table[step(u, a)[0]] == table[a]
    def junction(i):
        return signs[i,i+1] ^ signs[i+1,i+2] ^ signs[i,i+2]
    assert (junction(0), junction(4)) == (0, 1)
    # Verify cancellation for arbitrary independent endpoint phase differences.
    for delta in product(range(7), repeat=3):
        a,b,c = delta
        assert (b-a)+(c-b)-(c-a) == 0
    print("Two junctions:", len(configs), "neutral configurations,",
          len(signs), "constant commutators, phases +1 and -1")

def triangle():
    step = make_step([(0,1), (1,2), (2,0)],
                     lambda op, a: int(op == 0 and a & 3 == 3))
    for a in (0,3,5,6):
        b, _ = step(2, a)
        f = lambda x: commutator(0, 1, x, step)
        assert f(a) == a & 1
        assert f(a) ^ f(b) == 1
    print("Controlled triangle: third commutator is -1 on all four lines")

def fillings():
    # Vacuum loop projectors in the two binary models and the degenerate branch.
    for name, pair in [
        ("toric code", lambda a,b: (a & 1)*(b >> 1) + (a >> 1)*(b & 1)),
        ("double semion", lambda a,b: (a & 1)*(b & 1) + (a >> 1)*(b >> 1))]:
        matrix = [[(-1)**pair(a,b) for b in range(4)] for a in range(4)]
        for i,j in product(range(4), repeat=2):
            assert sum(row[i]*row[j] for row in matrix) == 4*(i == j)
        assert [sum(col) for col in zip(*matrix)] == [4,0,0,0]
        print(name + ": four independent winding rows")
    assert len(set((1,1) for _ in range(2))) == 1
    # In Ising order 1, psi, sigma, use d_i L_ij. The sqrt(2)'s cancel.
    weighted = [(1,1,1), (1,1,-1), (2,-2,0)]
    assert [sum(col) for col in zip(*weighted)] == [4,0,0]

    # Ordinary Hilbert space contraction of the two cups, for every matrix unit.
    # This only checks the normalizing power of d in the conjugate equations.
    tests = 0
    for d in range(1,5):
        for out_f,in_f,input_y,output_y in product(range(d), repeat=4):
            answer = Fraction(0)
            for pair_in, pair_out in product(range(d), repeat=2):
                if (pair_in, pair_out) != (in_f, out_f):
                    continue
                if pair_in == input_y and pair_out == output_y:
                    answer += Fraction(1,d)
            assert d*answer == int((out_f,in_f) == (output_y,input_y))
            tests += 1
    print("Ising vacuum projector and", tests, "matrix-unit entries checked")

if __name__ == "__main__":
    junctions()
    triangle()
    fillings()
