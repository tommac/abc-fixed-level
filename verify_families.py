"""Check the finite certificates and sample rational maps. Python 3.9+."""
from fractions import Fraction as F
from math import isqrt, gcd


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def curve_check(name, A, B, points, rows):
    for x, y in points:
        check(y*y == x**3 + A*x + B, "point off curve")
    pivots = {}
    for p, alpha, expected in rows:
        check(p > 2 and all(p % t for t in range(2, isqrt(p)+1)), "odd prime")
        check((4*A**3+27*B**2) % p, "bad prime")
        check((alpha**3+A*alpha+B) % p == 0, "not a root")
        bits = ""
        for x, y in points:
            u = (x-alpha) % p
            if not u:
                check(y % p == 0, "expected a two-torsion reduction")
                u = (3*alpha**2 + A) % p
            chi = pow(u, (p-1)//2, p)
            check(chi in (1, p-1), "zero square class")
            bits += "1" if chi == p-1 else "0"
        check(bits == expected, "descent row")
        n = int(bits, 2)
        while n and n.bit_length() in pivots:
            n ^= pivots[n.bit_length()]
        check(n != 0, "dependent row")
        pivots[n.bit_length()] = n
    check(len(pivots) == len(points), "independence matrix")
    print(name, "points and reduction rows verified, binary rank", len(pivots))


def solve(mat):
    """In-place exact elimination of an augmented square system."""
    for i in range(len(mat)):
        j = next(j for j in range(i, len(mat)) if mat[j][i])
        mat[i], mat[j] = mat[j], mat[i]
        mat[i] = [x / mat[i][i] for x in mat[i]]
        for j in range(len(mat)):
            if i != j:
                mat[j] = [x - mat[j][i]*y for x, y in zip(mat[j], mat[i])]
    return [row[-1] for row in mat]


def product(a, b):
    out = [F(0)] * (len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def rational_map(p, pure):
    # Solve with R(0)=1. H=((1-z)/(1+z))^t has (1-z^2)H'=-2tH.
    k = (p-1)//2
    t = F(p, 2) if pure else F(1, 2*p)
    h = [F(1), -2*t]
    for j in range(1, p):
        h.append(((j-1)*h[j-1]-2*t*h[j])/(j+1))
    rows = [[h[i-j] if i >= j else F(0) for j in range(1, k+1)] + [-h[i]]
            for i in range(1, p, 2)]
    R = [F(1)] + solve(rows)
    check(R[-1] != 0 and sum(R) and sum((-1)**i*x for i,x in enumerate(R)),
          "degree or exceptional roots")
    # The two polynomials are A(z) and A(-z). Verify the exact order at zero.
    A = [F(1)]
    for _ in range(p):
        A = product(A, [1, -1] if pure else R)
    A = product(A, R if pure else [1, -1])
    check(next(i for i in range(1, len(A), 2) if A[i]) == p, "index at zero")
    if pure:
        check(len(A)-1 == p+k and len(A) % 2 == 1, "simple point at infinity")
        # Orbit of infinity under permutations of 0,1,-1 is infinity,1/3,-1/3.
        # These are the three preimages of 0,1,infinity, in some order.
        val = lambda z: sum(a*z**i for i,a in enumerate(A))
        check(bool(val(F(1, 3))) != bool(val(F(-1, 3))), "rational preimages")
    else:
        check(len(A)-1 == 1+p*k, "degree of second map")
    return len(A)-1


def main():
    check(all(854 % (p*p) for p in range(2, isqrt(854)+1)), "squarefree D")
    check(680**3 < 432*854**2 < 681**3, "cube test")
    curve_check("B3", 0, -432*854**2, [(732,8784),(777,12411),(1281,42273)],
                [(5,3,"001"), (23,1,"011"), (29,19,"101")])
    curve_check("B4", -1254**2, 0,
                [(-1254,0),(0,0),(-912,25992),(-528,26136),(1650,43560)],
                [(5,1,"10100"),(5,4,"10010"),(7,0,"11101"),
                 (7,1,"11010"),(13,0,"10110")])
    for p in (3,7,11,19,23,31):
        print("Pure-cycle map", p, "degree", rational_map(p, True))
    for m in (5,10,13,17,25,26):
        p = m // gcd(m, 2)
        d = m*rational_map(p, False)
        if m == 5:
            check(F(2, m*d) == F(2, 275), "gap at five")
        print("Composed map", m, "degree", d, "gap", F(2, m*d))


if __name__ == "__main__":
    main()
