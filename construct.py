"""Rebuild the four codes from their definition and write them to codes/.

Field: GF(9) = GF(3)[w]/(w^2 + 2w + 2), so w^2 = w + 1 (Magma's default GF(9)).
An element a + b*w is stored as the integer a + 3b:
    0 1 2 3 4   5   6  7    8
    0 1 2 w w+1 w+2 2w 2w+1 2w+2      (that is: 3=w, 4=w^2, 7=w^3, 2=w^4, 6=w^5, 8=w^6, 5=w^7)

Each code is a one-generator quasi-twisted code.  Its parameters are
    m    block length                 ell  number of blocks, so n = m * ell
    c    the twist constant           g    a divisor of x^m - c of degree m - 12
    fs   one polynomial of degree at most 11 for each block
Polynomials are lists of coefficients of x^0, x^1, ...

The first row of the generator matrix is
    ( g*fs[0] | g*fs[1] | ... | g*fs[ell-1] ),   each product reduced modulo x^m - c,
and row i+1 is row i multiplied by x modulo x^m - c in every block.  For c = 1 this is a cyclic
shift of every block and the code is quasi-cyclic.

Needs only Python 3.  Usage: python construct.py
"""
CODES = {
    'gf9_100_12_68': dict(
        m=20, c=7,
        g=[8, 0, 3, 0, 8, 0, 8, 0, 1],
        fs=[[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [7, 8, 6, 7, 4, 5, 2, 6, 2, 3, 5, 6],
            [1, 6, 6, 0, 7, 5, 8, 2, 4, 2, 7, 1],
            [4, 2, 7, 3, 4, 0, 3, 7, 7, 6, 6, 7],
            [5, 8, 1, 0, 8, 8, 5, 5, 0, 4, 7, 4]]),
    'gf9_110_12_76': dict(
        m=22, c=1,
        g=[2, 1, 2, 2, 1, 2, 2, 2, 1, 1, 1],
        fs=[[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [6, 6, 1, 1, 6, 4, 3, 5, 5, 2, 6, 7],
            [5, 8, 3, 3, 7, 6, 6, 8, 5, 7, 2, 4],
            [4, 5, 0, 6, 1, 6, 7, 8, 3, 7, 5, 7],
            [0, 7, 6, 4, 4, 4, 5, 7, 2, 4, 3, 6]]),
    'gf9_115_12_80': dict(
        m=23, c=1,
        g=[2, 2, 2, 1, 1, 0, 2, 0, 2, 0, 0, 1],
        fs=[[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [4, 0, 8, 8, 5, 7, 8, 3, 0, 6, 6, 8],
            [6, 8, 4, 7, 8, 3, 5, 5, 8, 3, 7, 2],
            [2, 2, 8, 5, 3, 1, 8, 8, 6, 2, 7, 5],
            [7, 3, 8, 6, 6, 0, 1, 4, 0, 2, 3, 5]]),
    'gf9_123_12_87': dict(
        m=41, c=1,
        g=[2, 5, 3, 5, 8, 0, 1, 7, 2, 1, 5, 0, 6, 5, 0, 0, 7, 3, 0, 7, 2, 1, 5, 2, 0, 4, 7, 6, 7, 1],
        fs=[[1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [6, 3, 8, 6, 2, 8, 6, 8, 5, 1, 4, 6],
            [8, 6, 5, 1, 5, 4, 0, 7, 1, 7, 7, 7]]),
}
K = 12


def add(x, y):
    return (x % 3 + y % 3) % 3 + 3 * ((x // 3 + y // 3) % 3)


def mul(x, y):
    a, b, c, d = x % 3, x // 3, y % 3, y // 3
    return (a * c + b * d) % 3 + 3 * ((a * d + b * c + b * d) % 3)


def neg(x):
    return (-(x % 3)) % 3 + 3 * ((-(x // 3)) % 3)


INV = {x: y for x in range(1, 9) for y in range(1, 9) if mul(x, y) == 1}


def polymulmod(a, b, m, c):
    """a*b modulo x^m - c."""
    out = [0] * m
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if x and y:
                t, e = mul(x, y), i + j
                while e >= m:               # x^m = c
                    e -= m
                    t = mul(t, c)
                out[e] = add(out[e], t)
    return out


def divides_xm_minus_c(g, m, c):
    """True if the monic polynomial g divides x^m - c."""
    r = [neg(c)] + [0] * (m - 1) + [1]
    dg = len(g) - 1
    assert g[dg] == 1
    for e in range(m, dg - 1, -1):
        f = r[e]
        if f:
            for i in range(dg + 1):
                r[e - dg + i] = add(r[e - dg + i], neg(mul(f, g[i])))
    return not any(r)


def rank(rows):
    rows = [r[:] for r in rows]
    n, rk = len(rows[0]), 0
    for col in range(n):
        piv = next((r for r in rows if r[col]), None)
        if piv is None:
            continue
        rows.remove(piv)
        piv = [mul(INV[piv[col]], x) for x in piv]
        for r in rows:
            if r[col]:
                f = neg(r[col])
                for i in range(n):
                    if piv[i]:
                        r[i] = add(r[i], mul(f, piv[i]))
        rows = [r for r in rows if any(r)]
        rk += 1
    return rk


def code(m, c, g, fs):
    assert divides_xm_minus_c(g, m, c), 'g should divide x^m - c'
    assert len(g) - 1 == m - K
    blocks = [polymulmod(g, f, m, c) for f in fs]
    rows = []
    for _ in range(K):
        rows.append([x for b in blocks for x in b])
        blocks = [[mul(c, b[-1])] + b[:-1] for b in blocks]      # multiply by x modulo x^m - c
    assert rank(rows) == K, 'the code should have dimension 12'
    return rows


def write(path, rows, title):
    with open(path, 'w', newline='') as f:
        f.write('# %s' % title + chr(10) + '9 %d %d' % (len(rows[0]), len(rows)) + chr(10))
        for r in rows:
            f.write(' '.join(map(str, r)) + chr(10))


if __name__ == '__main__':
    for name, p in CODES.items():
        rows = code(**p)
        n, d = len(rows[0]), int(name.split('_')[-1])
        kind = 'quasi-cyclic' if p['c'] == 1 else 'quasi-twisted'
        write('codes/%s.txt' % name, rows,
              '[%d,12,%d] code over GF(9), %s, %d blocks of length %d; integer a+3b means a+b*w, w^2=w+1'
              % (n, d, kind, len(p['fs']), p['m']))
        print('wrote codes/%s.txt' % name)
