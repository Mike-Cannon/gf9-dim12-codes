# Four linear codes of dimension 12 over GF(9): [100,12,68], [110,12,76], [115,12,80], [123,12,87]

**Author:** Mike Cannon (independent researcher, https://github.com/Mike-Cannon)
**Date:** 28 November 2026
**DOI:** [10.5281/zenodo.24632117](https://doi.org/10.5281/zenodo.24632117)
**Repository:** https://github.com/Mike-Cannon/gf9-dim12-codes

## Result

We give four explicit dimension-12 linear codes over GF(9) whose minimum distances improve the
corresponding lower bounds in Grassl’s tables by one as of 28 November 2026. We found no
earlier public construction attaining these distances at the same lengths and dimension. Six
further lower-bound improvements follow by puncturing or extension.

| Code | Lower bound in [1] | Entry in [1] dated | Upper bound in [1] | Words of minimum weight | Structure |
|---|---|---|---|---|---|
| [100,12,68] | 67 | 2003-10-28 | 79 | 2 240 | quasi-twisted, 5 blocks of length 20 |
| [110,12,76] | 75 | 2004-09-12 | 88 | 2 816 | quasi-cyclic, 5 blocks of length 22 |
| [115,12,80] | 79 | 2004-09-10 | 92 | 2 208 | quasi-cyclic, 5 blocks of length 23 |
| [123,12,87] | 86 | 2018-04-30 | 99 | 3 608 | quasi-cyclic, 3 blocks of length 41 |

None of the codes is known to be optimal.

**Codes that follow.** Deleting one or two coordinates of a code lowers its minimum distance
by at most one each time, and adding a zero coordinate keeps it. This gives six further
parameter sets above the lower bounds shown in [1] on the same date:

| Code | From | Lower bound in [1] |
|---|---|---|
| [109,12,75] | [110,12,76], one coordinate deleted | 74 |
| [113,12,78] | [115,12,80], two coordinates deleted | 77 |
| [114,12,79] | [115,12,80], one coordinate deleted | 78 |
| [121,12,85] | [123,12,87], two coordinates deleted | 84 |
| [122,12,86] | [123,12,87], one coordinate deleted | 85 |
| [124,12,87] | [123,12,87], one zero coordinate added | 86 |

Deleting a coordinate of the [100,12,68] code gives a [99,12,67] code. That parameter set is
**not** claimed here: a [99,12,67] code over GF(9) was published by R. Pinho on 6 November
2026 [6], although [1] still showed 66 on 28 November.

The claim is a comparison with the bounds displayed in [1] on that date. It is not a claim
that nobody has found such codes; see "Earlier work" below.

## Construction

Let GF(9) = GF(3)[w]/(w^2 + 2w + 2), so that w^2 = w + 1 and w is primitive.

Each code is a one-generator quasi-twisted code. Fix a block length m, a number of blocks l,
a constant c in GF(9) and a divisor g of x^m - c of degree m - 12. Choose polynomials
f_1 = 1, f_2, ..., f_l of degree at most 11. The code is spanned by the row

    ( g*f_1 | g*f_2 | ... | g*f_l ),     each product reduced modulo x^m - c,

and its images under multiplication by x modulo x^m - c in every block. It has length m*l and
dimension 12. When c = 1 the code is quasi-cyclic.

| Code | m | l | c | g and the f_i |
|---|---|---|---|---|
| [100,12,68] | 20 | 5 | w^3 | in `construct.py` |
| [110,12,76] | 22 | 5 | 1 | in `construct.py` |
| [115,12,80] | 23 | 5 | 1 | in `construct.py` |
| [123,12,87] | 41 | 3 | 1 | in `construct.py` |

The construction is standard; searches of this kind over one-generator quasi-cyclic and
quasi-twisted codes have produced many entries of [1] and of Chen's database [2]. Nothing in
the method is new. What is reported here is four particular choices of the f_i.

Two remarks on individual codes:

- **Length 123.** The entry [123,12,86] in [1] is the code of Aydin, Bakbouk and Lambrinos
  [3], which is also quasi-cyclic with 3 blocks of length 41. The code here is another member
  of the family they searched, with distance one larger.
- **Length 115.** The last of the five blocks, taken alone, spans a code of dimension 11, not
  12. The code as a whole has dimension 12.

## Earlier work on these parameters

- The lower-bound entries in [1] for these four lengths are dated 2003 and 2004, and 2018 for
  length 123 (from [3]).
- R. Pinho [6] published a [99,12,67] code over GF(9), obtained by Construction X, on
  6 November 2026, together with [106,12,72], [92,13,61] and [85,15,54]. See above.
- An earlier deposit by the author [9] gives [107,12,74] and three codes derived from it, at
  lengths 105 to 108. Those codes do not imply any of the parameters above.
- We found no code over GF(9) with these lengths and dimension reaching these distances in
  [1], [2], [3], [5], [6], [7], [9], in the public repositories and results pages [10], [11],
  [12], or in a search of recent papers.
- The four parameter sets do not follow from entries of [1] by puncturing, shortening, adding
  coordinates or taking subcodes.
- **Not checked.** Whether [100,12,68] or [124,12,87] could also be obtained by Construction X
  [4] from codes already in [1]. The numbers in [1] would allow it if, for example, a [98,12,66]
  code there contained a [98,11,68] code, or a [123,12,86] code contained a [123,11,89] code.
  We did not test this, and the constructions described in [1] do not claim it.
- The search for earlier work was not exhaustive, and [1] does not yet show some codes that
  others have reported in recent months. Codes with these parameters may exist elsewhere.

## Files

| File | Contents |
|---|---|
| `codes/gf9_100_12_68.txt` (and 110, 115, 123) | Generator matrices |
| `construct.py` | Rebuilds the four matrices from m, c, g and the f_i. Needs only Python 3. |
| `verify/` | A program that visits every codeword (one per scalar multiple) and reports the weight distribution |
| `verification_output.txt` | Its output for the four codes |
| `magma/` | Input for Magma [8], and the record of a piecewise check of all four codes in the Magma calculator |

**Matrix format.** A comment line, then `9 n k`, then k rows of n integers. The integer a + 3b
stands for the field element a + b*w:

    0 1 2 3 4   5   6  7    8
    0 1 2 w w+1 w+2 2w 2w+1 2w+2

Row 1 is the row displayed under "Construction"; row i+1 is row i multiplied by x.

## Verification

**What a reader can check from this deposit.**

1. `construct.py` rebuilds the four matrices from the polynomials. It checks that g divides
   x^m - c and that the rank is 12.
2. The program in `verify/` visits all (9^12 - 1)/8 = 35 303 692 060 codewords up to scalar
   multiples and counts weights. Its output, in `verification_output.txt`, gives minimum
   distances 68, 76, 80 and 87, with 2 240, 2 816, 2 208 and 3 608 words of minimum weight,
   and the full weight distributions (the zero word is not counted).

       cd verify
       cargo build --release
       target/release/gf9_enum ../codes/gf9_123_12_87.txt 0 16

   The last argument is the number of threads. A run took about 25 seconds per code with 16
   threads on the machine used. The line "min-weight word coefficients" shows one example
   word and can differ from run to run.
3. **Magma.** Each of the four codes was checked in the Magma online calculator (V2.29-10) by
   splitting it into 820 subcodes of dimension 9 that together contain every codeword.
   `MinimumDistance` returned 68, 76, 80 and 87 respectively for every one of the 820
   subcodes. The argument, the scripts and the saved answers are in `magma/`; only the parsed
   answers were kept, not the calculator's raw replies. The four `gf9_*.m` files, which call
   `MinimumDistance` on the whole codes, have not been run to completion: the calculator stops
   after 60 seconds and the author has no Magma licence.

The six codes that follow by deleting or adding coordinates were not checked separately; their
distances are the guaranteed lower bounds.

**What the author reports but this deposit does not show.** Three other programs gave the
same four minimum distances and the same numbers of words of minimum weight: the search
program that found the codes (bit-sliced arithmetic on GPU), and two enumeration programs
written from scratch by AI systems from two different developers, each given only the
matrices and asked to try to refute the claim. Those two reviews also read [1] on
28 November 2026 and searched for earlier work; the credit to [6] for [99,12,67] comes from
them.

## How the codes were found, and use of AI

The codes came from a random search on 27 and 28 November 2026. For each of 506 choices of
(m, l, c, g) giving dimension 11 or 12 and length between 60 and 130, polynomials f_i were
drawn at random and the exact minimum distance of each code was computed by exhaustive
enumeration on GPUs. The 22 choices that came closest to the bounds of [1] were then searched
for ten minutes each. Codes exceeding the bound of [1] appeared at the four lengths above:
17 codes at length 100, 25 at length 110, 39 at length 115 and 44 at length 123. For each
length this deposit gives the one with the fewest words of minimum weight. No code of
dimension 11 exceeding a bound was found.

The search, construction and verification programs were written and run by AI coding agents
under the author's direction, on a mix of owned and rented hardware. AI systems from two
different developers were used as independent reviewers.

The parameters and weight distributions stated above do not rest on trust in these tools:
they can be confirmed with the files in this deposit.

## References

1. M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*,
   http://www.codetables.de. Accessed 28 November 2026.
2. E. Z. Chen, *Online database of quasi-twisted codes*, http://databases.cs.hkr.se/qtcodes/.
   Accessed 28 November 2026.
3. N. Aydin, G. Bakbouk and J. G. G. Lambrinos, New linear codes over non-prime fields,
   *Cryptogr. Commun.* 11 (2019), 891-902. doi:10.1007/s12095-018-0333-2
4. N. J. A. Sloane, S. M. Reddy and C.-L. Chen, New binary codes, *IEEE Trans. Inform. Theory*
   18 (1972), 503-510.
5. S. Cochinescu, New linear codes over GF(7), GF(8) and GF(9) from quasi-cyclic codes and
   Construction X, arXiv:2611.14433 (2026).
6. R. Pinho, *math-certificates*, https://github.com/rpinho/math-certificates, folder
   `codetables/`. Accessed 28 November 2026.
7. C. Yu and S. Zhu, Construction of new linear codes with good parameters from group rings
   and skew group rings, *Discrete Math.* 348 (2025), 114349, and the file
   https://github.com/Yucong1234/Generator_matrix_of_new_linear_codes.
8. W. Bosma, J. Cannon and C. Playoust, The Magma algebra system I: The user language,
   *J. Symbolic Comput.* 24 (1997), 235-265.
9. M. Cannon, *A linear [107,12,74] code over GF(9)*, Zenodo (2026).
   doi:10.5281/zenodo.24611880
10. https://github.com/Leo-Strijbos/codetables. Accessed 28 November 2026.
11. https://github.com/Foundation-0/gfq-codes. Accessed 28 November 2026.
12. https://quantavane.com/results/codes. Accessed 28 November 2026.

## Licence

The generator matrices (including the copies inside the Magma files) and this text:
CC BY 4.0. The programs: MIT licence. See `LICENSE.txt`.
