Magma checks
============

gf9_*.m
    Each file defines one of the four codes and calls MinimumDistance. Use these in a licensed
    copy of Magma. They have NOT been run to completion by the author: in the free online
    calculator the computation does not finish within its 60-second limit.

Piecewise check of all four codes in the Magma online calculator
    A code C of dimension 12 is split into 820 subcodes. Write a message as (u, v) with u its
    first 8 coordinates and v its last 4. Let D be spanned by the first 8 rows of the
    generator matrix and let T be its last 4 rows. For each of the (9^4 - 1)/8 = 820 points v
    of the projective space PG(3,9), the subcode <D, vT> has dimension 9. A nonzero codeword
    with v = 0 lies in D, which is inside every subcode; one with v nonzero lies in the
    subcode of the point proportional to v. So d(C) is the smallest of the 820 minimum
    distances.

    magma_piece.py   writes the Magma input for a range of pieces; it reads the matrix
                     ../codes/<name>.txt
    magma_run.py     sends the pieces to the calculator, a few at a time, and saves the answers
    pieces_<name>_s4.json    the minimum distance Magma returned for each piece
    run_log_<name>.txt       the progress log of the run (times are UTC, 28 November 2026)

    The runs were started with:   python magma_run.py <name> 4 6

RESULT: complete, 28 November 2026.

    Code             Pieces      Answer for every piece    Hence
    gf9_100_12_68    1 to 820    68                        d = 68
    gf9_110_12_76    1 to 820    76                        d = 76
    gf9_115_12_80    1 to 820    80                        d = 80
    gf9_123_12_87    1 to 820    87                        d = 87

What was kept
    Only the parsed minimum distance of each piece was kept, not the calculator's raw replies.
    Each code was done in a single uninterrupted run, two codes at a time. The matrices in
    ../codes are the ones the pieces were built from; the comment line at the top of each
    matrix file was reworded afterwards, and the docstring of magma_run.py was edited. The
    Magma statements sent to the calculator are the ones magma_piece.py writes.

    The content of the check is that no piece goes below the stated distance.
