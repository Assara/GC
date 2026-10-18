# Seven cycles and the boundary

Convention: (c,d)=(0,1), no hairs, 4 vertices, 9 edges; coefficients over Q.
Each edge (a,b) points from b to a. The order shown fixes the odd-edge orientation.

C1 = G1: (0, 0), (0, 3), (1, 1), (1, 3), (2, 1), (2, 2), (3, 0), (3, 2), (3, 3)
C2 = G3: (0, 1), (0, 3), (1, 1), (1, 3), (2, 0), (2, 2), (3, 0), (3, 2), (3, 3)
C3 = G4: (0, 1), (0, 3), (1, 2), (1, 3), (2, 0), (2, 1), (3, 0), (3, 2), (3, 3)
C4 = G6: (0, 2), (0, 3), (1, 0), (1, 3), (2, 1), (2, 2), (3, 0), (3, 1), (3, 3)
C5 = G8: (0, 2), (0, 3), (1, 1), (1, 3), (2, 0), (2, 2), (3, 0), (3, 1), (3, 3)
C6 = G9: (0, 2), (0, 3), (1, 2), (1, 3), (2, 0), (2, 1), (3, 0), (3, 1), (3, 3)

C7 = G2 + G7
G2: (0, 1), (0, 3), (1, 0), (1, 3), (2, 1), (2, 2), (3, 0), (3, 2), (3, 3)
G7: (0, 2), (0, 3), (1, 1), (1, 3), (2, 0), (2, 1), (3, 0), (3, 2), (3, 3)

B (three vertices, eight edges): (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)
dB = -2 G2 -4 G6 -2 G7 = -2 C7 -4 C4.

All cycles are linear combinations of C1,...,C7.
All boundaries are multiples of C7+2 C4; C1,...,C6 give a cohomology basis.
Verified by exact Fraction Gaussian elimination over Q: incoming rank 1, outgoing rank 2,
cycle basis rank 7, and rank of [boundary,C1,...,C6] equals 7.

Rebuild PDF and rerun the rational checks: python3 build.py (requires rsvg-convert).
