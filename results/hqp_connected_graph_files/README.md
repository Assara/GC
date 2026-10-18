# Connected hoQPois graph files

Generation only: no differential construction, rank or homology computations.
Connected unsigned orbits under vertex, internal-edge and independent input/output hair permutations. Tadpoles and parallel edges included. Sign-zero graphs retained.
Every file has a set header, hqpGraph parameter header and uint64 count, followed by contiguous one-byte half-edge entries. There are no coefficients. Use hqpGraphGeneration/GraphFiles.hpp to read files.
Folders H count all half-edges: H=2*(IO+E). Each binary file is one IO/E layer at fixed V,H.
Eight workers. The recorded survey used a 10 GiB process-memory cap; this cap has now been removed from the launcher. Completed files survive a failed case.
Peak RSS is sampled cumulatively at saved-layer boundaries; a later failed layer may have used more memory.

| Case | Files | Status | Total graphs | Disk MiB | Peak RSS MiB | Seconds |
|---|---:|---|---:|---:|---:|---:|
| V6_H24 | 8 | complete | 30,563 | 0.70 | 8.2 | 0.04 |
| V6_H26 | 9 | complete | 502,040 | 12.45 | 72.4 | 1.00 |
| V6_H28 | 10 | complete | 4,572,890 | 122.11 | 258.4 | 11.87 |
| V7_H28 | 9 | complete | 351,596 | 9.39 | 69.0 | 0.93 |
| V7_H30 | 10 | complete | 7,353,854 | 210.40 | 364.1 | 25.29 |
| V7_H32 | 11 | complete | 83,707,143 | 2554.54 | 2400.7 | 297.11 |
| V8_H32 | 10 | complete | 4,503,889 | 137.45 | 294.8 | 18.78 |
| V8_H34 | 11 | complete | 116,231,660 | 3768.80 | 4391.0 | 506.04 |
| V8_H36 | 4 | partial | 24,803,694 | 851.57 | 2226.5 | 72.94 |
