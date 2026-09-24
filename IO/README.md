# I/O and errors

Project builds use `-fno-exceptions`. Fatal input, dimension, corruption, and I/O
errors call `gc_io::fail`: write a diagnostic to stderr and exit with status 1.
Recoverable operations retain their existing bool/optional/status results.
Checkpoint capacity failures save before exiting; restart with more capacity.
Tests check rejection and interruption in child processes, then resume from disk.

`File.hpp` provides read-only mmap input and growing shared mmap output. Output
reserves disk space before touching mapped pages, checks sizes, and removes spare
capacity on flush/close. Empty files are supported. Binary writes preserve their
bytes; text formatting uses `to_chars`, with six significant digits by default.
The fixed-size, checksummed archive backend remains in `VectorSpace/mmap_archive.hpp`.
No file encoding or archive version changes are introduced by these helpers.

`Directory.hpp` supplies POSIX directory operations for graph generation.
Kernel memory-budget files use checked `read`, because procfs/cgroup files are not
ordinary mmap-able files. Other code can retain filesystem path types through
`Filesystem.hpp`, which uses error-code overloads for filesystem operations.
C++ streams are used only for diagnostic/progress logs and log-capture tests.

`LinearProbeTable.hpp` uses `linear_probe_set` to index stable keyed values.
Its sorted pointer index retains deterministic stage/group iteration; keys are
immutable. Removing a stage rebuilds the small index, not the stored graph sets.
