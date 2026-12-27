# Cycle 1 compiled-kernel corpus

`kernel-corpus.R` constructs small deterministic inputs and returns one semantic
payload per registered C++ wrapper. Pointer addresses, temporary paths and timing
fields are excluded. Hardware/OpenMP diagnostics remain platform metadata.

The tests compare requested thread counts 1 and 2 on CRAN and 1 and 8 in a
`skip_on_cran()` maintainer test. Serial wrappers are repeated under both settings;
this does not imply that they execute in parallel. Existing upstream parity tests
remain the correctness oracles. These fixtures establish identity for their
specified inputs, not for every possible workload or across untested platforms.

The CI hash script serialises each payload using XDR R serialisation version 2
and computes SHA-256. The initial local evidence is Windows x86-64, GCC 14.3.0,
R 4.6.2. Linux GCC/clang and macOS results remain `PENDING_CI_RUN` until collected.
