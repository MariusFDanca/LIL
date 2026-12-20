# Changelog

## 2.1.0 — 2026-12-20

- Preassemble interior and boundary quadrature weights and store history kernels in the order required by the time-stepping loop.
- Evaluate the predictor and corrector history together using a matrix product.
- Store RHS history in a column-major layout suited to long component histories.
- Eliminate repeated corrector-row construction.
- Preserve the mathematical scheme, full memory, public API, fixed-point convergence criterion and order-grouping behavior.
- Add a vectorized ABM PECE baseline, reproducible work–precision benchmark and recorded results.
- Numerical checks: the manufactured non-commensurate test retained the same reported maximum error and identical iteration counts, with an observed speedup of 8.06× relative to the reference implementation. The three scalar benchmark convergence orders remained consistent with the previously observed behavior.

The implementation still has O(N²) direct history cost. Reordering floating-point operations can change roundoff; long sensitive trajectories need not agree pointwise.
