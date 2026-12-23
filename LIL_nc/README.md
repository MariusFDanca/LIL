LIL_nc: Implicit quadratic LIL solver for non-commensurate Caputo fractional differential equations

LIL_nc is a MATLAB solver for systems of commensurate and non-commensurate Caputo fractional differential equations with fractional orders 0 < αᵢ < 1. The method is based on an implicit quadratic Lagrange Interpolation at the Last step (LIL) predictor–corrector scheme derived from the Volterra integral formulation of the problem.

The first interval is treated by linear startup interpolation, while all subsequent intervals use backward quadratic Lagrange interpolation. The resulting implicit corrector retains the full Volterra memory and is solved by fixed-point iteration. A fractional Adams–Bashforth predictor is used as the initial guess for the nonlinear iteration.

To improve computational efficiency, equal or nearly equal fractional orders are automatically grouped, allowing the corresponding quadrature weights to be shared among system components. If the fractional order is supplied as a scalar, the same order is automatically assigned to all system components, making the solver directly applicable to commensurate systems.

The routine returns the numerical solution, the number of fixed-point iterations required at each time step, and additional diagnostic information, including the detected groups of fractional orders. The implementation terminates if the prescribed convergence tolerance is not achieved within the maximum number of iterations, thereby preventing the propagation of unconverged implicit iterates.

The theoretical formulation, convergence analysis, numerical experiments, and implementation details are presented in [1].

**LIL_nc extends LIL to non-commensurate systems, with automatic grouping of equal or nearly equal fractional orders**

[1] M.-F. Danca, A High Order Method for Caputo Fractional Differential Equations, Communications in Analysis and Mechanics, 2026, accepted.

## Performance update — Version 2.1.0

The original numerical method, full-memory formulation, and solver interface are preserved.

In a non-commensurate test problem, the optimized implementation achieved an **8.06-fold speedup**, with unchanged reported numerical accuracy and identical iteration counts.


## Numerical benchmarks

Three test problems are considered for the Caputo fractional differential equation

<sup>C</sup>D<sub>t</sub><sup>α</sup>y(t) = f(t,y),

with α = 0.5, t ∈ [0,1], and y(0) = 0.

### Example 1 — Smooth polynomial solution

f(t,y) = [Γ(5)/Γ(5−α)] · t<sup>4−α</sup> + [Γ(6)/Γ(6−α)] · t<sup>5−α</sup>

**Exact solution:** y(t) = t<sup>4</sup> + t<sup>5</sup>.

### Example 2 — Smooth solution with weakly singular forcing

f(t,y) = [Γ(3)/Γ(3−α)] · t<sup>2−α</sup> + sin(y) − sin(t<sup>2</sup>)

**Exact solution:** y(t) = t<sup>2</sup>.

### Example 3 — Mildly weakly singular solution

f(t,y) = Γ(2+α) · t + [Γ(3)/Γ(3−α)] · t<sup>2−α</sup>

**Exact solution:** y(t) = t<sup>1+α</sup> + t<sup>2</sup>.

## Experimental convergence orders

| Example | ABM PECE | LIL_nc v2.1.0 | FDE12 |
|---|---:|---:|---:|
| 1 | 2.000 | **2.998** | 1.998 |
| 2 | 1.497 | **2.005** | 1.997 |
| 3 | 1.999 | 2.000 | 1.997 |

## Convergence and work–precision diagrams

![Convergence and work-precision diagrams](WorkPrecision_LIL.png)

For Example 1, at a target maximum nodal error of 10⁻⁸, LIL_nc achieved a computational speedup of approximately **73.5** relative to ABM PECE and **20.4** relative to FDE12 on the tested mesh sequence.

Computational efficiency depends on solution regularity, requested accuracy, and implementation. In particular, FDE12 benefits from FFT-based acceleration of the memory terms, whereas the current optimized implementation of LIL_nc does not yet incorporate FFT acceleration. The reported execution times therefore reflect the performance of the current software implementations rather than the intrinsic computational efficiency of the underlying numerical methods.

The ABM baseline uses a single PECE correction; LIL_nc and FDE12 use iterative correction.


## Reproducing the numerical experiments

Run `work_precision_LIL.m` in MATLAB.

- [Optimized LIL solver](LIL_nc.m)
- [Vectorized ABM PECE solver](ABM_PECE_fast.m)
- [Benchmark script](work_precision_LIL.m)
- [Recorded numerical results](benchmark_results.csv)
- [Version history](CHANGELOG.md)

FDE12 must be downloaded separately from [MATLAB Central](https://www.mathworks.com/matlabcentral/fileexchange/32918-predictor-corrector-for-fdes).

LIL_nc is also available on [MATLAB File Exchange](https://www.mathworks.com/matlabcentral/fileexchange/183478-lil_nc).
