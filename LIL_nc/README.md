LIL_nc: Implicit quadratic LIL solver for non-commensurate Caputo fractional differential equations

LIL_nc is a MATLAB solver for systems of commensurate and non-commensurate Caputo fractional differential equations with fractional orders 0 < αᵢ < 1. The method is based on an implicit quadratic Lagrange Interpolation at the Last step (LIL) predictor–corrector scheme derived from the Volterra integral formulation of the problem.

The first interval is treated by linear startup interpolation, while all subsequent intervals use backward quadratic Lagrange interpolation. The resulting implicit corrector retains the full Volterra memory and is solved by fixed-point iteration. A fractional Adams–Bashforth predictor is used as the initial guess for the nonlinear iteration.

To improve computational efficiency, equal or nearly equal fractional orders are automatically grouped, allowing the corresponding quadrature weights to be shared among system components. If the fractional order is supplied as a scalar, the same order is automatically assigned to all system components, making the solver directly applicable to commensurate systems.

The routine returns the numerical solution, the number of fixed-point iterations required at each time step, and additional diagnostic information, including the detected groups of fractional orders. The implementation terminates if the prescribed convergence tolerance is not achieved within the maximum number of iterations, thereby preventing the propagation of unconverged implicit iterates.

The theoretical formulation, convergence analysis, numerical experiments, and implementation details are presented in [1].

**LIL_nc extends LIL to non-commensurate systems, with automatic grouping of equal or nearly equal fractional orders**

[1] M.-F. Danca, A High Order Method for Caputo Fractional Differential Equations, Communications in Analysis and Mechanics, 2026, accepted.