function [t,y,itcount,info] = LIL_nc_stable(fun,tspan,y0,alpha,h,tol,maxit,alphatol,param)
%
% Implicit quadratic LIL solver for non-commensurate Caputo FDE
% systems, with grouping of equal or near-equal fractional orders:
%
%   D_t^{alpha_i} y_i(t) = f_i(t,y(t)),   0 < alpha_i < 1.
%
% Marius-F. Danca 2026
%
% INPUT
%   fun      - function handle, fun(t,y), returning a scalar or column vector
%   tspan    - integration interval [t0,T]
%   y0       - initial condition (scalar or column vector)
%   alpha    - scalar or vector of fractional orders
%              If alpha is scalar, the same fractional order is
%              used for all equations
%   h        - requested time step
%   tol      - stopping tolerance for fixed-point iteration
%              (optional, default: 1e-12)
%   maxit    - maximum number of fixed-point iterations per step
%              (optional, default: 100)
%   alphatol - tolerance for grouping equal or near-equal orders
%              (optional, default: 1e-14)
%   param    - optional user parameter passed to fun as fun(t,y,param)
%              If omitted, fun is called as fun(t,y).
%
% OUTPUT
%   t        - time grid
%   y        - numerical solution
%   itcount  - number of fixed-point iterations at each time step
%   info     - structure containing grouping, step-size, and
%              iteration information
%
% METHOD
%   The first interval is treated by linear startup interpolation,
%   while all subsequent intervals use backward quadratic interpolation.
%   The startup-included assembled implicit corrector is solved by
%   fixed-point iteration, initialized by a fractional
%   Adams--Bashforth predictor.
%
% Example:
%
% RF=@(t,x)[x(2)*(x(3)-1+x(1)*x(1))+.1*x(1);x(1)*(3*x(3)+1-x(1)*x(1))...
% +.1*x(2);-2*x(3)*(.2876+x(1)*x(2))];  
%
% RF: Rabinovich-Fabrikant system
% 
% [t,x] = LIL_nc(RF,[0,200],[1, 1, 1],[0.999,0.998,.997],0.01);
%
% Cite as:
% Marius-F. Danca, A high-order method for Caputo
% fractional differential equations,
% Communications in Analysis and Mechanics, accepted.
%


% ============================================================
% Optional arguments
% ============================================================

if nargin < 6 || isempty(tol)
    tol = 1e-12;
end

if nargin < 7 || isempty(maxit)
    maxit = 100;
end

if nargin < 8 || isempty(alphatol)
    alphatol = 1e-14;
end

useParam = (nargin >= 9);

if ~useParam
    param = [];
end


% ============================================================
% Input validation
% ============================================================

if ~isa(fun,'function_handle')
    error('fun must be a function handle.');
end

if ~(isnumeric(tspan) && numel(tspan) == 2 && ...
        all(isfinite(tspan(:))))
    error('tspan must contain two finite numerical values [t0,T].');
end

t0 = tspan(1);
T  = tspan(2);

if ~(isscalar(t0) && isscalar(T) && T > t0)
    error('tspan must satisfy T > t0.');
end

if ~(isscalar(h) && isnumeric(h) && isfinite(h) && h > 0)
    error('h must be a positive finite scalar.');
end

if ~(isscalar(tol) && isnumeric(tol) && isfinite(tol) && tol > 0)
    error('tol must be a positive finite scalar.');
end

if ~(isscalar(maxit) && isnumeric(maxit) && isfinite(maxit) && ...
        maxit >= 1 && maxit == floor(maxit))
    error('maxit must be a positive integer.');
end

if ~(isscalar(alphatol) && isnumeric(alphatol) && ...
        isfinite(alphatol) && alphatol >= 0)
    error('alphatol must be a finite nonnegative scalar.');
end

if ~(isnumeric(y0) && isvector(y0) && ~isempty(y0) && ...
        all(isfinite(y0(:))))
    error('y0 must be a nonempty finite numeric scalar or vector.');
end

y0 = y0(:);
d  = length(y0);


% ============================================================
% Fractional-order handling
% ============================================================

if ~(isnumeric(alpha) && ~isempty(alpha) && all(isfinite(alpha(:))))
    error('alpha must contain finite numerical values.');
end

if isscalar(alpha)

    alpha = alpha * ones(d,1);

else

    alpha = alpha(:);

    if length(alpha) ~= d
        error(['alpha must be a scalar or a vector of the ', ...
               'same length as y0.']);
    end

end

if any(alpha <= 0 | alpha >= 1)
    error('All alpha_i must satisfy 0 < alpha_i < 1.');
end


% ============================================================
% Uniform grid
%
% The requested h is adjusted, if necessary, so that the final
% grid point coincides exactly with T.
% ============================================================

h_requested = h;

N = ceil((T - t0)/h_requested);

if N < 1
    N = 1;
end

h = (T - t0)/N;

t = linspace(t0,T,N+1).';


% ============================================================
% Initial storage
% ============================================================

y = zeros(d,N+1);
y(:,1) = y0;

if useParam
    f0 = fun(t(1),y0,param);
else
    f0 = fun(t(1),y0);
end

if ~isnumeric(f0)
    error('fun(t0,y0) must return a numeric value.');
end

f0 = f0(:);

if length(f0) ~= d
    error(['fun(t0,y0) must return a vector of the ', ...
           'same dimension as y0.']);
end

if any(~isfinite(f0))
    error('fun(t0,y0) returned NaN or Inf.');
end

fval = zeros(d,N+1);
fval(:,1) = f0;

itcount = zeros(N,1);


% ============================================================
% Group equal / near-equal fractional orders
% ============================================================

[group_id,alpha_unique,groups] = ...
    make_alpha_groups(alpha,alphatol);

ng = length(alpha_unique);


% ============================================================
% Per-group precomputation
% ============================================================

facP_group = zeros(ng,1);
facC_group = zeros(ng,1);

B      = cell(ng,1);
J0all  = cell(ng,1);
J1all  = cell(ng,1);
Iplus  = cell(ng,1);
Izero  = cell(ng,1);
Iminus = cell(ng,1);

j   = (0:N-1)';
jp1 = j + 1;

for g = 1:ng

    ag = alpha_unique(g);

    facP_group(g) = h^ag / gamma(ag+1);
    facC_group(g) = h^ag / gamma(ag);

    % Cancellation-free elementary moments (same LIL quadrature).
    % j=0: exact beta integrals. j>=1: positive binomial series.
    A0 = zeros(N,1); A1 = A0; A2 = A0;
    A0(1) = 1/ag;
    A1(1) = 1/(ag*(ag+1));
    A2(1) = 2/(ag*(ag+1)*(ag+2));
    r = 1./jp1(2:end);
    scale = jp1(2:end).^(ag-1);
    term = ones(size(r));
    S0 = term; S1 = term/2; S2 = term/3;
    % r <= 1/2; 60 terms give a negligible truncation error.
    for ell = 1:60
        term = term .* r .* ((ell-ag)/ell);
        S0 = S0 + term/(ell+1);
        S1 = S1 + term/(ell+2);
        S2 = S2 + term/(ell+3);
    end
    A0(2:end) = scale.*S0;
    A1(2:end) = scale.*S1;
    A2(2:end) = scale.*S2;
    B{g} = ag*A0;

    % Linear startup contribution
    J0all{g} = A0 - A1;
    J1all{g} = A1;

    % Backward quadratic contribution
    Iplus{g}  = 0.5 * (A2 + A1);
    Izero{g}  = A0 - A2;
    Iminus{g} = 0.5 * (A2 - A1);

end

facC_comp = facC_group(group_id);


% ============================================================
% Time stepping
% ============================================================

for n = 0:N-1

    yp    = zeros(d,1);
    histC = zeros(d,1);
    cnew  = zeros(d,1);

    np1 = n + 1;
    tn1 = t(n+2);

    % --------------------------------------------------------
    % Predictor and assembled corrector history
    % --------------------------------------------------------

    for g = 1:ng

        idx = groups{g};

        bg = B{g}(np1:-1:1);

        Cg = local_weights_row( ...
            n, ...
            J0all{g}, ...
            J1all{g}, ...
            Iplus{g}, ...
            Izero{g}, ...
            Iminus{g});

        % Fractional Adams--Bashforth predictor
        yp(idx) = y0(idx) ...
            + facP_group(g) * ...
            (fval(idx,1:np1) * bg);

        % Known history part of the implicit corrector
        histC(idx) = ...
            fval(idx,1:np1) * Cg(1:np1).';

        % Coefficient multiplying f(t_{n+1},y_{n+1})
        cnew(idx) = Cg(end);

    end


    if any(~isfinite(yp))
        error('Nonfinite predictor generated at step %d.',np1);
    end

    if any(~isfinite(histC))
        error(['Nonfinite corrector history contribution ', ...
               'generated at step %d.'],np1);
    end

    if any(~isfinite(cnew))
        error('Nonfinite implicit coefficient generated at step %d.',np1);
    end


    % --------------------------------------------------------
    % Implicit corrector in affine form
    %
    % y_{n+1}
    % =
    % y0 + facC .* history
    %    + facC .* cnew .* f(t_{n+1},y_{n+1})
    % --------------------------------------------------------

    baseC = y0 + facC_comp .* histC;
    cfac  = facC_comp .* cnew;

    if any(~isfinite(baseC)) || any(~isfinite(cfac))
        error('Nonfinite corrector data generated at step %d.',np1);
    end


    % --------------------------------------------------------
    % Fixed-point iteration
    %
    % The predictor is used only as the initial guess.
    % --------------------------------------------------------

    yold = yp;

    converged = false;

    for it = 1:maxit

        fnew = call_fun(fun,tn1,yold,param,useParam);

        if ~isnumeric(fnew)
            error(['fun returned a nonnumeric value during fixed-point ', ...
                   'iteration at step %d.'],np1);
        end

        fnew = fnew(:);

        if length(fnew) ~= d
            error('fun returned inconsistent dimension at step %d.',np1);
        end

        if any(~isfinite(fnew))
            error(['fun returned NaN or Inf during fixed-point ', ...
                   'iteration at step %d.'],np1);
        end

        ynew = baseC + cfac .* fnew;

        if any(~isfinite(ynew))
            error(['Nonfinite fixed-point iterate generated ', ...
                   'at step %d.'],np1);
        end

        % Mixed absolute-relative convergence criterion
        if norm(ynew-yold,inf) <= ...
                tol * max(1,norm(ynew,inf))

            converged = true;
            yold = ynew;
            break;

        end

        yold = ynew;

    end


    % --------------------------------------------------------
    % Never accept an unconverged implicit solution
    % --------------------------------------------------------

    if ~converged

        error(['Step %d (t = %.16g): fixed-point iteration failed ', ...
               'to converge within %d iterations. Reduce h or use a ', ...
               'more robust nonlinear solver.'], ...
               np1,tn1,maxit);

    end


    % --------------------------------------------------------
    % Accept converged value
    % --------------------------------------------------------

    y(:,n+2) = yold;

    if any(~isfinite(y(:,n+2)))
        error('Nonfinite accepted solution at step %d.',np1);
    end


    % --------------------------------------------------------
    % Evaluate f at the accepted converged solution
    % --------------------------------------------------------

    ftmp = call_fun(fun,tn1,y(:,n+2),param,useParam);

    if ~isnumeric(ftmp)
        error(['fun returned a nonnumeric value at the accepted ', ...
               'solution at step %d.'],np1);
    end

    ftmp = ftmp(:);

    if length(ftmp) ~= d
        error('fun returned inconsistent dimension at step %d.',np1);
    end

    if any(~isfinite(ftmp))
        error(['fun returned NaN or Inf at the accepted ', ...
               'solution at step %d.'],np1);
    end

    fval(:,n+2) = ftmp;

    itcount(np1) = it;

end


% ============================================================
% Scalar-output convention
% ============================================================

if d == 1
    y = y(:);
end


% ============================================================
% Information structure
% ============================================================

info.alpha_input  = alpha;
info.alpha_unique = alpha_unique;
info.group_id     = group_id;
info.groups       = groups;
info.num_groups   = ng;
info.alphatol     = alphatol;

info.h_requested = h_requested;
info.h_used      = h;
info.N           = N;
info.t0          = t0;
info.T           = T;

info.tol         = tol;
info.maxit       = maxit;
info.param_supplied = useParam;

info.iterations      = itcount;
info.mean_iterations = mean(itcount);
info.max_iterations  = max(itcount);
info.failed_steps    = 0;


end


% ============================================================
% Function evaluation helper
% ============================================================

function out = call_fun(fun,t,y,param,useParam)

if useParam
    out = fun(t,y,param);
else
    out = fun(t,y);
end

end

% ============================================================
% Local assembled corrector weights
% ============================================================

function C = local_weights_row( ...
    n,J0all,J1all,Iplus,Izero,Iminus)

% Return the complete assembled corrector weight row
%
%   C = [omega_{n+1,0}, ..., omega_{n+1,n+1}]
%
% for one fractional order.
%
% The first interval [t0,t1] uses linear startup interpolation.
% All subsequent intervals use backward quadratic interpolation.

C = zeros(1,n+2);


% ------------------------------------------------------------
% First time step: linear startup only
% ------------------------------------------------------------

if n == 0

    C(1) = J0all(1);
    C(2) = J1all(1);

    return;

end


% ------------------------------------------------------------
% Coefficient of node t0
% ------------------------------------------------------------

C(1) = J0all(n+1) + Iminus(n);


% ------------------------------------------------------------
% Coefficient of node t1
% ------------------------------------------------------------

C(2) = J1all(n+1) + Izero(n);

if n >= 2
    C(2) = C(2) + Iminus(n-1);
end


% ------------------------------------------------------------
% Interior nodes: 2 <= m <= n-1
% ------------------------------------------------------------

if n >= 3

    m = 2:n-1;
    C(m+1) = Iplus(n-m+2) + Izero(n-m+1) + Iminus(n-m);

end


% ------------------------------------------------------------
% Node t_n
% ------------------------------------------------------------

if n >= 2

    C(n+1) = ...
        Iplus(2) ...
        + Izero(1);

end


% ------------------------------------------------------------
% New node t_{n+1}
% ------------------------------------------------------------

C(n+2) = Iplus(1);


% ------------------------------------------------------------
% Special case n = 1
% ------------------------------------------------------------

if n == 1
    C(3) = Iplus(1);
end


end


% ============================================================
% Group equal or nearly equal fractional orders
% ============================================================

function [group_id,alpha_unique,groups] = ...
    make_alpha_groups(alpha,alphatol)

d = length(alpha);

[asort,perm] = sort(alpha);

group_sorted = zeros(d,1);

alpha_unique = [];
ng = 0;

for k = 1:d

    if k == 1 || ...
            abs(asort(k)-alpha_unique(ng)) > alphatol

        ng = ng + 1;
        alpha_unique(ng,1) = asort(k); %#ok<AGROW>

    end

    group_sorted(k) = ng;

end


group_id = zeros(d,1);
group_id(perm) = group_sorted;


groups = cell(ng,1);

for g = 1:ng
    groups{g} = find(group_id == g);
end


end
