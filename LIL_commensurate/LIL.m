function [t,y,itcount,info] = LIL(fun,tspan,y0,alpha,h,tol,maxit,param)
%
% Implicit quadratic LIL solver for commensurate Caputo FDE
% systems with a common fractional order:
%
%   D_t^alpha y(t) = f(t,y(t)),   0 < alpha < 1.
%
% author: Marius-F. Danca 2026
%
% INPUT
%   fun   - function handle, fun(t,y)
%   tspan - integration interval [t0,T]
%   y0    - initial condition (scalar or column vector)
%   alpha - fractional order, 0 < alpha < 1
%   h     - requested time step
%   tol   - stopping tolerance for fixed-point iteration
%           (optional, default: 1e-12)
%   maxit - maximum number of fixed-point iterations per step
%           (optional, default: 100)
%   param - optional user parameter passed to fun as fun(t,y,param)
%           If omitted, fun is called as fun(t,y).
%
% OUTPUT
%   t       - time grid
%   y       - numerical solution
%   itcount - number of fixed-point iterations at each time step
%   info    - structure with step-size and iteration information
%
% METHOD
%   The method is derived from the Volterra integral formulation
%
%     y(t) = y0 + 1/Gamma(alpha) * int_{t0}^t ...
%            (t-s)^(alpha-1) f(s,y(s)) ds
%
%   using:
%     - linear startup interpolation on the first interval [t0,t1],
%     - backward quadratic interpolation on all subsequent intervals.
%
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
% [t,x] = LIL(RF,[0,200],[1, 1, 1],0.999,0.01);
%
% Cite as:
%   Marius-F. Danca, A High Order Method for Caputo
%   Fractional Differential Equations, 2026, submitted.
%
    %==========================================================
    % Optional inputs
    %==========================================================

    if nargin < 6 || isempty(tol)
        tol = 1e-12;
    end

    if nargin < 7 || isempty(maxit)
        maxit = 100;
    end

    useParam = (nargin >= 8);

    if ~useParam
        param = [];
    end


    %==========================================================
    % Input checks
    %==========================================================

    if ~isa(fun,'function_handle')
        error('fun must be a function handle.');
    end

    if ~(isnumeric(tspan) && numel(tspan) == 2 && ...
            all(isfinite(tspan(:))))
        error('tspan must be a finite numeric vector [t0,T].');
    end

    t0 = tspan(1);
    T  = tspan(2);

    if ~(isscalar(t0) && isscalar(T) && T > t0)
        error('tspan must satisfy T > t0.');
    end

    if ~(isscalar(alpha) && isnumeric(alpha) && ...
            isfinite(alpha) && alpha > 0 && alpha < 1)
        error('alpha must be a finite scalar with 0 < alpha < 1.');
    end

    if ~(isscalar(h) && isnumeric(h) && isfinite(h) && h > 0)
        error('h must be a finite positive scalar.');
    end

    if ~(isscalar(tol) && isnumeric(tol) && ...
            isfinite(tol) && tol > 0)
        error('tol must be a finite positive scalar.');
    end

    if ~(isscalar(maxit) && isnumeric(maxit) && ...
            isfinite(maxit) && maxit >= 1 && ...
            maxit == floor(maxit))
        error('maxit must be a positive integer.');
    end

    if ~(isnumeric(y0) && isvector(y0) && ~isempty(y0))
        error('y0 must be a nonempty numeric scalar or vector.');
    end

    if any(~isfinite(y0(:)))
        error('y0 must contain only finite values (no NaN or Inf).');
    end


    %==========================================================
    % Uniform time grid
    %
    % h is interpreted as the requested step size.
    % The actual step size is adjusted so that t(end) = T.
    %==========================================================

    h_requested = h;

    N = ceil((T - t0)/h_requested);

    if N < 1
        N = 1;
    end

    h = (T - t0)/N;

    t = linspace(t0,T,N+1).';


    %==========================================================
    % Initial data
    %==========================================================

    y0 = y0(:);

    d = length(y0);

    y = zeros(d,N+1);

    y(:,1) = y0;


    %----------------------------------------------------------
    % Initial evaluation of fun
    %----------------------------------------------------------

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
        error('fun(t0,y0) must return the same dimension as y0.');
    end

    if any(~isfinite(f0))
        error('fun(t0,y0) returned NaN or Inf.');
    end


    fval = zeros(d,N+1);

    fval(:,1) = f0;


    itcount = zeros(N,1);


    %==========================================================
    % Factors
    %==========================================================

    facP = h^alpha / gamma(alpha+1);

    facC = h^alpha / gamma(alpha);


    %==========================================================
    % Predictor weights
    %==========================================================

    j = (0:N-1)';

    jp1 = j + 1;

    b = jp1.^alpha - j.^alpha;


    %==========================================================
    % Closed-form building blocks
    %==========================================================

    d0 = ...
        jp1.^alpha ...
        - ...
        j.^alpha;

    d1 = ...
        jp1.^(alpha+1) ...
        - ...
        j.^(alpha+1);

    d2 = ...
        jp1.^(alpha+2) ...
        - ...
        j.^(alpha+2);


    A0 = ...
        d0 / alpha;


    A1 = ...
        jp1 .* d0 / alpha ...
        - ...
        d1 / (alpha + 1);


    A2 = ...
        (jp1.^2) .* d0 / alpha ...
        - ...
        2 * jp1 .* d1 / (alpha + 1) ...
        + ...
        d2 / (alpha + 2);


    J0all = ...
        A0 - A1;

    J1all = ...
        A1;


    Iplus = ...
        0.5 * (A2 + A1);


    Izero = ...
        A0 - A2;


    Iminus = ...
        0.5 * (A2 - A1);


    %==========================================================
    % Time stepping
    %==========================================================

    for n = 0:N-1


        %======================================================
        % Fractional Adams--Bashforth predictor
        %======================================================

        bp = ...
            b(n+1:-1:1);


        histP = ...
            fval(:,1:n+1) * bp;


        yp = ...
            y0 ...
            + ...
            facP * histP;


        if any(~isfinite(yp))
            error( ...
                ['Predictor produced NaN or Inf at step %d ', ...
                 '(t = %.16g).'], ...
                n+1,t(n+2));
        end


        %======================================================
        % LIL corrector weights
        %======================================================

        C = local_weights_row( ...
            n, ...
            J0all, ...
            J1all, ...
            Iplus, ...
            Izero, ...
            Iminus).';


        cnew = ...
            C(n+2);


        histC = ...
            fval(:,1:n+1) ...
            * ...
            C(1:n+1);


        if any(~isfinite(histC)) || ~isfinite(cnew)
            error( ...
                ['Nonfinite corrector coefficient/history at step %d ', ...
                 '(t = %.16g).'], ...
                n+1,t(n+2));
        end


        %======================================================
        % Fixed-point iteration
        %======================================================

        yold = yp;

        converged = false;


        for it = 1:maxit


            %--------------------------------------------------
            % Evaluate nonlinear function
            %--------------------------------------------------

            fnew = ...
                call_fun(fun,t(n+2),yold,param,useParam);


            if ~isnumeric(fnew)

                error( ...
                    ['fun returned a nonnumeric value at step %d ', ...
                     '(t = %.16g), iteration %d.'], ...
                    n+1,t(n+2),it);

            end


            fnew = ...
                fnew(:);


            if length(fnew) ~= d

                error( ...
                    ['fun returned inconsistent dimension at step %d ', ...
                     '(t = %.16g), iteration %d.'], ...
                    n+1,t(n+2),it);

            end


            if any(~isfinite(fnew))

                error( ...
                    ['fun returned NaN or Inf at step %d ', ...
                     '(t = %.16g), iteration %d.'], ...
                    n+1,t(n+2),it);

            end


            %--------------------------------------------------
            % New fixed-point iterate
            %--------------------------------------------------

            ynew = ...
                y0 ...
                + ...
                facC ...
                * ...
                ( ...
                histC ...
                + ...
                cnew * fnew ...
                );


            if any(~isfinite(ynew))

                error( ...
                    ['Fixed-point iteration produced NaN or Inf ', ...
                     'at step %d (t = %.16g), iteration %d.'], ...
                    n+1,t(n+2),it);

            end


            %--------------------------------------------------
            % Mixed absolute-relative convergence test
            %--------------------------------------------------

            if norm(ynew-yold,inf) ...
                    <= ...
                    tol * max(1,norm(ynew,inf))

                converged = true;

                yold = ynew;

                break;

            end


            yold = ynew;

        end


        %------------------------------------------------------
        % Fixed-point convergence status
        %
        % IMPORTANT:
        % Never accept or propagate an unconverged implicit value.
        %------------------------------------------------------

        if ~converged

            error( ...
                ['Step %d (t = %.16g): fixed-point iteration failed ', ...
                 'to converge within %d iterations. Reduce h or use ', ...
                 'a more robust nonlinear solver.'], ...
                n+1,t(n+2),maxit);

        end


        %------------------------------------------------------
        % Store accepted implicit solution
        %------------------------------------------------------

        y(:,n+2) = ...
            yold;


        %------------------------------------------------------
        % Re-evaluate fun at accepted solution
        %------------------------------------------------------

        ftmp = ...
            call_fun(fun,t(n+2),yold,param,useParam);


        if ~isnumeric(ftmp)

            error( ...
                ['fun returned a nonnumeric value at the accepted ', ...
                 'solution at step %d (t = %.16g).'], ...
                n+1,t(n+2));

        end


        ftmp = ...
            ftmp(:);


        if length(ftmp) ~= d

            error( ...
                ['fun returned inconsistent dimension at the accepted ', ...
                 'solution at step %d (t = %.16g).'], ...
                n+1,t(n+2));

        end


        if any(~isfinite(ftmp))

            error( ...
                ['fun returned NaN or Inf at the accepted solution ', ...
                 'at step %d (t = %.16g).'], ...
                n+1,t(n+2));

        end


        fval(:,n+2) = ...
            ftmp;


        itcount(n+1) = ...
            it;

    end


    %==========================================================
    % Information structure
    %==========================================================

    info.alpha          = alpha;
    info.h_requested    = h_requested;
    info.h_used         = h;
    info.N              = N;
    info.t0             = t0;
    info.T              = T;
    info.tol            = tol;
    info.maxit          = maxit;
    info.param_supplied = useParam;
    info.iterations      = itcount;
    info.mean_iterations = mean(itcount);
    info.max_iterations  = max(itcount);
    info.failed_steps    = 0;

    %==========================================================
    % Scalar output
    %==========================================================

    if d == 1
        y = y(:);
    end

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

C(1) = ...
    J0all(n+1) ...
    + ...
    Iminus(n);


% ------------------------------------------------------------
% Coefficient of node t1
% ------------------------------------------------------------

C(2) = ...
    J1all(n+1) ...
    + ...
    Izero(n);

if n >= 2

    C(2) = ...
        C(2) ...
        + ...
        Iminus(n-1);

end


% ------------------------------------------------------------
% Interior nodes: 2 <= m <= n-1
% ------------------------------------------------------------

if n >= 3

    for m = 2:n-1

        C(m+1) = ...
            Iplus(n-m+2) ...
            + ...
            Izero(n-m+1) ...
            + ...
            Iminus(n-m);

    end

end


% ------------------------------------------------------------
% Node t_n
% ------------------------------------------------------------

if n >= 2

    C(n+1) = ...
        Iplus(2) ...
        + ...
        Izero(1);

end


% ------------------------------------------------------------
% New node t_{n+1}
% ------------------------------------------------------------

C(n+2) = ...
    Iplus(1);


% ------------------------------------------------------------
% Special case n = 1
% ------------------------------------------------------------

if n == 1

    C(3) = ...
        Iplus(1);

end

end
