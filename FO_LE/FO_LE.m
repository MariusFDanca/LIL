function [t,LE,tv,LEv] = FO_LE(ne,ext_fcn,...
    t_start,h_norm,t_end,x_start,h,q,out,tol,...
    maxit,alphatol)
%
% Program to compute the spectrum of Lyapunov 
% exponents for non-commensurate and commensurate 
% fractional-order systems using the Benettin 
% algorithm and LIL_nc solver
%
% LIL_nc repository (see [1]):
%
% https://www.mathworks.com/matlabcentral/fileexchange/183478-lil_nc
%
% The orthonormalization step is performed by QR 
% decomposition.
%
% Marius-F. Danca 2026
%
% INPUT
%   ne        - system dimension
%   ext_fcn   - function containing the extended 
%               system
%   t_start   - initial time
%   h_norm    - renormalization step
%   t_end     - final time
%   x_start   - initial condition of the original 
%               system
%   h         - integration step
%   q         - fractional-order vector
%   out       - printing step of LE values (optional, 
%               default 0)
%   tol       - fixed-point stopping tolerance 
%               (optional, default 1e-12)
%   maxit     - max fixed-point iterations per step 
%               (optional, default 100)
%   alphatol  - tolerance for grouping equal orders 
%               (optional, default 1e-14)
%
% OUTPUT
%   t    - final time
%   LE   - final Lyapunov exponents
%   tv   - time values at renormalization instants
%   LEv  - Lyapunov exponent values at 
%          renormalization instants
%
% Example:
% 
%   [t,LE] = FO_LE(3,@RF_ext,0,0.2,1500,...
%   [0.1;0.1;0.1],0.01,[0.999;0.999;0.999],500);
%
%   RF_ext is the extended function defining 
%   the Rabinovich-Fabrikant system [2]
%
%   Cite: 
%   [1] Marius-F. Danca, A high-order method for Caputo fractional 
%   differential equations, Communications in Analysis and Mechanics,
%   2026, accepted.
%   [2] Marius-F. Danca, Improved Matlab code for 
%   Lyapunov exponents of fractional order, International Journal of
%   Bifurcation and Chaos, 36 (12), 2650172, 2026.
%   
%

    if nargin < 9 || isempty(out)
        out = 0;
    end
    if nargin < 10 || isempty(tol)
        tol = 1e-12;
    end
    if nargin < 11 || isempty(maxit)
        maxit = 100;
    end
    if nargin < 12 || isempty(alphatol)
        alphatol = 1e-14;
    end
    x_start = x_start(:);
    q = q(:);
    % Extended order vector
    q = repmat(q, ne+1, 1);
    % Memory allocation
    x  = zeros(ne*(ne+1),1);
    x0 = x;
    c  = zeros(ne,1);
    zn = c;
    n_it = round((t_end-t_start)/h_norm);
    tv  = zeros(n_it,1);
    LEv = zeros(n_it,ne);
    % Initial values for extended system
    x(1:ne) = x_start;
    i = 1;
    while i <= ne
        x((ne+1)*i) = 1.0;
        i = i + 1;
    end
    t = t_start;
    LE = zeros(ne,1);
    % Main loop
    it = 1;
    while it <= n_it
        % Integrate extended system on [t,t+h_norm]
        [T,Y] = LIL_nc(ext_fcn,[t,t+h_norm],x,q,h,tol,maxit,alphatol);
        t = T(end);
        x = Y(:,end);
        % Rearrange variational block
        i = 1;
        while i <= ne
            j = 1;
            while j <= ne
                x0(ne*i+j) = x(ne*j+i);
                j = j + 1;
            end
            i = i + 1;
        end
        % Build perturbation matrix
        A = zeros(ne,ne);
        i = 1;
        while i <= ne
            j = 1;
            while j <= ne
                A(i,j) = x0(ne*i+j);
                j = j + 1;
            end
            i = i + 1;
        end
        % QR orthonormalization
        [Q,R] = qr(A,0);
        d = sign(diag(R));
        d(d == 0) = 1;
        D = diag(d);
        Q = Q*D;
        R = D*R;
        zn = abs(diag(R));
        tiny = 1e-300;
        i = 1;
        while i <= ne
            if zn(i) < tiny
                zn(i) = tiny;
            end
            i = i + 1;
        end
        % Update cumulative sums and LE values
        j = 1;
        while j <= ne
            c(j) = c(j) + log(zn(j));
            j = j + 1;
        end
        LE = c/(t - t_start);
        % Store history
        tv(it)    = t;
        LEv(it,:) = LE(:).';
        % Put orthonormalized basis back into x0
        i = 1;
        while i <= ne
            j = 1;
            while j <= ne
                x0(ne*i+j) = Q(i,j);
                j = j + 1;
            end
            i = i + 1;
        end
        % Replace variational block in x
        i = 1;
        while i <= ne
            j = 1;
            while j <= ne
                x(ne*j+i) = x0(ne*i+j);
                j = j + 1;
            end
            i = i + 1;
        end
        if out > 0
            if mod(it,out) == 0
                fprintf('%10.4f ',t);
                fprintf('%12.8f ',LE);
                fprintf('\n');
            end
        end
        it = it + 1;
    end
    % Plot only at the end
    figure;
    plot(tv,LEv,'.');
    xlabel('t','fontsize',12);
    ylabel('LEs','fontsize',12);
    set(gca,'fontsize',12);
    box on;
    line([t_start t_end],[0 0],'color','k');
    axis tight
end