function [t,Y] = ABM_PECE_fast(fun,tspan,y0,alpha,h)
% ABM_PECE_fast  Classical fractional ABM PECE, direct full memory.
% Commensurate Caputo systems, 0 < alpha < 1.
% Same interface and output orientation as ABM_PECE.
% Precomputed weights and vectorized history; no FFT.

    t0 = tspan(1);
    T = tspan(2);
    N = round((T-t0)/h);
    if ~isscalar(alpha) || alpha <= 0 || alpha >= 1
        error('ABM_PECE_fast:alpha','Require scalar 0 < alpha < 1.');
    end
    if N < 1
        error('ABM_PECE_fast:grid','Require at least one time step.');
    end
    h = (T-t0)/N;
    t = t0 + (0:N)'*h;
    y0 = y0(:);
    d = numel(y0);
    Y = zeros(N+1,d);
    F = zeros(N+1,d);
    Y(1,:) = y0.';
    f0 = fun(t(1),y0);
    F(1,:) = f0(:).';

    k = (1:N)';
    b = k.^alpha - (k-1).^alpha;
    a = (k+1).^(alpha+1) + (k-1).^(alpha+1) ...
        - 2*k.^(alpha+1);
    n = (0:N-1)';
    edge = n.^(alpha+1) - (n-alpha).*(n+1).^alpha;
    K = [flipud(b),flipud(a)];
    facP = h^alpha/gamma(alpha+1);
    facC = h^alpha/gamma(alpha+2);

    for n = 0:N-1
        Q = K(N-n:N,:);
        Q(1,2) = edge(n+1);
        H = (Q.'*F(1:n+1,:)).';
        yP = y0 + facP*H(:,1);
        fP = fun(t(n+2),yP);
        yNew = y0 + facC*(fP(:)+H(:,2));
        Y(n+2,:) = yNew.';
        fNew = fun(t(n+2),yNew);
        F(n+2,:) = fNew(:).';
    end
end
