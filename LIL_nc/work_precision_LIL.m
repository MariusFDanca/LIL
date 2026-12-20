% Reproduce the three commensurate work-precision benchmarks.
% Requires LIL_nc.m, ABM_PECE_fast.m, and external FDE12.m (Garrappa).
clear; clc; close all;
alpha = 0.5; t0 = 0; T = 1; y0 = 0;
tol = 1e-12; maxit = 100;
Nvals = [20 40 80 160 320 640 1280 2560 5120 10240 20480];
nRep = 5;
names = {'ABM PECE (direct)','LIL_nc (optimized)','FDE12 (FFT)'};
colors = [0.83 0.12 0.15; 0.13 0.33 0.82; 0 0.52 0.25];
markers = {'o','s','d'};
styles = {'-','-','--'};
if exist('FDE12','file') == 0
    error('Install FDE12 from MATLAB Central File Exchange (ID 32918).');
end
Examples(1).name = 'Example 1: Smooth polynomial';
Examples(1).f = @(t,y) gamma(5)/gamma(5-alpha).*t.^(4-alpha) ...
    + gamma(6)/gamma(6-alpha).*t.^(5-alpha);
Examples(1).exact = @(t) t.^4 + t.^5;
Examples(2).name = 'Example 2: Weakly singular forcing';
Examples(2).f = @(t,y) gamma(3)/gamma(3-alpha).*t.^(2-alpha) ...
    + sin(y) - sin(t.^2);
Examples(2).exact = @(t) t.^2;
Examples(3).name = 'Example 3: Mildly singular solution';
Examples(3).f = @(t,y) gamma(2+alpha).*t ...
    + gamma(3)/gamma(3-alpha).*t.^(2-alpha);
Examples(3).exact = @(t) t.^(1+alpha) + t.^2;

fig = figure('Color','w','Position',[50 50 1450 800]);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
title(tl,sprintf('Convergence and work-precision comparison, \\alpha = %.2f',alpha));
for iex = 1:3
    f = Examples(iex).f;
    yexact = Examples(iex).exact;
    nCases = numel(Nvals);
    CPU = zeros(nCases,3); ERR = CPU; EOC = NaN(nCases,3);
    fprintf('\n%s\n',Examples(iex).name);
    hw = (T-t0)/100;
    ABM_PECE_fast(f,[t0 T],y0,alpha,hw);
    LIL_nc(f,[t0 T],y0,alpha,hw,tol,maxit);
    FDE12(alpha,f,t0,T,y0,hw,[],Inf,tol);
    for k = 1:nCases
        N = Nvals(k); h = (T-t0)/N;
        times = zeros(nRep,3); errors = times;
        for r = 1:nRep
            order = mod((0:2)+r+k-2,3)+1;
            for im = order
                switch im
                    case 1
                        tic; [t,y] = ABM_PECE_fast(f,[t0 T],y0,alpha,h);
                        times(r,im) = toc;
                    case 2
                        tic; [t,y] = LIL_nc(f,[t0 T],y0,alpha,h,tol,maxit);
                        times(r,im) = toc;
                    case 3
                        tic; [t,y] = FDE12(alpha,f,t0,T,y0,h,[],Inf,tol);
                        times(r,im) = toc;
                end
                t = t(:); y = y(:);
                if numel(t) ~= N+1 || numel(y) ~= N+1 || any(~isfinite(y))
                    error('Unexpected or nonfinite solution.');
                end
                errors(r,im) = max(abs(y-yexact(t)));
            end
        end
        CPU(k,:) = median(times,1); ERR(k,:) = median(errors,1);
        if k > 1
            EOC(k,:) = log(ERR(k-1,:)./ERR(k,:))/log(Nvals(k)/Nvals(k-1));
        end
        fprintf('N = %6d | CPU: %.6e %.6e %.6e | ERR: %.6e %.6e %.6e\n', ...
            N,CPU(k,:),ERR(k,:));
    end
    indFit = nCases-3:nCases;
    for im = 1:3
        p = polyfit(log(1./Nvals(indFit)),log(ERR(indFit,im).'),1);
        fprintf('%s fitted order: %.6f\n',names{im},p(1));
    end
    for row = 1:2
        ax = nexttile(iex+3*(row-1)); hold(ax,'on');
        for im = 1:3
            if row == 1, x = Nvals; else, x = CPU(:,im); end
            loglog(ax,x,ERR(:,im),'Color',colors(im,:), ...
                'LineStyle',styles{im},'Marker',markers{im}, ...
                'LineWidth',1.3,'MarkerSize',5);
        end
        set(ax,'XScale','log','YScale','log','XMinorGrid','off','YMinorGrid','off');
        grid(ax,'on'); box(ax,'on');
        ylabel(ax,'Maximum nodal error');
        if row == 1
            xlabel(ax,'Number of steps N'); title(ax,Examples(iex).name);
        else
            xlabel(ax,'Execution time (s)'); title(ax,'Work-precision');
        end
        legend(ax,names,'Location','best','Interpreter','none');
    end
    Results = table(Nvals(:),(T-t0)./Nvals(:),CPU(:,1),CPU(:,2),CPU(:,3), ...
        ERR(:,1),ERR(:,2),ERR(:,3),EOC(:,1),EOC(:,2),EOC(:,3), ...
        'VariableNames',{'N','h','CPU_ABM','CPU_LIL','CPU_FDE12', ...
        'ERR_ABM','ERR_LIL','ERR_FDE12','EOC_ABM','EOC_LIL','EOC_FDE12'});
    writetable(Results,sprintf('WorkPrecision_Example%d.csv',iex));
end
savefig(fig,'WorkPrecision_LIL.fig');
exportgraphics(fig,'WorkPrecision_LIL.png','Resolution',300);
print(fig,'WorkPrecision_LIL.eps','-depsc2','-painters');
