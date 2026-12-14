%% Sensitivity Analysis for parameters b, c, d
% System: a = bx + cy + dz ; e = x+y+z ; z = alpha*y ; f = y - z
% Bounds: 0<=x,y,z<=e ; 0<=alpha<=1
%
% Two analyses:
%   1) LOCAL sensitivity (one-at-a-time finite-difference, tornado chart)
%   2) GLOBAL sensitivity (grid sweep over full ranges of c and d,
%      plus a band around b), with heatmaps

clear; clc; close all;

%% ======================================================================
%  PART 1: LOCAL SENSITIVITY (finite-difference elasticities)
%  =======================================================================

%---- Baseline (measured) values ----
a0 = -50;
b0 = -28;
c0 = 2;
d0 = -83;
e0 = 2;
f0 = 0.3;

params0   = [b0, c0, d0];
paramName = {'b','c','d'};
pctStep   = 0.05;   % 5%% perturbation for finite differences

[T_raw,T_el,outPlus,outMinus]=sensitvity(a,b,c,d,e,f,params0,paramName,pctStep)



[x0,y0,z0,alpha0,resnorm0,~] = constrain(a0,b0,c0,d0,e0,f0,0);
baselineOut = [x0,y0,z0,alpha0,resnorm0];
outName = {'x','y','z','alpha','resnorm'};

nP = numel(params0);
nO = numel(outName);
sens = zeros(nO, nP);        % raw d(output)/d(param), central difference
elasticity = zeros(nO, nP);  % normalized: (dOutput/Output)/(dParam/Param)

for i = 1:nP
    pPlus  = params0;  pMinus = params0;
    step   = pctStep * abs(params0(i));
    if step == 0, step = pctStep; end   % guard against zero baseline value
    pPlus(i)  = params0(i) + step;
    pMinus(i) = params0(i) - step;

    switch paramName{i}
        case 'b'
            [xp,yp,zp,ap,rp] = constrain(a0,pPlus(i),c0,d0,e0,f0,0);
            [xm,ym,zm,am,rm] = constrain(a0,pMinus(i),c0,d0,e0,f0,0);
        case 'c'
            [xp,yp,zp,ap,rp] = constrain(a0,b0,pPlus(i),d0,e0,f0,0);
            [xm,ym,zm,am,rm] = constrain(a0,b0,pMinus(i),d0,e0,f0,0);
        case 'd'
            [xp,yp,zp,ap,rp] = constrain(a0,b0,c0,pPlus(i),e0,f0,0);
            [xm,ym,zm,am,rm] = constrain(a0,b0,c0,pMinus(i),e0,f0,0);
    end

    outPlus  = [xp,yp,zp,ap,rp];
    outMinus = [xm,ym,zm,am,rm];

    sens(:,i) = (outPlus - outMinus) / (2*step);
    for k = 1:nO
        if baselineOut(k) ~= 0
            elasticity(k,i) = sens(k,i) * (params0(i) / baselineOut(k));
        else
            elasticity(k,i) = NaN; % elasticity undefined at zero baseline
        end
    end
end


fprintf('\nRaw sensitivities d(output)/d(param):\n');
T_raw = array2table(sens, 'RowNames', outName, 'VariableNames', paramName);
disp(T_raw);

fprintf('\nElasticities (%% change in output per %% change in param):\n');
T_el = array2table(elasticity, 'RowNames', outName, 'VariableNames', paramName);
disp(T_el);

% ---- Tornado chart for resnorm (fit quality) ----
figure('Name','Tornado - resnorm sensitivity');
barh(categorical(paramName), sens(5,:));
xlabel('d(resnorm)/d(param)');
title('Local sensitivity of residual norm to b, c, d');
grid on;

% ---- Tornado chart for alpha ----
figure('Name','Tornado - alpha sensitivity');
barh(categorical(paramName), sens(4,:));
xlabel('d(alpha)/d(param)');
title('Local sensitivity of \alpha to b, c, d');
grid on;


%% ======================================================================
%  PART 2: GLOBAL SENSITIVITY (grid sweep)
%  =======================================================================
fprintf('\n=== Global sensitivity (grid sweep) ===\n');

% Full physical ranges
c_range = linspace(-10, 10, 10);
d_range = linspace(-90, -70, 10);
b_range = linspace(-30, -25, 5);   % measured uncertainty range for b

nC = numel(c_range);
nD = numel(d_range);
nB = numel(b_range);

X       = nan(nD, nC, nB);
Y       = nan(nD, nC, nB);
Z       = nan(nD, nC, nB);
ALPHA   = nan(nD, nC, nB);
RESNORM = nan(nD, nC, nB);

for ib = 1:nB
    bb = b_range(ib);
    for ic = 1:nC
        cc = c_range(ic);
        for id = 1:nD
            dd = d_range(id);
            [xx,yy,zz,aa,rr,~] = constrain(a0,bb,cc,dd,e0,f0,0);
            X(id,ic,ib)       = xx;
            Y(id,ic,ib)       = yy;
            Z(id,ic,ib)       = zz;
            ALPHA(id,ic,ib)   = aa;
            RESNORM(id,ic,ib) = rr;
        end
    end
end

% ---- Heatmaps at baseline b (middle slice) ----
[~, ib0] = min(abs(b_range - b0));

figure('Name','Global sensitivity heatmaps (b = baseline)');

subplot(2,2,1);
imagesc(c_range, d_range, ALPHA(:,:,ib0)); axis xy; colorbar;
xlabel('c'); ylabel('d'); title('\alpha over (c,d), b fixed at baseline');

subplot(2,2,2);
imagesc(c_range, d_range, RESNORM(:,:,ib0)); axis xy; colorbar;
xlabel('c'); ylabel('d'); title('Residual norm over (c,d), b fixed');

subplot(2,2,3);
imagesc(c_range, d_range, X(:,:,ib0)); axis xy; colorbar;
xlabel('c'); ylabel('d'); title('x over (c,d), b fixed');

subplot(2,2,4);
imagesc(c_range, d_range, Y(:,:,ib0)); axis xy; colorbar;
xlabel('c'); ylabel('d'); title('y over (c,d), b fixed');

% ---- Fraction of (c,d) box where solution is a "good fit" ----
tol = 1e-3;  % define "good fit" as resnorm below this
goodFrac = mean(RESNORM(:,:,ib0) < tol, 'all');
fprintf('Fraction of (c,d) grid at baseline b with resnorm < %.g: %.1f%%\n', ...
    tol, 100*goodFrac);

% ---- How does the b band shift the feasible region? ----
figure('Name','Effect of b on residual norm');
for ib = 1:nB
    subplot(1,nB,ib);
    imagesc(c_range, d_range, RESNORM(:,:,ib)); axis xy; caxis([0, max(RESNORM(:))]);
    title(sprintf('b=%.1f', b_range(ib)));
    if ib==1, ylabel('d'); end
    xlabel('c');
end
sgtitle('Residual norm across (c,d) for varying b');
