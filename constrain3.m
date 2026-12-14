%% Constrained solve for: a = bx + cy + dz; e = x + y + z; z = alpha*y; f = y - z
% x, y, z in [0, e];  alpha in [0, 1]
% Since the exact algebraic solution violates the bounds (measurement
% noise in a,b,c,d,e,f), we solve it as a bounded nonlinear least-squares
% problem: find [x,y,z,alpha] that minimizes the residuals of all four
% equations simultaneously, subject to the physical bounds.

function [x,y,z,alpha,resnorm,exitflag]=constrain3(a,b,c,d,e,f,report)
%% ---- Residual function ----
% v = [x, y, z, alpha]
% resid = @(v) [ a*e - b*v(1) - c*v(2) - d*v(3);   % eq (1)
%                e - v(1) - v(2) - v(3);          % eq (2)
%                v(3) - v(4)*v(2);                % eq (3): z - alpha*y
%                f - v(2) + v(3) ];                % eq (4): f - y + z

    % Scale-normalized version: each equation's residual is divided by
    % its own natural scale before squaring, so eq(1) (scale ~|a|) no
    % longer dominates eq(4) (scale ~|f|) just because a is numerically
    % larger. Use this if you want the FIT ITSELF to treat all four
    % equations as equally important, not just the reporting after the fact.

    % IMPORTANT: scales must be FIXED constants, not live optimization
    % variables. An earlier version divided eq(3) by v(3) itself, which
    % collapses toward MATLAB's eps (~2.2e-16) whenever the search visits
    % z near its lower bound of 0 -- exploding that residual term and
    % corrupting the whole fit. z is bounded in [0,e], so e is a safe,
    % fixed scale for eq(3) as well.
    sA = max(abs(a*e),eps); sE = max(abs(e),eps); sF = max(abs(f),eps);
    sZ = max(abs(e),eps);   % fixed scale for eq(3), since z in [0,e]
    resid = @(v) [ (a*e - b*v(1) - (b-c)*v(2) - (b+c-d)*v(3)) / sA;
                   (e - v(1) - v(2) - v(3))       / sE;
                   (v(3) - v(4)*v(2))              / sZ;
                   (f - v(2) + v(3))               / sF ];    

%% ---- Bounds ----
lb = [0.1,   0.1,   0.1,   0];   % x,y,z >= 0 ; alpha >= 0
ub = [e,   e,   e,   1];   % x,y,z <= e ; alpha <= 1

%% ---- Initial guess ----
% Start from the midpoint of the box (robust, no bias toward a corner)
v0 = [e/2, e/2, e/2, 0.5];

%% ---- Solve ----
    opts = optimoptions('lsqnonlin', 'Display', 'off', ...
        'FunctionTolerance',1e-12,'OptimalityTolerance',1e-12,'StepTolerance',1e-14);
    [v_sol, resnorm, ~, exitflag] = lsqnonlin(resid, v0, lb, ub, opts);
    x = v_sol(1); y = v_sol(2); z = v_sol(3); alpha = v_sol(4);

if report==1

%% ---- Sanity checks on constraints ----
fprintf('\n--- Constraint check ---\n');
fprintf('0 <= x=%.4f <= e=%.4f : %d\n', x, e, (x>=-1e-9 && x<=e+1e-9));
fprintf('0 <= y=%.4f <= e=%.4f : %d\n', y, e, (y>=-1e-9 && y<=e+1e-9));
fprintf('0 <= z=%.4f <= e=%.4f : %d\n', z, e, (z>=-1e-9 && z<=e+1e-9));
fprintf('0 <= alpha=%.4f <= 1  : %d\n', alpha, (alpha>=-1e-9 && alpha<=1+1e-9));

end

end