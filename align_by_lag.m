function [lagSamples, lagTime, t, xg, yg, y_aligned_grid, y_aligned_input, meta] = ...
    align_by_lag(t1, x, t2, y, varargin)
% ALIGN_BY_LAG  Estimate lag between two time series and align them.
% Robust to irregular timestamps and trends. Returns alignment both on a
% common uniform grid and on your original X grid (same size as input x).
%
% Inputs:
%   t1,x  : time and data for series X (reference series; any vector shape)
%   t2,y  : time and data for series Y (to be shifted; any vector shape)
%
% Options (name/value):
%   'MaxLagTime' : maximum |lag| to search (in time units). Default = 0.1 * overlap length
%   'Method'     : 'xcorr' (default; normalized cross-correlation)
%   'Plot'       : true/false (default false) quick diagnostic plots
%
% Outputs:
%   lagSamples      : lag in samples on the common grid ( + => Y delayed vs X )
%   lagTime         : lag in time units
%   t               : common uniform time grid over the overlap
%   xg, yg          : preprocessed signals on the common grid (detrended, z-scored)
%   y_aligned_grid  : Y shifted on the common grid (same length as xg), NaN padded
%   y_aligned_input : Y shifted on the ORIGINAL X grid (same size/shape as input x)
%   meta            : struct with details (corr curve, lags, dt, etc.)

% ---- Parse options
p = inputParser;
p.addParameter('MaxLagTime', [], @(v) isempty(v) || isscalar(v));
p.addParameter('Method', 'xcorr', @(s) any(strcmpi(s,{'xcorr'})));
p.addParameter('Plot', false, @(b) islogical(b) && isscalar(b));
p.parse(varargin{:});
MaxLagTime = p.Results.MaxLagTime;
method     = lower(p.Results.Method);
doPlot     = p.Results.Plot;

% ---- Preserve originals for output shape
t1_orig = t1; x_orig = x; t2_orig = t2; y_orig = y;

% ---- Columnize for internal ops
t1 = t1(:); x = x(:);
t2 = t2(:); y = y(:);

% ---- Remove NaNs for estimation
valid1 = isfinite(t1) & isfinite(x);
valid2 = isfinite(t2) & isfinite(y);
t1c = t1(valid1); xc = x(valid1);
t2c = t2(valid2); yc = y(valid2);

if numel(t1c)<3 || numel(t2c)<3
    error('Not enough valid samples after removing NaNs.');
end

% ---- Overlap window
tStart = max(min(t1c), min(t2c));
tEnd   = min(max(t1c), max(t2c));
if ~(tEnd > tStart)
    error('No time overlap between the two series.');
end

% ---- Robust dt from sorted-unique times
t1u = unique(t1c(~isnan(t1c)));
t2u = unique(t2c(~isnan(t2c)));
dt1 = median(diff(t1u));
dt2 = median(diff(t2u));
dt  = max(dt1, dt2);
t    = (tStart:dt:tEnd).';  % common grid

% ---- Interpolate to common grid (shape-preserving)
xg = interp1(t1c, xc, t, 'pchip');
yg = interp1(t2c, yc, t, 'pchip');

% Ensure finite overlap on grid
good = isfinite(xg) & isfinite(yg);
t  = t(good);
xg = xg(good);
yg = yg(good);

N = numel(t);
if N < 16
    error('Overlap too short after interpolation.');
end

% ---- Preprocess to avoid edge bias
xg = detrend(xg, 'linear');  xg = (xg - mean(xg)) / std(xg);
yg = detrend(yg, 'linear');  yg = (yg - mean(yg)) / std(yg);

% ---- Max lag window
Trec = t(end) - t(1);
if isempty(MaxLagTime) || ~(MaxLagTime > 0)
    MaxLagTime = 0.10 * Trec;
end
maxLagSamples = max(1, min(N-2, round(MaxLagTime / dt)));

% ---- Lag estimation (normalized cross-correlation)
[c,lags] = xcorr(yg, xg, maxLagSamples, 'coeff'); % corr of Y vs X
[~,I] = max(c);
lagSamples = lags(I);
lagTime = lagSamples * dt;

% ---- Align on common grid (NaN-padded, same length as xg)
y_aligned_grid = nan(size(yg));
if lagSamples > 0
    % Y delayed → shift Y left
    y_aligned_grid(1:end-lagSamples) = yg(lagSamples+1:end);
elseif lagSamples < 0
    % Y advanced → shift Y right
    k = -lagSamples;
    y_aligned_grid(k+1:end) = yg(1:end-k);
else
    y_aligned_grid = yg;
end

% ---- Align on ORIGINAL input X grid (same size/shape as x_orig)
% Use original (possibly non-sanitized) Y vs time, but base vector for interp
% must be strictly monotonic and unique:
t2_col = t2_orig(:); y_col = y_orig(:);
[ t2_base, iu ] = unique(t2_col, 'stable');    % keep first occurrences
y_base = y_col(iu);

y_on_x_col = interp1(t2_base + lagTime, y_base, t1(:), 'linear', nan);

% reshape to EXACT size of original x
y_aligned_input = reshape(y_on_x_col, size(x_orig));

% ---- Meta for inspection
meta = struct();
meta.methodUsed    = method;
meta.maxLagSamples = maxLagSamples;
meta.dt            = dt;
meta.corrCurve     = c;
meta.corrLags      = lags;
meta.gridLength    = N;

% ---- Optional plots
if doPlot
    figure('Name','align\_by\_lag diagnostics');
    tl = tiledlayout(3,1,'TileSpacing','compact');

    % Preprocessed grid signals
    nexttile;
    plot(t, xg, 'DisplayName','xg (z-score)'); hold on;
    plot(t, y_aligned_grid, 'DisplayName','y aligned on grid'); grid on; legend;
    title(sprintf('Common grid (dt=%.3g). Lag = %.3g samples = %.3g time', dt, lagSamples, lagTime));

    % Correlation curve
    nexttile;
    plot(lags*dt, c); grid on;
    xlabel('Lag (time units)'); ylabel('Correlation');
    title('Normalized cross-correlation');
    xline(lagTime, '--');

    % Original input grid alignment
    nexttile;
    % Ensure vectors for plotting
    t1_plot = t1_orig(:);
    x_plot  = x_orig(:);
    y_plot  = y_aligned_input(:);
    plot(t1_plot, x_plot, 'DisplayName','x (original)'); hold on;
    plot(t1_plot, y_plot, 'DisplayName','y aligned on input grid');
    grid on; legend;
    title('Alignment on original input grid');
    xlabel('t1');
    ylabel('value');

    title(tl, 'align\_by\_lag diagnostics');
end
end