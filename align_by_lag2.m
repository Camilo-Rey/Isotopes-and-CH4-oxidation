function [lagSamples, lagTime, t, xg, yg, y_aligned_grid, y_aligned_input, meta] = ...
    align_by_lag2(t1, x, t2, y, varargin)
% ALIGN_BY_LAG  Estimate lag between two time series and align them.
% Handles irregular timestamps, trends, and edge effects.
%
% Inputs:
%   t1,x  : time and data for series X (reference series)
%   t2,y  : time and data for series Y (to be shifted)
%
% Options (name/value):
%   'MaxLagTime' : maximum |lag| to search (in time units of t1/t2). Default = 0.1 * record length
%   'Method'     : 'xcorr' (default, normalized cross-correlation)
%
% Outputs:
%   lagSamples     : estimated lag in samples on the common grid (positive => Y delayed vs X)
%   lagTime        : estimated lag in time units
%   t              : common time grid (uniform over overlap)
%   xg, yg         : resampled, preprocessed signals on common grid
%   y_aligned_grid : Y shifted and NaN-padded on the common grid
%   y_aligned_input: Y shifted and NaN-padded on the original input grid (same length as x)
%   meta           : struct with details (corr curve, method used, etc.)

% ---- Parse & sanitize
p = inputParser;
p.addParameter('MaxLagTime', [], @(v) isempty(v) || isscalar(v));
p.addParameter('Method', 'xcorr', @(s) any(strcmpi(s,{'xcorr'})));
p.parse(varargin{:});
MaxLagTime = p.Results.MaxLagTime;
method     = lower(p.Results.Method);

% Ensure column vectors, remove NaNs
t1 = t1(:); x = x(:);
t2 = t2(:); y = y(:);
valid1 = isfinite(t1) & isfinite(x);
valid2 = isfinite(t2) & isfinite(y);
t1 = t1(valid1); x = x(valid1);
t2 = t2(valid2); y = y(valid2);

% ---- Build common uniform grid over overlap
tStart = max(min(t1), min(t2));
tEnd   = min(max(t1), max(t2));
dt1 = median(diff(t1));
dt2 = median(diff(t2));
dt  = max(dt1, dt2);
t   = (tStart:dt:tEnd).';

% Interpolate onto common grid
xg = interp1(t1, x, t, 'pchip');
yg = interp1(t2, y, t, 'pchip');
valid = isfinite(xg) & isfinite(yg);
t  = t(valid);
xg = xg(valid);
yg = yg(valid);

% ---- Preprocess
xg = detrend(xg, 'linear');
yg = detrend(yg, 'linear');
xg = (xg - mean(xg)) / std(xg);
yg = (yg - mean(yg)) / std(yg);

N = numel(t);
if isempty(MaxLagTime), MaxLagTime = 0.10*(t(end)-t(1)); end
maxLagSamples = max(1, min(N-2, round(MaxLagTime / dt)));

% ---- Estimate lag
[c,lags] = xcorr(yg, xg, maxLagSamples, 'coeff');
[~,I] = max(c);
lagSamples = lags(I);
lagTime = lagSamples * dt;

% ---- Align Y on common grid (always same length as xg)
y_aligned_grid = nan(size(yg));
if lagSamples > 0
    % Y is delayed relative to X → shift Y left
    y_aligned_grid(1:end-lagSamples) = yg(lagSamples+1:end);
elseif lagSamples < 0
    % X is delayed relative to Y → shift Y right
    k = -lagSamples;
    y_aligned_grid(k+1:end) = yg(1:end-k);
else
    % Perfect alignment
    y_aligned_grid = yg;
end

% ---- Align Y on original input X grid (same length as x)
t_shifted = t2 + lagTime;   % shift y's time axis by estimated lag
y_aligned_input = interp1(t_shifted, y, t1, 'linear', nan);

% ---- Meta info
meta = struct();
meta.methodUsed   = method;
meta.maxLagSamples= maxLagSamples;
meta.dt           = dt;
meta.corrCurve    = c;
meta.corrLags     = lags;

end