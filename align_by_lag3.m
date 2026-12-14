function [lagSamples, lagTime, t_shifted, xg, yg, y_aligned_grid, y_aligned_input, meta] = ...
    align_by_lag3(t1, x, t2, y, varargin)
% ALIGN_BY_LAG  Estimate lag between two time series and align them.
% Handles irregular timestamps, trends, and edge effects.
%
% Inputs:
%   t1,x  : time and data for series X (reference series)
%   t2,y  : time and data for series Y (to be shifted)
%
% Options (name/value):
%   'MaxLagTime' : maximum |lag| to search (in time units of t1/t2).
%                  Default = 0.1 * record length
%   'Plot'       : true/false to show diagnostic plots (default false)
%
% Outputs:
%   lagSamples     : estimated lag in samples on the common grid
%   lagTime        : estimated lag in time units (positive = Y lags X)
%   t              : common time grid (uniform over overlap)
%   xg, yg         : resampled, preprocessed signals on common grid
%   y_aligned_grid : Y shifted and NaN-padded on common grid
%   y_aligned_input: Y shifted and NaN-padded on original X grid
%   meta           : struct with details

% ---- Parse options
p = inputParser;
p.addParameter('MaxLagTime', [], @(v) isempty(v) || isscalar(v));
p.addParameter('Plot', false, @(v) islogical(v) || isnumeric(v));
p.parse(varargin{:});
MaxLagTime = p.Results.MaxLagTime;
doPlot     = logical(p.Results.Plot);

% ---- Clean inputs
t1 = t1(:); x = x(:);
t2 = t2(:); y = y(:);
valid1 = isfinite(t1) & isfinite(x);
valid2 = isfinite(t2) & isfinite(y);
t1 = t1(valid1); x = x(valid1);
t2 = t2(valid2); y = y(valid2);

% ---- Build common uniform grid
tStart = max(min(t1), min(t2));
tEnd   = min(max(t1), max(t2));
dt1 = median(diff(t1));
dt2 = median(diff(t2));
dt  = max(dt1, dt2);
t   = (tStart:dt:tEnd).';

xg = interp1(t1, x, t, 'pchip');
yg = interp1(t2, y, t, 'pchip');
valid = isfinite(xg) & isfinite(yg);
t  = t(valid);
xg = xg(valid);
yg = yg(valid);

% ---- Preprocess: detrend + normalize
xg = detrend(xg, 'linear');
yg = detrend(yg, 'linear');
xg = (xg - mean(xg)) / std(xg);
yg = (yg - mean(yg)) / std(yg);

N = numel(t);
if isempty(MaxLagTime), MaxLagTime = 0.10*(t(end)-t(1)); end
maxLagSamples = max(1, min(N-2, round(MaxLagTime / dt)));

% ---- Cross-correlation
[c,lags] = xcorr(yg, xg, maxLagSamples, 'coeff');
[~,I] = max(c);
lagSamples = lags(I);
lagTime    = lagSamples * dt;  % positive = Y lags X

% ---- Align Y on common grid
y_aligned_grid = nan(size(yg));
if lagSamples > 0
    % Y lags X → shift Y right
    y_aligned_grid(lagSamples+1:end) = yg(1:end-lagSamples);
elseif lagSamples < 0
    % Y leads X → shift Y left
    k = -lagSamples;
    y_aligned_grid(1:end-k) = yg(k+1:end);
else
    y_aligned_grid = yg;
end

% ---- Align Y on original input grid
t_shifted = t2 - lagTime;  % subtract lag to realign with x
y_aligned_input = interp1(t_shifted, y, t1, 'linear', nan);

% ---- Meta info
meta = struct();
meta.maxLagSamples= maxLagSamples;
meta.dt           = dt;
meta.corrCurve    = c;
meta.corrLags     = lags;

% ---- Optional plots
if doPlot
    figure;
    subplot(2,1,1)
    plot(lags*dt,c,'k','LineWidth',1.2)
    hold on
    plot(lagTime,c(I),'ro','MarkerFaceColor','r')
    xlabel('Lag (time units)')
    ylabel('Correlation coeff.')
    title('Cross-correlation')
    grid on
    
    subplot(2,1,2)
    plot(t1,x,'k','LineWidth',1.2)
    hold on
    plot(t1,y_aligned_input,'r--')
    xlabel('Time')
    ylabel('Signal')
    legend('x (reference)','y aligned')
    title(sprintf('Aligned time series (lag = %.3f units)',lagTime))
    grid on
end
end