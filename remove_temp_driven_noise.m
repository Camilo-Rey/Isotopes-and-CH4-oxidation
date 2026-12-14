function [y_denoised, y_hat_1Hz, model] = remove_temp_driven_noise(y, temp, fs, varargin)
% REMOVE_TEMP_DRIVEN_NOISE  Remove temperature-driven noise from a 1 Hz series.
%
% Learns a lagged linear (FIR) mapping from temperature to the noise, using
% minute-averaged data for stability, then upsamples and subtracts the fitted
% component. Preserves the original mean of y.
%
% Usage:
%   [y_denoised, y_hat_1Hz, model] = remove_temp_driven_noise(y, temp, fs)
%   ... with options:
%   'CoarseDt'      - seconds per bin for coarse fit (default 60)
%   'MaxLagMin'     - max lag (minutes) to include (default 60)
%   'Lambda'        - ridge regularization strength (default 10)
%
% Inputs:
%   y     - target time series (Nx1), may contain NaNs
%   temp  - temperature time series (Nx1), may contain NaNs
%   fs    - sampling frequency in Hz (e.g., 1)
%
% Outputs:
%   y_denoised - y with temperature-driven component removed (mean preserved)
%   y_hat_1Hz  - fitted temperature-driven component at 1 Hz
%   model      - struct with fields: b (coeffs), intercept, CoarseDt, MaxLagMin,
%                Lambda, fs, valid masks, etc.

% --- defaults / options
p = inputParser;
p.addParameter('CoarseDt', 60);    % seconds (1 value per minute)
p.addParameter('MaxLagMin', 60);   % include up to 60 minutes of lag
p.addParameter('Lambda', 10);      % ridge regularization strength
p.parse(varargin{:});
CoarseDt  = p.Results.CoarseDt;
MaxLagMin = p.Results.MaxLagMin;
Lambda    = p.Results.Lambda;

% --- reshape and basic checks
y    = y(:);
temp = temp(:);
N    = length(y);
if length(temp) ~= N
    error('y and temp must have the same length.');
end
t_sec = (0:N-1)'/fs;

% --- bin to coarse grid (minute means that ignore NaNs)
binIdx = floor(t_sec/CoarseDt) + 1;                % 1-based bin index
M = binIdx(end);                                   % number of bins

% helper to do NaN-ignoring means per bin
nan2zero = @(x,w) (x(:).*w(:));                    % will set NaNs*0 -> NaN, so fill first
w_y    = double(~isnan(y));
w_temp = double(~isnan(temp));
y_fill    = y;    y_fill(isnan(y_fill))       = 0;
temp_fill = temp; temp_fill(isnan(temp_fill)) = 0;

sum_y    = accumarray(binIdx, y_fill,    [M 1], @sum, 0);
cnt_y    = accumarray(binIdx, w_y,       [M 1], @sum, 0);
sum_temp = accumarray(binIdx, temp_fill, [M 1], @sum, 0);
cnt_temp = accumarray(binIdx, w_temp,    [M 1], @sum, 0);

yC    = sum_y ./ max(cnt_y,1);                      % coarse y (NaN where cnt==0)
yC(cnt_y==0) = NaN;
tempC = sum_temp ./ max(cnt_temp,1);
tempC(cnt_temp==0) = NaN;

tC = ((0:M-1)') * CoarseDt;                         % coarse time (sec)

% --- build lag matrix for temperature (0..K lags)
K = round(MaxLagMin * 60 / CoarseDt);               % number of coarse lag steps
X = nan(M, K+1);                                    % columns: tempC at lags 0..K
for k = 0:K
    X(1+k:end, k+1) = tempC(1:end-k);
end
X = [ones(M,1), X];                                 % add intercept
rowValid = isfinite(yC) & all(isfinite(X),2);       % need complete rows for LS

if nnz(rowValid) < max(30, 2*(K+1))
    warning('Few valid coarse samples (%d). Consider reducing MaxLagMin or CoarseDt.', nnz(rowValid));
end

% --- ridge regression (no penalty on intercept)
P = size(X,2);
R = Lambda * eye(P);
R(1,1) = 0;  % don't penalize intercept
b = (X(rowValid,:)'*X(rowValid,:) + R) \ (X(rowValid,:)'*yC(rowValid));

y_hat_coarse = X*b;                                 % coarse fitted component

% --- upsample fitted component to 1 Hz
y_hat_1Hz = interp1(tC, y_hat_coarse, t_sec, 'linear', NaN);
% fill any NaNs (edges) with nearest valid coarse fit
if any(isnan(y_hat_1Hz))
    y_hat_1Hz = fillmissing(y_hat_1Hz, 'nearest');
end

% --- subtract zero-mean component to preserve original mean of y
validY = ~isnan(y);
mean_hat = mean(y_hat_1Hz(validY), 'omitnan');
y_denoised = y; % copy
y_denoised(validY) = y(validY) - (y_hat_1Hz(validY) - mean_hat);

% --- package model info
model = struct('b',b, 'Intercept', b(1), 'CoarseDt',CoarseDt, 'MaxLagMin',MaxLagMin, ...
               'Lambda',Lambda, 'fs',fs, 'K',K, 'tC',tC, 'yC',yC, 'tempC',tempC);

% --- quick diagnostics (optional)
fprintf('FIR lags: 0..%d bins (%.1f min), Lambda=%.2g, bins used=%d/%d\n', ...
        K, K*CoarseDt/60, Lambda, nnz(rowValid), M);
end