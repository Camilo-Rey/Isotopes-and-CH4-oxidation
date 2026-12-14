function [fitResult, gof] = flexibleRegression(x, y, fitType, options)
% FLEXIBLEREGRESSION Performs linear, logarithmic, exponential, or log-log regression
%
% Syntax:
%   [fitResult, gof] = flexibleRegression(x, y, fitType)
%   [fitResult, gof] = flexibleRegression(x, y, fitType, options)
%
% Inputs:
%   x - Independent variable data
%   y - Dependent variable data
%   fitType - Type of regression: 'linear', 'logarithmic', 'exponential', 'loglog'
%   options - (Optional) Structure with fields:
%             .showPlot - Display plot (default: true)
%             .fontSize - Font size for text annotation (default: 11)
%             .legendLoc - Legend location ('northeast', 'northwest', etc.)
%                         (default: 'best')
%             .colorVar - Third variable for coloring points (default: [])
%             .colorLabel - Label for colorbar (default: 'Color Variable')
%             .markerSize - Size of scatter points (default: 50)
%
% Outputs:
%   fitResult - Structure containing coefficients and equation
%   gof - Goodness of fit structure with R^2, p-value, etc.
%
% Examples:
%   % Linear
%   x = 1:50; y = 2*x + 5 + randn(size(x))*3;
%   [fit, gof] = flexibleRegression(x, y, 'linear');
%
%   % Logarithmic with color variable
%   x = 1:0.5:50; y = 3*log(x) + 2 + randn(size(x))*0.5;
%   z = x.^2; % Third variable for coloring
%   options.colorVar = z;
%   options.colorLabel = 'x²';
%   [fit, gof] = flexibleRegression(x, y, 'logarithmic', options);
%
%   % Log-log regression
%   x = 1:0.5:50; y = 2*x.^1.5 + randn(size(x))*5;
%   [fit, gof] = flexibleRegression(x, y, 'loglog');

% Parse inputs
if nargin < 4
    options.showPlot = true;
    options.fontSize = 11;
    options.legendLoc = 'best';
    options.colorVar = [];
    options.colorLabel = 'Color Variable';
    options.markerSize = 50;
else
    if ~isfield(options, 'showPlot'), options.showPlot = true; end
    if ~isfield(options, 'fontSize'), options.fontSize = 11; end
    if ~isfield(options, 'legendLoc'), options.legendLoc = 'best'; end
    if ~isfield(options, 'colorVar'), options.colorVar = []; end
    if ~isfield(options, 'colorLabel'), options.colorLabel = 'Color Variable'; end
    if ~isfield(options, 'markerSize'), options.markerSize = 50; end
end

% Ensure column vectors
x = x(:);
y = y(:);
if ~isempty(options.colorVar)
    options.colorVar = options.colorVar(:);
end

% Remove NaN values and apply fit-specific constraints
switch lower(fitType)
    case 'logarithmic'
        validIdx = ~isnan(x) & ~isnan(y) & x > 0;
    case 'exponential'
        validIdx = ~isnan(x) & ~isnan(y) & y > 0;
    case 'loglog'
        validIdx = ~isnan(x) & ~isnan(y) & x > 0 & y > 0;
    otherwise
        validIdx = ~isnan(x) & ~isnan(y);
end

% Also remove NaN from color variable if provided
if ~isempty(options.colorVar)
    validIdx = validIdx & ~isnan(options.colorVar);
    options.colorVar = options.colorVar(validIdx);
end

x = x(validIdx);
y = y(validIdx);

if isempty(x)
    error('No valid data points for regression');
end

n = length(x);

% Perform regression based on type
switch lower(fitType)
    case 'linear'
        [fitResult, gof, yFit] = performLinear(x, y, n);
        
    case 'logarithmic'
        [fitResult, gof, yFit] = performLogarithmic(x, y, n);
        
    case 'exponential'
        [fitResult, gof, yFit] = performExponential(x, y, n);
        
    case 'loglog'
        [fitResult, gof, yFit] = performLogLog(x, y, n);
        
    otherwise
        error('fitType must be ''linear'', ''logarithmic'', ''exponential'', or ''loglog''');
end

% Display results
fprintf('%s Regression Results:\n', fitType);
fprintf('Equation: %s\n', fitResult.equation);
fprintf('R² = %.4f\n', gof.rsquare);
fprintf('p-value = %.4e\n', gof.pvalue);

% Plot if requested
if options.showPlot
    %figure;
    hold on;
    
    % Create scatter plot with optional color variable
    if isempty(options.colorVar)
        scatter(x, y, options.markerSize, 'b', 'filled', 'MarkerFaceAlpha', 1);
    else
        scatter(x, y, options.markerSize, options.colorVar,'filled', 'MarkerFaceAlpha', 1);
        colormap(parula);

    end
    
    % Plot fit line
    xFit = linspace(min(x), max(x), 200);
    switch lower(fitType)
        case 'linear'
            yFitLine = fitResult.a * xFit + fitResult.b;
        case 'logarithmic'
            yFitLine = fitResult.a * log(xFit) + fitResult.b;
        case 'exponential'
            yFitLine = fitResult.a * exp(fitResult.b * xFit);
        case 'loglog'
            yFitLine = fitResult.a * xFit.^fitResult.b;
    end
    plot(xFit, yFitLine, 'k-', 'LineWidth', 2);
    
    % Create text annotation in legend position
    textPos = getLegendPosition(gca, options.legendLoc);
    
    % Create text annotation
    textStr = {sprintf('R² = %.2f', gof.rsquare), ...
               sprintf('p = %.2f', gof.pvalue)};
    
    % Add text box with white background
    text(textPos(1), textPos(2), textStr, ...
        'FontSize', options.fontSize, ...       
        'VerticalAlignment', 'top', ...
        'HorizontalAlignment', 'left', ...
        'Units', 'normalized');
    
    xlabel('x', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('y', 'FontSize', 12, 'FontWeight', 'bold');
    title([upper(fitType(1)), fitType(2:end), ' Regression'], 'FontSize', 14, 'FontWeight', 'bold');
    %grid on;
    hold off;
end

end

function [fitResult, gof, yFit] = performLinear(x, y, n)
% Linear regression: y = a*x + b
X = [x, ones(n, 1)];
coeffs = X \ y;
a = coeffs(1);
b = coeffs(2);

yFit = a * x + b;
[rSquared, pValue] = calculateStats(y, yFit, n, 2);

fitResult.a = a;
fitResult.b = b;
fitResult.equation = sprintf('y = %.4f*x + %.4f', a, b);
gof.rsquare = rSquared;
gof.pvalue = pValue;
gof.rmse = sqrt(sum((y - yFit).^2) / (n - 2));
end

function [fitResult, gof, yFit] = performLogarithmic(x, y, n)
% Logarithmic regression: y = a*log(x) + b
logX = log(x);
X = [logX, ones(n, 1)];
coeffs = X \ y;
a = coeffs(1);
b = coeffs(2);

yFit = a * logX + b;
[rSquared, pValue] = calculateStats(y, yFit, n, 2);

fitResult.a = a;
fitResult.b = b;
fitResult.equation = sprintf('y = %.4f*log(x) + %.4f', a, b);
gof.rsquare = rSquared;
gof.pvalue = pValue;
gof.rmse = sqrt(sum((y - yFit).^2) / (n - 2));
end

function [fitResult, gof, yFit] = performExponential(x, y, n)
% Exponential regression: y = a*exp(b*x)
% Transform to linear: log(y) = log(a) + b*x
logY = log(y);
X = [x, ones(n, 1)];
coeffs = X \ logY;
b = coeffs(1);
logA = coeffs(2);
a = exp(logA);

yFit = a * exp(b * x);
[rSquared, pValue] = calculateStats(y, yFit, n, 2);

fitResult.a = a;
fitResult.b = b;
fitResult.equation = sprintf('y = %.4f*exp(%.4f*x)', a, b);
gof.rsquare = rSquared;
gof.pvalue = pValue;
gof.rmse = sqrt(sum((y - yFit).^2) / (n - 2));
end

function [fitResult, gof, yFit] = performLogLog(x, y, n)
% Log-log regression: y = a*x^b
% Transform to linear: log(y) = log(a) + b*log(x)
logX = log(x);
logY = log(y);
X = [logX, ones(n, 1)];
coeffs = X \ logY;
b = coeffs(1);
logA = coeffs(2);
a = exp(logA);

yFit = a * x.^b;
[rSquared, pValue] = calculateStats(y, yFit, n, 2);

fitResult.a = a;
fitResult.b = b;
fitResult.equation = sprintf('y = %.4f*x^{%.4f}', a, b);
gof.rsquare = rSquared;
gof.pvalue = pValue;
gof.rmse = sqrt(sum((y - yFit).^2) / (n - 2));
end

function [rSquared, pValue] = calculateStats(y, yFit, n, numParams)
% Calculate R-squared and p-value
SSres = sum((y - yFit).^2);
SStot = sum((y - mean(y)).^2);
rSquared = 1 - SSres/SStot;

% Calculate p-value for the model
MSE = SSres / (n - numParams);
MSR = (SStot - SSres) / (numParams - 1);
F_stat = MSR / MSE;
pValue = 1 - fcdf(F_stat, numParams - 1, n - numParams);
end

function pos = getLegendPosition(ax, location)
% Get position for text box based on legend location (in normalized units)
margin = 0.3; % Distance from edges

switch lower(location)
    case 'north'
        pos = [0.5 - 0.15, 0.95];
    case 'south'
        pos = [0.5 - 0.15, margin];
    case 'east'
        pos = [0.95 - 0.3, 0.5];
    case 'west'
        pos = [margin, 0.5];
    case 'northeast'
        pos = [0.95 - 0.3, 0.95];
    case 'northwest'
        pos = [margin, 0.95];
    case 'southeast'
        pos = [0.95 - 0.3, margin];
    case 'southwest'
        pos = [margin, margin];
    case 'best'
        % Default to northeast
        pos = [0.95 - 0.3, 0.95];
    otherwise
        pos = [0.95 - 0.3, 0.95];
end
end