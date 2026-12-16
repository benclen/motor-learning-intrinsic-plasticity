function [fitresult, gof] = FitBoltzmann_log(x, y, floor_log, ceiling_log)
%FITBOLTZMANN_LOG Fit a Boltzmann sigmoid to log10 MEP amplitude vs stimulus intensity
%
%   [fitresult, gof] = utils.FitBoltzmann_log(x, y, floor_log, ceiling_log)
%
%   Model:  y = min + (max - min) / (1 + exp((x50 - x) / spread))
%
%   The plateaus are fixed (lower and upper bounds equal), so only spread and
%   x50 are estimated:
%       min = floor_log    (log10 uV, from pre-stimulus EMG)
%       max = ceiling_log  (log10 uV, from the largest MEPs)
%
%   Inputs:
%       x           - stimulus intensity (% MSO)
%       y           - log10 MEP amplitude (log10 uV)
%       floor_log   - fixed lower plateau
%       ceiling_log - fixed upper plateau
%
%   Outputs:
%       fitresult - cfit object; coefficients ordered [max, min, spread, x50]
%       gof       - goodness-of-fit structure (rsquare, dfe, adjrsquare, ...)

[xData, yData] = prepareCurveData(x, y);

ft = fittype('min+((max-min)/(1+exp((x50-x)/spread)))', 'independent', 'x', 'dependent', 'y');
opts = fitoptions('Method', 'NonlinearLeastSquares');
opts.Display = 'Off';

% Coefficient order: [max, min, spread, x50]
opts.StartPoint = [ceiling_log floor_log 10 50];
opts.Lower      = [ceiling_log floor_log 1 10];
opts.Upper      = [ceiling_log floor_log 90 150];

[fitresult, gof] = fit(xData, yData, ft, opts);
end
