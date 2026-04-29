function [EU, ci, bestR2, Evec, FvecU, Efitx, Yfit] = Urbach_energy_fitlm(E, Fun, x0, wsize, iU)
% Urbach_energy_fitlm  Estimate Urbach energy from ln[F(R)] using sliding fits
%   [EU, ci, bestR2, Evec, FvecU, Efitx, Yfit] =
%       Urbach_energy_fitlm(E, Fun, x0, wsize, iU)
%
% Inputs
%   E      - energy vector (eV)
%   Fun    - F(R) or equivalent positive signal vector
%   x0     - bandgap intercept (eV), used to limit fitting range
%   wsize  - window length (number of points) for sliding linear fits
%   iU     - starting index for the Urbach sliding-window search
%
% Outputs
%   EU     - estimated Urbach energy (eV) = 1 / slope of ln(F) vs E
%   ci     - 95% confidence interval for EU [lower, upper]
%   bestR2 - R^2 of the selected linear fit
%   Evec   - energy vector used (positive F only)
%   FvecU  - ln(F) vector used
%   Efitx  - x values used for plotting the best-fit line (dense)
%   Yfit   - predicted ln(F) values for Efitx from the best model
%
% Notes
%   - The function selects the best local linear region for ln(F) vs E by
%     scanning windows starting at iU and choosing the window with the
%     largest signal standard deviation (heuristic to avoid flat/noisy regions).
%   - The slope returned is inverted to obtain EU. Confidence intervals are
%     propagated by inverting the slope CI from the linear model.

%% Prepare data: restrict to energies below x0 and positive F values
% Keep only points with E < x0 (optional) and F > 0 (log requires positive)
mask = E < x0;                 % optional: limit to energies below bandgap intercept
Evec = E(mask);
Fvec = Fun(mask);

% Remove non-positive values to avoid log issues
posIdx = Fvec > 0;
Evec = Evec(posIdx);
Fvec = Fvec(posIdx);

% Work in ln(F) space for Urbach analysis
FvecU = log(Fvec);

%% Sliding-window linear fits to find best Urbach region
bestR2 = -Inf;
Highsig = -Inf;    % track highest standard deviation (heuristic)
bestMdl = [];
bestE = [];
bestY = [];

% Ensure indices are valid
maxStart = min(iU + 10, length(Evec) - wsize);  % limit search to available data
if maxStart < iU
    maxStart = iU;
end

for i = iU : maxStart
    idx = i : (i + wsize);
    if idx(end) > length(Evec)
        break; % safety: stop if window exceeds data
    end
    xw = Evec(idx);
    yw = FvecU(idx);

    % Fit ln(F) ~ E using fitlm for CI and diagnostics
    T = table(xw(:), yw(:), 'VariableNames', {'E','lnF'});
    mdl = fitlm(T, 'lnF ~ E');

    R2 = mdl.Rsquared.Ordinary;
    sigma = std(yw);   % window signal spread

    % Heuristic selection: prefer windows with larger signal variation
    % (avoids selecting trivially flat/noisy windows). If desired, switch
    % to selecting by R2 directly: if R2 > bestR2
    if sigma > Highsig
        Highsig = sigma;
        bestR2 = R2;
        bestMdl = mdl;
        bestE = xw;
        bestY = yw;
    end
end

% If no model was selected, return NaNs
if isempty(bestMdl)
    warning('No valid Urbach window found; returning NaN outputs.');
    EU = NaN; ci = [NaN NaN]; bestR2 = NaN; Efitx = []; Yfit = [];
    return;
end

%% Extract slope and convert to Urbach energy
beta = bestMdl.Coefficients.Estimate;   % [intercept; slope]
slope = beta(2);                        % slope = d(lnF)/dE = 1/EU
intercept = beta(1);

% Get 95% CI for slope from fitlm
ci_coef = coefCI(bestMdl);              % rows: [lower upper] for intercept and slope
slope_ci = ci_coef(2, :);               % [lower_slope, upper_slope]

% Convert slope CI to EU CI by inversion; handle sign and order carefully
% EU = 1 / slope  => CI for EU = 1 / [upper_slope, lower_slope]
if slope == 0
    warning('Slope is zero; Urbach energy undefined.');
    EU = NaN;
    ci = [NaN NaN];
else
    EU = 1 / slope;
    % Avoid division by zero in CI endpoints
    if any(abs(slope_ci) < eps)
        warning('Slope CI includes zero; CI for EU may be unstable.');
        ci = [NaN NaN];
    else
        EU_ci = 1 ./ fliplr(slope_ci);   % invert and swap to get [lower, upper]
        ci = sort(EU_ci);                % ensure ascending order
    end
end

%% Prepare fit line for plotting
Efitx = linspace(min(bestE) - 0.1, max(bestE) + 0.1, 200)';   % dense x for plotting
Yfit = predict(bestMdl, table(Efitx, 'VariableNames', {'E'}));

%% Optional plotting (comment out if not desired)
figure;
plot(Evec, FvecU, 'k.', 'MarkerSize', 6); hold on;
plot(bestE, bestY, 'co', 'MarkerFaceColor', 'c');            % selected window
plot(Efitx, Yfit, 'r-', 'LineWidth', 1.5);                   % fitted line
xlabel('E (eV)'); ylabel('ln(F(R))');
title(sprintf('Urbach energy = %.3f eV (95%% CI: [%.3f, %.3f])  R^2 = %.3f', ...
    EU, ci(1), ci(2), bestR2));
legend('Data (lnF)','Selected window','Linear fit','Location','best');
grid on; hold off;

end