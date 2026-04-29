clc; clear all; close all;

%% Data Reading
filename = ("Cl-EtOH.csv");        % CSV exported from Origin (already Tauc-transformed)
% Read CSV skipping first row (header). Columns: Energy (eV or nm), F(R)
f = csvread(filename,1,0);
Energy = f(:,1);                   % independent variable (energy or wavelength)
FR = f(:,2);                       % measured transformed reflectance F(R)

%% Data processing
% If needed, transform %R to Kubelka-Munk F(R) (commented out)
% FR = ((1 - R) ./ (2 .* R)).^2;

E = Energy;                        % working energy vector
Fun = FR;                          % working F(R) vector

%% Chunk search parameters (for automated Tauc segment selection)
TL = length(Fun);                  % total length of the curve
MinChunk = round(20);              % minimum chunk length (points)
MaxChunk = round(50);              % maximum chunk length (points)
winsize = 60;                      % baseline window size (points)
iv = 800; fv = 1000;               % indices for baseline search (initial/final guesses)
Slomin = 0.7; Slomax = 3;          % acceptable slope range for Tauc linear region
wsize = 10;                        % window for Urbach fit
iU = 691;                          % starting index for Urbach region (example)

% Prepare storage for slope scanning
R2Max = 0;                         % best R^2 found so far
Slopevec = zeros(MaxChunk - MinChunk, TL - MinChunk);

% Search all candidate linear chunks and keep the best by R^2 within slope bounds
for chunkS = 1 : MaxChunk - MinChunk
    for chunkR = 1 : TL - MinChunk - chunkS
        Xchunk = E(chunkR : MinChunk + chunkS + chunkR - 2);
        Ychunk = Fun(chunkR : MinChunk + chunkS + chunkR - 2);
        [p, S] = polyfit(Xchunk, Ychunk, 1);   % linear fit: p(1)=slope, p(2)=intercept
        Slopevec(chunkR, chunkS) = p(1);
        % accept only slopes within physical/expected range
        if p(1) > Slomin && p(1) < Slomax
            if S.rsquared > R2Max
                R2Max = S.rsquared;            % update best R^2
                R2Maxsave = R2Max;
                bestfit = p;                   % store best-fit coefficients
                chunkF = [Xchunk Ychunk];      % store points used for best fit
            end
        end
    end
end

% Construct full Tauc fit line from best-fit coefficients
Fitline = polyval(bestfit, E);
[SlopeMax, SlopeMin] = bounds(max(Slopevec)); % quick summary of slope scan

% Baseline estimation (uses external baseline function)
[iMin, bline, Sbl] = baseline(E, Fun, winsize, iv, fv); % returns baseline coeffs etc.
fitbline = polyval(bline, E);

% Estimate band gap from intersection of Tauc line and baseline line
% Eg = (bestfit(2) - bline(2)) / (bline(1) - bestfit(1));
Eg = (bestfit(2) - bline(2)) / (bline(1) - bestfit(1));

%% Joint linear model fit to obtain full covariance and analytic uncertainty
x_tauc = chunkF(:,1);              % x data for Tauc region
y_tauc = chunkF(:,2);              % y data for Tauc region

% baseline points indices and vectors
idx_base = iMin : min(iMin + winsize, length(E));
x_base = E(idx_base); x_base = x_base(:);
y_base = Fun(idx_base); y_base = y_base(:);

% Build combined design matrix: [a*x + b] for Tauc and [c + d*x] for baseline
X_t = [x_tauc, ones(size(x_tauc)), zeros(size(x_tauc)), zeros(size(x_tauc))];
X_b = [zeros(size(x_base)), zeros(size(x_base)), ones(size(x_base)), x_base];
X_all = [X_t; X_b];
y_all = [y_tauc; y_base];

% Fit linear model without intercept (intercept handled in design matrix)
mdl = fitlm(X_all, y_all, 'Intercept', false);
theta = mdl.Coefficients.Estimate;    % parameter vector [a; b; c; d]
C = mdl.CoefficientCovariance;        % 4x4 covariance matrix

a = theta(1); b = theta(2); c = theta(3); d = theta(4);

% Analytic propagation for x0 = (c - b) / (a - d)
if abs(a) < eps*1e3
    warning('Tauc slope a is very small; analytic uncertainty may be unstable.');
end
D = (a - d);
N = (c - b);
grad = [ -N/(D^2); -1/D; 1/D;  N/(D^2) ];   % gradient ∂x0/∂[a b c d]
var_x0 = grad' * C * grad;                  % variance via covariance propagation
sigma_x0 = sqrt(max(var_x0, 0));            % 1-sigma uncertainty
x0 = (c - b) / (a - d);                     % joint-fit band gap intercept
fprintf('Joint-fit Eg intercept x0 = %.4f ± %.4f (1σ analytic)\n', x0, sigma_x0);

% Optional residual bootstrap to obtain robust CI for Eg
resid = y_all - X_all * theta;
Nboot = 2000;
x0_samples = nan(Nboot,1);
rng(0);
for i = 1:Nboot
    resampled = resid(randi(numel(resid), numel(resid), 1));
    y_boot = X_all * theta + resampled;
    mdl_boot = fitlm(X_all, y_boot, 'Intercept', false);
    th = mdl_boot.Coefficients.Estimate;
    a_i = th(1); b_i = th(2); c_i = th(3); d_i = th(4);
    if abs(a_i) < eps*1e3
        x0_samples(i) = NaN;
    else
        x0_samples(i) = (c_i - b_i) / (a_i - d_i);
    end
end
x0_samples = x0_samples(~isnan(x0_samples));
ci = prctile(x0_samples, [2.5 97.5]);
fprintf('Bootstrap Eg = %.4f, 95%% CI [%.4f, %.4f]\n', mean(x0_samples), ci(1), ci(2));

theta_Tauc = [theta(1), theta(2)];   % [a, b] for plotting Tauc line
theta_basel = [theta(4), theta(3)];  % [d, c] for baseline (note order for polyval)

slope_rate = theta(4) / theta(1) * 100; % baseline-to-Tauc slope ratio (percent)

%% Urbach energy (calls external function)
[EU, Uci, R2U, Evec, FvecU, Efitx, Yfit] = Urbach_energy_fitlm(E, Fun, x0, wsize, iU);

%% Plot results
figure(1);
plot(E, Fun, 'k'); hold on;                     % raw data
newFitline = polyval(theta_Tauc, E);
plot(E, newFitline, 'b');                       % joint-fit Tauc line
plot(chunkF(:,1), chunkF(:,2), 'r');            % points used for Tauc fit
xline(x0, '--b');                               % Eg intercept line
newbasel = polyval(theta_basel, E);
plot(E, newbasel, 'm');                         % baseline
plot(E(iMin:iMin+winsize), Fun(iMin:iMin+winsize), 'c'); % baseline window highlight
hold off;

%% Model diagnostics and stats
disp(mdl.Rsquared);                              % R^2 structure
disp(mdl.Coefficients);                          % coefficients table

condX = cond(X_all);                             % condition number of design matrix
fprintf('cond(X_all) = %.2e\n', condX);
fprintf('baseline ratio = %.2e\n', slope_rate);

% Residuals, leverage and Cook's distance (computed but plotting optional)
res = mdl.Residuals.Raw;
lev = mdl.Diagnostics.Leverage;
cooks = mdl.Diagnostics.CooksDistance;

%% Export data to spreadsheet for repository
ExpMat = zeros(TL, 22);                          % preallocate (adjust columns if needed)
ExpMat(:,1) = E;                                 % energy
ExpMat(:,2) = Fun;                               % F(R)
ExpMat(:,3) = Fitline;                           % initial Tauc line
ExpMat(1:length(chunkF),4) = chunkF(:,1);        % chosen energy points
ExpMat(1:length(chunkF),5) = chunkF(:,2);        % chosen F(R) points

% metadata and fit results in first rows
ExpMat(1,6)  = MinChunk;                         % MinChunk
ExpMat(2,6)  = winsize;                          % baseline window
ExpMat(1,7)  = x0;                               % gap (Eg)
ExpMat(1,8)  = 95;                               % CI percent (placeholder)
ExpMat(1,9)  = ci(1);                            % CI lower
ExpMat(1,10) = ci(2);                            % CI upper
ExpMat(1,11) = R2Maxsave;                        % best R^2
ExpMat(1,12) = slope_rate;                       % slope ratio
ExpMat(1,13) = condX;                            % condition number
ExpMat(1,14) = EU;                               % Urbach energy
ExpMat(1,15) = Uci(1);                           % Urbach CI lower
ExpMat(1,16) = Uci(2);                           % Urbach CI upper
ExpMat(1,17) = R2U;                              % Urbach R^2
ExpMat(:,18) = newbasel;                         % baseline values
ExpMat(1:length(Evec),19) = Evec;                % Urbach E vector
ExpMat(1:length(FvecU),20) = FvecU;              % Urbach F vector
ExpMat(1:length(Efitx),21) = Efitx;              % Urbach fit x
ExpMat(1:length(Yfit),22) = Yfit;                % Urbach fit y

ext = extractBetween(filename, 1, length(char(filename)) - 4);
writematrix(ExpMat, strcat('gap', ext), 'FileType', 'spreadsheet');  % write to spreadsheet