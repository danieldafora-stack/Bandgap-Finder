function [iMin, bline, Sbl] = baseline(E, Fun, winsize, iv, fv)
% baseline  Find the flattest segment of a curve and return a linear fit
%   [iMin, bline, Sbl] = baseline(E, Fun, winsize, iv, fv)
%   E        - x vector (energy or wavelength)
%   Fun      - y vector (signal)
%   winsize  - number of points in the sliding window used to evaluate flatness
%   iv, fv   - search interval (start and end indices) for the sliding window
%   iMin     - index where the window has minimum standard deviation
%   bline    - 1x2 vector of linear fit coefficients [slope, intercept]
%   Sbl      - structure returned by polyfit (contains fit diagnostics)

%% Find the flattest window in the specified search range
% Initialize a very large minimum standard deviation and index
stdMin = 1e10;
iMin = 0;

% Slide a window of length winsize across the interval [iv, fv-winsize]
% and pick the window with the smallest standard deviation of Fun.
for i = iv:(fv - winsize)
    stdev = std(Fun(i : i + winsize));   % std of current window
    if stdev < stdMin
        stdMin = stdev;                  % update minimum std
        iMin = i;                         % store index of best window
    end
end

%% Fit a straight line to the selected baseline window
% Use polyfit to obtain slope and intercept for the baseline segment
[bline, Sbl] = polyfit(E(iMin : iMin + winsize), Fun(iMin : iMin + winsize), 1);

% bline(1) is slope, bline(2) is intercept
% Sbl contains fit diagnostics (e.g., R-squared info via polyfit outputs)

end