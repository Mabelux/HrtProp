function [peaks, locs] = findpeaks(data, varargin)
%FINDPEAKS Find local peaks in a vector
% Simple implementation, no Signal Processing Toolbox needed.
% Note: this file shadows the toolbox function of the same name while HaPro
% is on the path; it supports only the options listed below.
%
% [peaks, locs] = findpeaks(data)
% [peaks, locs] = findpeaks(data, 'MinPeakDistance', D)
% [peaks, locs] = findpeaks(data, 'MinPeakHeight', H)
% [peaks, locs] = findpeaks(data, 'MinPeakDistance', D, 'MinPeakHeight', H)
%
% Inputs:
%   data - data vector (1D)
%   'MinPeakDistance' - minimum distance between peaks (in samples)
%   'MinPeakHeight' - minimum peak height
%
% Outputs:
%   peaks - values at the peak positions
%   locs - peak positions (indices)

% Parse optional parameters
minPeakDistance = 1;
minPeakHeight = -inf;

for i = 1:2:length(varargin)
    if i+1 <= length(varargin)
        switch varargin{i}
            case 'MinPeakDistance'
                minPeakDistance = varargin{i+1};
            case 'MinPeakHeight'
                minPeakHeight = varargin{i+1};
        end
    end
end

% Make sure data is a column vector
data = data(:);
N = length(data);

% Find local maxima
% A point is a local maximum if it is larger than both neighbours
isPeak = false(N, 1);

for i = 2:N-1
    if data(i) > data(i-1) && data(i) > data(i+1)
        isPeak(i) = true;
    end
end

% Apply minimum-height filter
if ~isinf(minPeakHeight)
    isPeak = isPeak & (data >= minPeakHeight);
end

% Initial peak positions
locs = find(isPeak);
peaks = data(locs);

% Apply minimum-distance filter
if minPeakDistance > 1 && ~isempty(locs)
    % Sort peaks by height (descending)
    [peaks_sorted, sort_idx] = sort(peaks, 'descend');
    locs_sorted = locs(sort_idx);

    % Keep peaks that respect the minimum distance
    keep = true(length(locs), 1);

    for i = 1:length(locs_sorted)
        if keep(i)
            % Mark nearby lower peaks for removal
            for j = i+1:length(locs_sorted)
                if keep(j) && abs(locs_sorted(i) - locs_sorted(j)) < minPeakDistance
                    keep(j) = false;
                end
            end
        end
    end

    % Filter and sort again by position
    locs_sorted = locs_sorted(keep);
    peaks_sorted = peaks_sorted(keep);

    [locs, sort_idx] = sort(locs_sorted);
    peaks = peaks_sorted(sort_idx);
end

% Return column vectors
peaks = peaks(:);
locs = locs(:);

end
