function cc = bwconncomp_fast(BW)
%BWCONNCOMP_FAST Connected components (8-connectivity), no toolboxes needed.
%
% CC = BWCONNCOMP_FAST(BW) returns the same structure as bwconncomp(BW, 8)
% of the Image Processing Toolbox (fields Connectivity, ImageSize,
% NumObjects, PixelIdxList).
%
% Flood fill with a PREALLOCATED stack of linear indices of fixed size
% (nnz(BW)), never reallocated inside the loop. Growing the stack at every
% push makes the algorithm effectively O(n^2) for large masks (minutes to
% hours for masks of >1e6 pixels, such as a circular pupil in a 2048x2048
% image); this version is O(n).
%
% M. Ruiz-Lopez, 2026.

[rows, cols] = size(BW);
BW = logical(BW);

idxTrue = find(BW);
if isempty(idxTrue)
    cc.Connectivity = 8;
    cc.ImageSize = [rows, cols];
    cc.NumObjects = 0;
    cc.PixelIdxList = {};
    return;
end

labels = zeros(rows, cols, 'int32');
currentLabel = 0;
stack = zeros(numel(idxTrue), 1);   % fixed upper bound: each pixel enters at most once

dRow = [-1 -1 -1  0  0  1  1  1];
dCol = [-1  0  1 -1  1 -1  0  1];

for t = 1:numel(idxTrue)
    startIdx = idxTrue(t);
    if labels(startIdx) ~= 0
        continue;
    end
    currentLabel = currentLabel + 1;
    sp = 1;
    stack(sp) = startIdx;
    labels(startIdx) = currentLabel;

    while sp > 0
        idx = stack(sp);
        sp = sp - 1;

        c = floor((idx-1)/rows) + 1;
        r = idx - (c-1)*rows;

        for n = 1:8
            nr = r + dRow(n);
            nc = c + dCol(n);
            if nr >= 1 && nr <= rows && nc >= 1 && nc <= cols
                nIdx = nr + (nc-1)*rows;
                if BW(nIdx) && labels(nIdx) == 0
                    labels(nIdx) = currentLabel;
                    sp = sp + 1;
                    stack(sp) = nIdx;
                end
            end
        end
    end
end

cc.Connectivity = 8;
cc.ImageSize = [rows, cols];
cc.NumObjects = currentLabel;
cc.PixelIdxList = cell(1, currentLabel);
for i = 1:currentLabel
    cc.PixelIdxList{i} = find(labels == i);
end

end
