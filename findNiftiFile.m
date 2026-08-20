function fpath = findNiftiFile(folder, basename)
% Find a NIfTI file with the given basename, preferring a plain .nii
% file if one exists and only falling back to .nii.gz otherwise.
% TAO-only helper (used for CIMA's MAG/T2, and for the flat PHILIPS
% VLR/VAP/VSI/MAG/T2 layout).
patterns = {
    sprintf('%s.nii', basename), ...
    sprintf('%s.nii.gz', basename)
};

fpath = [];
for i = 1:numel(patterns)
    candidate = fullfile(folder, patterns{i});
    if isfile(candidate)
        fpath = candidate;
        return;
    end
end
end
