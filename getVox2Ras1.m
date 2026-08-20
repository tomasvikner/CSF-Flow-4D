function v2r = getVox2Ras1(mri)
% Return a 1-based vox2ras matrix: world = v2r * [col; row; slice; 1].
% TAO-only helper.
if isfield(mri, 'vox2ras1') && ~isempty(mri.vox2ras1)
    v2r = mri.vox2ras1;
    return;
end
T = [1 0 0 -1; 0 1 0 -1; 0 0 1 -1; 0 0 0 1];
if isfield(mri, 'vox2ras0') && ~isempty(mri.vox2ras0)
    v2r = mri.vox2ras0 * T;
elseif isfield(mri, 'vox2ras') && ~isempty(mri.vox2ras)
    v2r = mri.vox2ras * T;
else
    error('getVox2Ras1:NoTransform', 'MRI struct has no vox2ras/vox2ras0/vox2ras1 field.');
end
end
