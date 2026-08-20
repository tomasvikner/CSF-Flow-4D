function volOut = manualVox2RasResample(movMri, targMri)
% Fallback for resampleT2ToVelocityGrid: trilinear resample of
% movMri onto targMri's grid using each struct's vox2ras matrix.
% TAO-only helper.
volMoving = double(movMri.vol(:,:,:,1));
v2rMoving = getVox2Ras1(movMri);
v2rTarg   = getVox2Ras1(targMri);

volSize = size(targMri.vol(:,:,:,1));
nr = volSize(1); nc = volSize(2); ns = volSize(3);
[R, C, S] = ndgrid(1:nr, 1:nc, 1:ns);

targVox = [C(:)'; R(:)'; S(:)'; ones(1, numel(R), 'like', R)]; % [col; row; slice; 1], 1-based
worldRAS = v2rTarg * targVox;
movVox = v2rMoving \ worldRAS;

movCol = reshape(movVox(1,:), size(R));
movRow = reshape(movVox(2,:), size(R));
movSlc = reshape(movVox(3,:), size(R));

volOut = interp3(volMoving, movCol, movRow, movSlc, 'linear', 0);
end
