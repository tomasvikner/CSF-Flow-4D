function volOut = resampleT2ToVelocityGrid(t2Mri, vlrPath, flipTZ)
% Resample an already-loaded T2 mri struct (from MRIread) onto the
% voxel grid of the velocity data. NOT registration - assumes T2
% and the velocity data already share the same physical/scanner
% coordinate system and just figures out, for every velocity-grid
% voxel, which T2 voxel sits at that same physical location using
% each file's own vox2ras header info. TAO-only helper.
%
% Primary method: FreeSurfer's own MRIvol2vol.m (header/vox2ras
% geometry only, no registration matrix - exactly "resample, no
% coreg"). Fallback: manual vox2ras-based trilinear resample.
% *** If no coreg/resampling of the CUBE is done before CSF_GUI is
%     used autoreg/manreg functions can be used (no bias-corr) ***

targMri = MRIread(vlrPath);
if ndims(targMri.vol) == 4
    if flipTZ
        targMri.vol = permute(targMri.vol, [1 2 4 3]);
        xyzt = size(targMri.vol);
        targMri.depth = xyzt(3);
        targMri.nframes = xyzt(4);
        targMri.volsize = xyzt(1:3);
    end
    targMri.vol = targMri.vol(:,:,:,1); % geometry only; single frame is enough
end

if exist('MRIvol2vol', 'file') == 2
    try
        out = MRIvol2vol(t2Mri, targMri);
        if isstruct(out) && isfield(out, 'vol')
            volOut = double(out.vol);
        else
            volOut = double(out);
        end
        return;
    catch ME
        disp(['MRIvol2vol failed (' ME.message '), falling back to manual vox2ras resample.']);
    end
else
    disp('MRIvol2vol.m not found on path; using manual vox2ras-based resample.');
end

volOut = manualVox2RasResample(t2Mri, targMri);
end
