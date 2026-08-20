function [vlr_path, vap_path, vsi_path, mag_path, t2_path, ok, errMsg] = resolveTaoFolderPaths(basefolder)
% Shared CIMA/Philips folder-layout resolution. The user selects the
% velocity-*/ folder directly - it contains vx/vy/vz/MAG/T2 NIfTI files
% (.nii or .nii.gz) with no further subfolders.
ok = true;
errMsg = '';

vlr_path = findNiftiFile(basefolder, 'vx');
vap_path = findNiftiFile(basefolder, 'vy');
vsi_path = findNiftiFile(basefolder, 'vz');
mag_path = findNiftiFile(basefolder, 'MAG');
t2_path = findNiftiFile(basefolder, 'T2');

if isempty(vlr_path) || isempty(vap_path) || isempty(vsi_path)
    errMsg = sprintf(['Missing velocity files (vx/vy/vz.nii or .nii.gz) in: %s\n' ...
        'Select the folder that directly contains vx/vy/vz/MAG/T2 files.'], basefolder);
    ok = false;
end
end
