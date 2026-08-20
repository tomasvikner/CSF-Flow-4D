% Script: loadall.m
% Load all subjects and save to CA.mat or SC.mat.
clear; clc;

ROI = 'CA';     % 'CA' or 'SC'
nframes = 20;

LOCAL = true;

if LOCAL
    bd = 'AF2026';
else
    bd = '/Volumes/groups/CVMRIGroup/Users/zsy001/anti-FLAIR/quant/AF2026'; %#ok<*UNRCH>
end
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end

if strcmp(ROI, 'CA')
    slices = {'AF-CAU.mat', 'AF-CAC.mat', 'AF-CAL.mat', 'CAU.mat', 'CAC.mat', 'CAL.mat'};
    out_file = fullfile(script_dir, 'CA.mat');
else
    slices = {'AF-SCU.mat', 'AF-SCC.mat', 'AF-SCL.mat', 'SCU.mat', 'SCC.mat', 'SCL.mat'};
    out_file = fullfile(script_dir, 'SC.mat');
end

raw = readcell(fullfile(script_dir, 'heart_rates.csv'));
hr_names = strtrim(string(raw(2:end, 1)));
hr_vals = cell2mat(raw(2:end, 2));

d = dir(bd);
names = {d.name};
names = names([d.isdir]);
names = names(~ismember(names, {'.', '..'}));

subjects = cell(numel(names), 1);

for s = 1:numel(names)
    subject_name = names{s};
    if ~(strncmp(subject_name, 'wrap', 4) || strncmp(subject_name, 'wls', 3) || strncmp(subject_name, 'pdt', 3))
        continue;
    end

    hr_idx = find(hr_names == string(subject_name), 1);
    if isempty(hr_idx)
        heart_rate = 60; 
        disp('HR not read; setting to 60. ')
    else
        heart_rate = hr_vals(hr_idx);
    end
    dt = (60 / heart_rate) / nframes;

    if strcmp(ROI, 'CA')
        folder = fullfile(bd, subject_name, 'CA');
    else
        folder = fullfile(bd, subject_name);
    end
    if ~exist(folder, 'dir')
        fprintf('Skipping %s: folder not found.\n', subject_name);
        continue;
    end

    subj.name = subject_name;
    subj.heart_rate = heart_rate;
    subj.dt = dt;
    subj.slice_names = cell(length(slices), 1);
    subj.sv_array = zeros(length(slices), 1);
    subj.roi = cell(length(slices), 1);

    fprintf('\n========== %s (ROI = %s, HR = %d bpm) ==========\n', subject_name, ROI, heart_rate);

    for i = 1:length(slices)
        file_path = fullfile(folder, slices{i});
        if ~isfile(file_path)
            continue;
        end

        load(file_path, 'WF');
        subj.roi{i} = flowMetrics(WF, dt);
        subj.roi{i}.patch = WF.patch;
        subj.roi{i}.bseg = WF.bseg;
        [~, slice_name, ~] = fileparts(slices{i});
        subj.slice_names{i} = slice_name;
        subj.sv_array(i) = subj.roi{i}.sv;

        fprintf('%s: SV = %.4f mL, amplitude = %.4f ml/s\n', ...
            slice_name, subj.roi{i}.sv, subj.roi{i}.amplitude);
    end

    subjects{s} = subj;

end

save(out_file, 'subjects');
fprintf('\nSaved %d subjects to %s\n', numel(subjects), out_file);

function m = flowMetrics(WF, dt)
    wf = WF.flow(:);
    dwf = wf - mean(wf);
    cwf = cumtrapz(dwf) * dt;
    m.wf = wf;
    m.cwf = cwf;
    m.time = (0:numel(wf) - 1) * dt;
    m.sv = max(cwf) - min(cwf);
    m.amplitude = max(wf) - min(wf);
end
