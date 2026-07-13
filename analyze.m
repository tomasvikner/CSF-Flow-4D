% Script: analyze.m
% Load CA.mat or SC.mat and plot results.
clear; clc; close all;

ROI = 'SC';     % 'CA' or 'SC'

script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir)
    script_dir = pwd;
end

if strcmp(ROI, 'CA')
    slices = {'AF-CAU.mat', 'AF-CAC.mat', 'AF-CAL.mat', 'CAU.mat', 'CAC.mat', 'CAL.mat'};
    in_file = fullfile(script_dir, 'CA.mat');
else
    slices = {'AF-SCU.mat', 'AF-SCC.mat', 'AF-SCL.mat', 'SCU.mat', 'SCC.mat', 'SCL.mat'};
    in_file = fullfile(script_dir, 'SC.mat');
end

load(in_file, 'subjects');

screen = get(0, 'ScreenSize');
fig_h = 0.95 * screen(4);
fig_w = fig_h;
fig_pos = [(screen(3) - fig_w) / 2, 0.02 * screen(4), fig_w, fig_h];

for s = 1:numel(subjects)
    if isempty(subjects{s})
        continue;
    end
    subj = subjects{s};
    subject_name = subj.('name');

    figure('Color', 'w', 'Position', fig_pos);
    ha = tight_subplot(4, 1, [0 0.08], [0.04 0.02], [0.06 0.02]);

    axes(ha(1)); hold on;
    axes(ha(2)); hold on;

    roi_pos = get(ha(4), 'Position');
    delete(ha(4));
    roi_w = roi_pos(3) / length(slices);

    for i = 1:length(slices)
        if isempty(subj.roi{i})
            continue;
        end
        r = subj.roi{i};
        name = subj.slice_names{i};

        axes(ha(1));
        plot(r.time, r.wf, 'LineWidth', 2, 'DisplayName', name);

        axes(ha(2));
        plot(r.time, r.cwf, 'LineWidth', 2, 'DisplayName', name);

        axes('Position', [roi_pos(1) + (i - 1) * roi_w, roi_pos(2), roi_w, roi_pos(4)]);
        imagesc(r.patch);
        hold on;
        visboundaries(r.bseg);
        axis image off;
        title(name);
    end

    axes(ha(1));
    title('Flow Waveforms');
    xlabel('Time (s)'); ylabel('Flow Rate (ml/s)');
    legend('Location', 'southwest'); grid on;

    axes(ha(2));
    title('Integrated Volume (cumtrapz)');
    xlabel('Time (s)'); ylabel('Volume (mL)');
    legend('Location', 'southwest'); grid on;

    axes(ha(3));
    bar(subj.sv_array, 'FaceColor', [0.2 0.6 0.8]);
    set(gca, 'XTick', 1:length(slices), 'XTickLabel', subj.slice_names);
    ylabel('Stroke Volume (mL)');
    title('Conservation');
    grid on;

    sgtitle(sprintf('%s (%s)', subject_name, ROI));
end
