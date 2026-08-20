% 4D CSF flow analysis tool

% TODO: export all frames from current flow-proj with button press

function CSF_GUI_v2

% ----------------------------SETTINGS---------------------------------- %

% USER governs "Load GE" button only (TV/ZY BASEPATH/processed pipeline). 

% The "Load CIMA" and "Load Philips" buttons are independent of
% USER and always available - see the CIMA/PHILIPS settings block below.

RECONISORES = 0.5; % for calculating flow in extracThroughPlaneFlow_V3D (GE/TV/ZY only; CIMA/Philips hardcode 1.0 in their load functions)
USER = 'TV';
TV_OUT = 'TVOUT';

% USER = 'ZY';
% ZY_OUT = 'Z:\CVMRIGroup\Users\zsy001\anti-FLAIR\quant\AF2026';
% ZY_OUT = 'ZYOUT';

USER = '';

LOCALVELS = ''; % default (TV/ZY only)

if strcmp(USER, 'ZY')
    LOCAL = false;
    BASEPATH = 'Z:/CVMRIGroup/Users/txv016/WRAP2/niis/CURRENT/'; % Where all subj-folders are
    LOCALVELS = '';
    OUTFOLDER = ZY_OUT;
    addpath('Z:\CVMRIGroup\Users\zsy001\anti-FLAIR\quant\Freesurfer Tools')
elseif strcmp(USER, 'TV')
    LOCAL = false; % Note: LOCAL might fail with load mode full if not rsynced
    BASEPATH = '/Volumes/groups/CVMRIGroup/Users/txv016/WRAP2/niis/CURRENT/';
    LOCALVELS = '/Users/txv016/Documents/BRAINVELS'; % This is only used if LOCAL is true
    OUTFOLDER = TV_OUT;
    addpath('/Users/txv016/Documents/MATLAB/Freesurfer Tools') % TODO: better use niftiread
else
    OUTFOLDER = 'TEMP'; 
end

% ---- CIMA / Philips (T.G.) settings - independent of USER above,
% always available via the "Load CIMA" / "Load Philips" buttons ----
addpath('/Users/txv016/Documents/MATLAB/Freesurfer Tools') % MRIread/MRIwrite/MRIvol2vol - needed regardless of USER

% Resample T2 onto the velocity grid (header-based, no coregistration).
ResampleT2 = true;

% Rotate all loaded volumes in-plane (first two dims) by this many
% degrees right after loading - must be a multiple of 90. Tuned for
% CIMA; may need adjusting for PHILIPS data.
ROTATE4D = -90;
FLIPX = 1; FLIPY = 1; FLIPZ = -1;

AX21 = 'MAG'; % If not specified, 4D-MAG will be placed in ax(2,1)
% or 'T1', 'FST1', 'dist', 'VENTS'

% Upper display-intensity bound for the T2xVSTD panel (ax(2,3)) and its
% coronal view, as a multiple of the 99th-percentile clip:
% clim = [0, VSTDLIM * P99].
VSTDLIM = 1.0;

LOADDIR = LOCALVELS;

% *** FOR DEBUG ***
OUTFOLDER = 'TEMP';
% *** FOR DEBUG ***

% ---------------------------------------------------------------------- %

currentFrame = 1; % Track current frame
maxFrame = 20;
scatterHandles = [];

delete(findall(0, 'Type', 'figure', 'Name', '4D CSF Flow Viewer'));

ncols = 4;
originalFigPosition = [100 100 300*ncols 900]; % used by Reset GUI to restore window size/position
fig = uifigure('Name','4D CSF Flow Viewer','Position',originalFigPosition);
g = uigridlayout(fig,[3, ncols+1]);
g.RowHeight = {'1x','1x','1x'};
widths = repmat({sprintf('%gx', 1)}, 1, ncols);
g.ColumnWidth = [widths, {80}];
g.RowSpacing = 2.5;       % Space between rows
g.ColumnSpacing = 2.5;    % Space between columns
g.Padding = [2.5 2.5 2.5 2.5];  % Space around entire grid

ax = gobjects(3, ncols);
for i = 1:3
    for j = 1:ncols
        if i+j > 2
            ax(i,j) = uiaxes(g);
            ax(i,j).Layout.Row = i;
            ax(i,j).Layout.Column = j;
            colormap(ax(i,j), gray);
        end
    end
end

for i = 1:2
    for j = 1:ncols
        if i+j > 2
            ax(i,j).XTick = [];
            ax(i,j).YTick = [];
        end
    end
end

% T2-w (CUBE/Anti-FLAIR) toggle, positioned just left of ax(2,2)'s title
% rather than in the settings-button column. ax(2,2) is grid-managed, so
% force layout to resolve first and read its actual pixel Position
% (figure-relative) rather than hand-computing grid math.
drawnow;
ax22Pos = ax(2,2).Position; % [left bottom width height]
cubeBtnW = 110; cubeBtnH = 22;
LBX1 = 15; 
LBWIDTH = 125; 
LBX2 = LBX1 + LBWIDTH + 10;
cubeBtn = uibutton(fig, ...
    'Text', 'T2-w: CUBE', ...
    'Position', [ax22Pos(1) - cubeBtnW - 5, ax22Pos(2) + ax22Pos(4) - cubeBtnH, cubeBtnW, cubeBtnH], ...
    'Enable', 'off');
cubeBtn.ButtonPushedFcn = @(btn, evt) toggleCUBEAF();

% Right buttons X pos and height/width
RBX = 1120;
RBH = 30;
RBW = 55;
SEG_RBH = RBH - 5;      % seg dropdown height
SEG_DY  = 2*RBH - 15;    % vertical step between seg dropdowns (was 2*RBH)

LOADMODE = 'MASKED';
mvBtn = uibutton(fig, ...
    'Text', 'Load Mode: Masked', ...
    'Position', [LBX1, 775, LBWIDTH, 30]);
mvBtn.ButtonPushedFcn = @(btn, evt) toggleLOADMODE();

uibutton(fig, 'Text','Load GE', ...
    'Position',[LBX1 865 LBWIDTH 30], ...
    'Tooltip', 'Load TV/ZY preprocessed data (BASEPATH/subjname/processed pipeline)', ...
    'ButtonPushedFcn', @(btn,event) loadDataGE());

uibutton(fig, 'Text','Load CIMA', ...
    'Position',[LBX1 835 LBWIDTH 30], ...
    'Tooltip', 'Load T.G. CIMA data (select the velocity-*/ folder containing vx/vy/vz/MAG/T2.nii)', ...
    'ButtonPushedFcn', @(btn,event) loadDataCIMA());

uibutton(fig, 'Text','Load Philips', ...
    'Position',[LBX1 805 LBWIDTH 30], ...
    'Tooltip', 'Load T.G. Philips data (select the velocity-*/ folder containing vx/vy/vz/MAG/T2.nii)', ...
    'ButtonPushedFcn', @(btn,event) loadDataPhilips());

closeBtn = uibutton(fig, ...
    'Text', 'Close GUI', ...
    'Position', [LBX1, 745, LBWIDTH, 30], ...
    'ButtonPushedFcn', @(btn, evt) closeApp());

resetGuiBtn = uibutton(fig, ...
    'Text', 'Reset GUI', ...
    'Position', [LBX1, 715, LBWIDTH, 30], ...
    'Tooltip', 'Resize the GUI window back to its original size/position');
resetGuiBtn.ButtonPushedFcn = @(btn, evt) resetGuiSize();

exportAllBtn = uibutton(fig, ...
    'Text', 'ExportAll', ...
    'Position', [LBX1, 685, LBWIDTH, 30]);
exportAllBtn.ButtonPushedFcn = @(btn, evt) exportAllAxes();

s_slice = uislider(g,'Limits',[1 10],'MajorTicks',[],'Orientation','vertical');
s_slice.Layout.Row = 2;
s_slice.Layout.Column = ncols+1;

% Link slider callbacks to update function
s_slice.ValueChangedFcn = @(src, evt) updateDisplays();

% Keyboard arrow control
fig.WindowKeyPressFcn = @keyControl;

% Initiate segmentation buttons and set y-positions
y1 = 750;
y2 = y1 - SEG_DY;
y3 = y2 - SEG_DY;
y4 = y3 - SEG_DY;
y5 = y4 - SEG_DY;
y6 = y5 - SEG_DY;
szDropdown = uidropdown(fig, ...
    'Items', {'15', '25', '35', '45', '55', '65', '75', '85', '95', '105', '115', '125'}, ...
    'Value', '25', ...
    'Position', [RBX, y1, RBW, SEG_RBH], ...
    'Tooltip', 'Set Patch Width (voxels before interp.)');

thrDropdown = uidropdown(fig, ...
    'Items', {'10', '20', '30', '40', '50', '60', '70'}, ...
    'Value', '30', ... % edit to 30 % standard threshold
    'Position', [RBX, y2, RBW, SEG_RBH], ...
    'Tooltip', 'Set Local Threshold (%)');

cscDropdown = uidropdown(fig, ...
    'Items', {'10', '20', '30', '40', '50', '60', '70', '80', '90', '100'}, ...
    'Value', '80', ...
    'Position', [RBX, y3, RBW, SEG_RBH], ...
    'Tooltip', 'Set Velocity Range (%)');

clipDropdown = uidropdown(fig, ...
    'Items', {'Off', '90', '95', '99', '100'}, ...
    'Value', '99', ...
    'Position', [RBX, y4, RBW, SEG_RBH], ...
    'Tooltip', 'Clip seg patch at percentile before threshold (Off = no clip)');

dilateDropdown = uidropdown(fig, ...
    'Items', {'0', '1', '2', '3'}, ...
    'Value', '0', ...
    'Position', [RBX, y5, RBW, SEG_RBH], ...
    'Tooltip', 'Segmentation mask dilation radius (0 = off)');

% Horizontal edge mask: zeroes out N voxels from the left/right edges of
% the flow plane (multiplied into the current SegVol before thresholding),
% so voxels near the plane's left/right edges are excluded from
% segmentation. Available to all users.
edgeMaskDropdown = uidropdown(fig, ...
    'Items', {'0', '5', '10', '15', '20', '25', '30'}, ...
    'Value', '0', ...
    'Position', [RBX, y6, RBW, SEG_RBH], ...
    'Tooltip', 'Mask N voxels from left/right edges of flow plane (0 = off)');

% Add labels for the dropdowns
szLabel = uilabel(fig, ...
    'Position', [RBX, y1+SEG_RBH, 55, 20], ...
    'Text', 'SegWidth');

thrLabel = uilabel(fig, ...
    'Position', [RBX, y2+SEG_RBH, 55, 20], ...
    'Text', 'Threshold');

cscLabel = uilabel(fig, ...
    'Position', [RBX, y3+SEG_RBH, 55, 20], ...
    'Text', 'VelScale');

clipLabel = uilabel(fig, ...
    'Position', [RBX, y4+SEG_RBH, 55, 20], ...
    'Text', 'ClipVal');

dilateLabel = uilabel(fig, ...
    'Position', [RBX, y5+SEG_RBH, 55, 20], ...
    'Text', 'Dilate');

edgeMaskLabel = uilabel(fig, ...
    'Position', [RBX, y6+SEG_RBH, 55, 20], ...
    'Text', 'EdgeMask');

thrDropdown.ValueChangedFcn = @(src, evt) updateFlowPlane();
szDropdown.ValueChangedFcn = @(src, evt) onPatchOrThreshChange();
thrDropdown.ValueChangedFcn = @(src, evt) onPatchOrThreshChange();
cscDropdown.ValueChangedFcn = @(src, evt) togglePlay();
clipDropdown.ValueChangedFcn = @(src, evt) onPatchOrThreshChange();
dilateDropdown.ValueChangedFcn = @(src, evt) onPatchOrThreshChange();
edgeMaskDropdown.ValueChangedFcn = @(src, evt) onPatchOrThreshChange();

% Create dropdown and position it over ax(1,4)
toggle = uidropdown(fig, ...
    'Items', {'proj', 'vx', 'vy', 'vz'}, ...
    'Value', 'proj', ...
    'Position', [830, 865, RBW, RBH]);

% Play/Loop button
playBtn = uibutton(fig, ...
    'Text', 'Loop', ...
    'Position', [830, 835, 55, 30]);
playBtn.ButtonPushedFcn = @(btn, evt) togglePlay();

exportBtn = uibutton(fig, ...
    'Text', 'Export', ...
    'Position', [830, 805, 55, 30]);
exportBtn.ButtonPushedFcn = @(btn, evt) exportProj();

manuRoiBtn = uibutton(fig, ...
    'Text', 'ROI', ...
    'Position', [830, 775, 55, 30]);
manuRoiBtn.ButtonPushedFcn = @(btn, evt) runManuROI();

SLICE_BTN_Y = 300;
sliceMinusBtn = uibutton(fig, ...
    'Text', '-', ...
    'Position', [RBX, SLICE_BTN_Y, 35, 30], ...
    'Tooltip', 'Previous slice');
sliceMinusBtn.ButtonPushedFcn = @(btn, evt) stepSlice(-1);

slicePlusBtn = uibutton(fig, ...
    'Text', '+', ...
    'Position', [RBX + 40, SLICE_BTN_Y, 35, 30], ...
    'Tooltip', 'Next slice');
slicePlusBtn.ButtonPushedFcn = @(btn, evt) stepSlice(1);

savedBtn = uibutton(fig, ... % show saved
    'Text', 'Show Saved', ...
    'Position', [RBX, 235, 75, 30]);
savedBtn.ButtonPushedFcn = @(btn, evt) toggleSaved();

printDelayBtn = uibutton(fig, ... % print delay
    'Text', 'Print Delay', ...
    'Position', [RBX, 205, 75, 30]);
printDelayBtn.ButtonPushedFcn = @(btn, evt) printDelay();

direction = []; % PCA-Full, manual, and PCA-NoLR
direction.pca = [];
direction.man = [0, 0, 1]; %
direction.nolr = [0, 0, 1]; %
rotation = [0, 0, 1]; % [x, y, z]
DIRMODE = 'nolr'; % standard: PCA-NoLR
dirBtn = uibutton(fig, ...
    'Text', 'ArrowDir: PCA-NoLR', ...
    'Position', [LBX1, 655, LBWIDTH, 30]);
dirBtn.ButtonPushedFcn = @(btn, evt) toggleDIRMODE();

WFSHOWMODE = 'FLOW';
wfsBtn = uibutton(fig, ...
    'Text', 'WF-Vis: Flow only', ...
    'Position', [LBX1, 625, LBWIDTH, 30]);
wfsBtn.ButtonPushedFcn = @(btn, evt) toggleWFSHOWMODE();

SHAPEMODE = 'ANY'; % ANY has no effect
shapeBtn = uibutton(fig, ...
    'Text', 'Shape: Any', ...
    'Position', [LBX2, 865, LBWIDTH, 30]);
shapeBtn.ButtonPushedFcn = @(btn, evt) toggleSHAPEMODE();

LOCALCSMODE = 'FULL';
localCsBtn = uibutton(fig, ...
    'Text', 'Local CS: Full', ...
    'Position', [LBX2, 835, LBWIDTH, 30]);
localCsBtn.ButtonPushedFcn = @(btn, evt) toggleLOCALCSMODE();

SEGMODE = 'VxVSTD';
segBtn = uibutton(fig, ...
    'Text', 'SegVol: T2xVSTD', ...
    'Position', [LBX2, 805, LBWIDTH, 30]);
segBtn.ButtonPushedFcn = @(btn, evt) toggleSEGMODE();

CUBEMODE = 'CUBE';
% T2-w (CUBE/Anti-FLAIR) toggle is positioned over the plot area, just
% left of ax(2,2)'s title, rather than in this button column - see
% cubeBtn creation below (after ax(2,2) is created), which uses pixel
% coordinates approximating ax(2,2)'s position in the grid (calibrated
% for the default 1200x900 window size).

autoReg3DBtn = uibutton(fig, ...
    'Text', 'AutoReg-3D', ...
    'Position', [LBX2, 775, LBWIDTH, 30]);
autoReg3DBtn.ButtonPushedFcn = @(btn, evt) runAutoReg3D();

manuRegBtn = uibutton(fig, ...
    'Text', 'ManuReg-3D', ...
    'Position', [LBX2, 745, LBWIDTH, 30]);
manuRegBtn.ButtonPushedFcn = @(btn, evt) runManuReg3D();

restoreT2wBtn = uibutton(fig, ...
    'Text', 'Restore T2-w', ...
    'Position', [LBX2, 715, LBWIDTH, 30]);
restoreT2wBtn.ButtonPushedFcn = @(btn, evt) restoreT2w();

showVolBtn = uibutton(fig, ...
    'Text', 'Show Volumes', ...
    'Position', [LBX2, 685, LBWIDTH, 30]);
showVolBtn.ButtonPushedFcn = @(btn, evt) showOverlay2D();

% X rotation
yrpos = 845;
hrotbox = 25;
wrotbox = 55;
xRotBox = uieditfield(fig,'numeric', ...
    'Limits', [-180 180], ...
    'Value', rotation(1), ...
    'Position', [RBX, yrpos, wrotbox, hrotbox], ...
    'ValueChangedFcn', @(src, evt) setRotation(1, src.Value)); %#ok<*NASGU>

% Y rotation
yRotBox = uieditfield(fig,'numeric', ...
    'Limits', [-180 180], ...
    'Value', rotation(2), ...
    'Position', [RBX, yrpos-hrotbox, wrotbox, hrotbox], ...
    'ValueChangedFcn', @(src, evt) setRotation(2, src.Value));

% Z rotation
zRotBox = uieditfield(fig,'numeric', ...
    'Limits', [-180 180], ...
    'Value', rotation(3), ...
    'Position', [RBX, yrpos-2*hrotbox, wrotbox, hrotbox], ...
    'ValueChangedFcn', @(src, evt) setRotation(3, src.Value));

rotLabel = uilabel(fig, ...
    'Position', [RBX, yrpos+hrotbox, wrotbox, hrotbox], ...
    'Text', 'Set X/Y/Z');

% Create button panel for saving waveforms (row 3, col 4)
btnPanel = uipanel(g);
btnPanel.Layout.Row = 3;
btnPanel.Layout.Column = 4;

% For AF
btnGrid = uigridlayout(btnPanel, [6,1]);
btnGrid.RowHeight = repmat({'1x'}, 1, 6);
btnGrid.ColumnWidth = {'1x'};
btnNames = {'3rd Vent', 'U. Aqueduct', 'L. Aqueduct', '4th Vent', 'C2 Spinal Canal', 'C3 Spinal Canal'};
fileNames = {'V3.mat', 'CAU.mat', 'CAL.mat', 'V4.mat', 'SCC2.mat', 'SCC3.mat'};

btnHandles = gobjects(length(btnNames), 1);
for k = 1:length(btnNames)
    btnHandles(k) = uibutton(btnGrid, 'Text', btnNames{k}, ...
        'ButtonPushedFcn', @(btn,event) saveWaveforms(fileNames{k}));
end

function onPatchOrThreshChange()
    updateDisplays();
    updateFlowPlane();
    if ~isempty(clickedX) && ~isempty(clickedY)
        updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
    end
end

function keyControl(~, event)
    step = 1;
    switch event.Key
        case 'rightarrow'  % Scroll forward through slices
            stepSlice(step);
        case 'leftarrow'  % Scroll backward through slices
            stepSlice(-step);
    end
end

function stepSlice(delta)
    newVal = s_slice.Value + delta;
    newVal = max(s_slice.Limits(1), min(s_slice.Limits(2), newVal));
    if newVal ~= s_slice.Value
        s_slice.Value = newVal;
        updateDisplays();
    end
end

% Define cleanup function
function closeApp(~, ~)
    try
        % Stop and delete timer if active
        if ~isempty(playTimer) && isvalid(playTimer)
            stop(playTimer);
            delete(playTimer);
        end

        % Remove listeners safely
        delete(findall(0, 'Type', 'listener'));

        % Delete figure
        if isvalid(fig)
            delete(fig);
        end

        % Force garbage collection
        drawnow;
        pause(0.05);
        clearvars -except LOCAL group users user wrap2 BASEPATH
        fprintf('GUI closed and memory cleared.\n');
    catch ME
        warning('Error during GUI close: %s', ME.message);
    end
end

% Resize the GUI window back to its original size/position (does not
% touch any loaded data or settings - purely a window-geometry reset).
function resetGuiSize(~, ~)
    if isvalid(fig)
        fig.Position = originalFigPosition;
    end
end

data = struct();

isPlaying = false;
playTimer = [];

marker = [];
flowArrow = [];

clickedX = [];
clickedY = [];

subjectFolder = ''; % To store folder path from loadData
savefolder = '';
WF = [];

clickableAxes = [];

subjname = [];

    function t = anatTitle()
        if strcmp(CUBEMODE, 'AF')
            t = 'Anti-FLAIR';
        else
            t = 'T2 CUBE';
        end
    end

    function t = anatTitleWithShift()
        t = anatTitle();
        if isempty(fieldnames(data)) || ~isfield(data, 'shift')
            return;
        end
        if strcmp(CUBEMODE, 'AF') && isfield(data, 'hasAF') && data.hasAF
            sh = data.shift.AF;
        else
            sh = data.shift.T2CUBE;
        end
        t = sprintf('%s %s', t, formatRegShift(sh));
    end

    function t = vstdTitle()
        if strcmp(CUBEMODE, 'AF')
            t = 'AFxVSTD';
        else
            t = 'T2xVSTD';
        end
    end

    function f = segVolField()
        % Field in `data` used for through-plane segmentation thresholding
        % (see extractThroughPlaneFlow_V3D.m, which indexes data.(f)).
        switch SEGMODE
            case 'ANAT'
                f = 'CUBE';        % T2 (or Anti-FLAIR, via CUBEMODE) only
            case 'VSTD'
                f = 'vstd';        % VSTD only (no T2 involved)
            case 'VSTDMAG'
                f = 'VSTDoverMAG'; % VSTD ./ clip(MAG)
            otherwise
                f = 'VxVSTD';      % T2 x VSTD (or AF x VSTD)
        end
    end

    function segLabel = segVolLabel()
        switch SEGMODE
            case 'ANAT'
                segLabel = anatTitle();
            case 'VSTD'
                segLabel = 'VSTD';
            case 'VSTDMAG'
                segLabel = 'VSTD/MAG';
            otherwise
                segLabel = vstdTitle();
        end
    end

    function updateSegBtnText()
        segBtn.Text = ['SegVol: ' segVolLabel()];
    end

    function refreshVolMaps()
        if ~isfield(data, 'T2CUBE')
            return
        end
        data.T2xVSTD = data.vstd .* data.T2CUBE;
        if isfield(data, 'hasAF') && data.hasAF
            data.AFxVSTD = data.vstd .* data.AF;
        end
        if strcmp(CUBEMODE, 'AF') && isfield(data, 'hasAF') && data.hasAF
            data.CUBE = data.AF;
            data.VxVSTD = data.AFxVSTD;
        else
            CUBEMODE = 'CUBE';
            data.CUBE = data.T2CUBE;
            data.VxVSTD = data.T2xVSTD;
        end

        % VSTD/MAG segmentation option - available to all users whenever
        % MAG is loaded (falls back to plain VSTD if MAG isn't available).
        hasMagLoaded = isfield(data, 'mag') && ~isempty(data.mag) && any(data.mag(:) ~= 0);
        if hasMagLoaded
            data.VSTDoverMAG = computeVstdOverMag(data.vstd, data.mag, true);
        else
            data.VSTDoverMAG = computeVstdOverMag(data.vstd, [], false);
        end
    end

    function vout = computeVstdOverMag(vstdVol, magVol, hasMag)
        % VSTD ./ MAG, with MAG clipped to a robust percentile range first
        % so dividing by near-zero (background) or extreme outlier MAG
        % voxels doesn't blow up the result. Falls back to plain VSTD if
        % MAG isn't available.
        if ~hasMag || isempty(magVol) || ~any(magVol(:) > 0)
            vout = vstdVol;
            return;
        end
        posVals = magVol(magVol > 0);
        loClip = prctile(posVals, 2);
        hiClip = prctile(magVol(:), 98);
        if ~isfinite(loClip) || loClip <= 0
            loClip = min(posVals);
        end
        if ~isfinite(hiClip) || hiClip <= loClip
            hiClip = max(magVol(:));
        end
        magClipped = min(max(magVol, loClip), hiClip);
        vout = vstdVol ./ magClipped;
    end

    function updateCubeBtnState()
        if isfield(data, 'hasAF') && data.hasAF
            cubeBtn.Enable = 'on';
            if strcmp(CUBEMODE, 'AF')
                cubeBtn.Text = 'T2-w: Anti-FLAIR';
            else
                cubeBtn.Text = 'T2-w: CUBE';
            end
        else
            cubeBtn.Enable = 'off';
            CUBEMODE = 'CUBE';
            cubeBtn.Text = 'T2-w: CUBE';
        end
    end

    function tf = velocitiesLoaded()
        tf = isfield(data, 'hasVel') && data.hasVel;
    end

    function runAutoReg3D()
        if isempty(fieldnames(data))
            uialert(fig, 'Load data first.', 'AutoReg-3D');
            return;
        end

        slice = round(s_slice.Value);

        if isfield(data, 'hasAF') && data.hasAF
            data = coregSegmodeToMag3D(fig, data, ax(2,1), ax(2,2), slice, 'AF', 'T2CUBE');
            refreshVolMaps();
        end

        % Register T2 to MAG - falls back to VSTD as the target if MAG
        % wasn't successfully loaded (e.g. some TAO datasets).
        if isfield(data, 'hasMag') && ~data.hasMag && isfield(data, 'vstd')
            regTarget = 'vstd';
        else
            regTarget = 'mag';
        end
        data = coregSegmodeToMag3D(fig, data, ax(2,1), ax(2,2), slice, 'T2CUBE', regTarget);
        refreshVolMaps();
        updateDisplays();
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, slice);
        end
    end

    function movingField = anatMovingField()
        if strcmp(CUBEMODE, 'AF') && isfield(data, 'hasAF') && data.hasAF
            movingField = 'AF';
        else
            movingField = 'T2CUBE';
        end
    end

    function runManuReg3D()
        if isempty(fieldnames(data))
            uialert(fig, 'Load data first.', 'ManuReg-3D');
            return;
        end

        movingField = anatMovingField();
        slice = round(s_slice.Value);
        center = [];
        if ~isempty(clickedX) && ~isempty(clickedY)
            center = [clickedX, clickedY, slice];
        end
        patch_width = str2double(szDropdown.Value);
        data = ManuReg3D(fig, data, ax(2,1), slice, movingField, segVolField(), ...
            center, direction, DIRMODE, patch_width);
        refreshVolMaps();
        updateCubeBtnState();
        updateSegBtnText();
        updateDisplays();
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, slice);
        end
    end

    function runManuROI()
        if isempty(fieldnames(data))
            uialert(fig, 'Load data first.', 'ROI');
            return;
        end
        if isempty(clickedX) || isempty(clickedY)
            uialert(fig, 'Click a point on the image first.', 'ROI');
            return;
        end

        x = clickedX;
        y = clickedY;
        z = round(s_slice.Value);

        patch_width = str2double(szDropdown.Value);
        local_thresh = str2double(thrDropdown.Value);
        if strcmpi(clipDropdown.Value, 'Off')
            clip_on = false;
            clip_val = 99;
        else
            clip_on = true;
            clip_val = str2double(clipDropdown.Value);
        end
        dilate_val = str2double(dilateDropdown.Value);
        edge_mask_val = str2double(edgeMaskDropdown.Value);

        [~, ~, patch_interp, ~, ~, ~] = extractThroughPlaneFlow_V3D( ...
            data, [x, y, z], direction, patch_width, segVolField(), local_thresh, ...
            DIRMODE, SHAPEMODE, clip_on, clip_val, dilate_val, [], LOCALCSMODE, edge_mask_val);

        bsegManual = ManuSegROI(patch_interp);
        if isempty(bsegManual) || ~any(bsegManual(:))
            return;
        end

        updateWaveformsFromCoords(x, y, z, bsegManual);
    end

    function restoreT2w()
        if isempty(fieldnames(data))
            uialert(fig, 'Load data first.', 'Restore T2-w');
            return;
        end
        if ~isfield(data, 'noreg') || ~isfield(data.noreg, 'T2')
            uialert(fig, 'No original T2-w volumes stored.', 'Restore T2-w');
            return;
        end

        data.T2CUBE = data.noreg.T2 + 0;
        if isfield(data, 'hasAF') && data.hasAF && isfield(data.noreg, 'AF')
            data.AF = data.noreg.AF + 0;
        end
        data = resetRegShifts(data);
        refreshVolMaps();
        updateCubeBtnState();
        updateSegBtnText();
        updateDisplays();
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
        end
        disp('Restored T2CUBE and AF from data.noreg');
    end

% *** LOAD DATA ***
    function loadDataGE()
        % Load TV/ZY preprocessed data from BASEPATH/subjname/processed
        % (unchanged behavior from the previous single loadData() GE branch).
        basefolder = uigetdir();
        if basefolder == 0, return; end

        subjectFolder = basefolder;
        [~, subjname] = fileparts(subjectFolder);
        fig.Name = ['4D CSF Flow Viewer | ' subjname];
        disp(['Loading ' subjname ' (GE)']);

        SEGMODE = 'VxVSTD'; % reset to standard segmentation volume on every load
        CUBEMODE = 'CUBE';

        % uigetdir() is only used to pick the subject name; actual data
        % lives under BASEPATH/subjname/processed (already exists on the
        % server for GE data).
        subjectFolder = fullfile(BASEPATH, subjname, 'processed');
        savefolder = fullfile(subjectFolder, OUTFOLDER);
        ensureSaveFolder(subjectFolder, savefolder);

        %% ---- load preprocessed .mat/BASEPATH pipeline data ----
        disp('---Loading structural MRIs.---')
        magfile = fullfile(subjectFolder, 'MAG.nii');
        cubefile = fullfile(subjectFolder, 'cr2mag', 'r4dT2.nii');
        antiflairfile = fullfile(subjectFolder, 'cr2mag', 'r4dAF.nii');
        dmatfile = fullfile(subjectFolder, 'matproc', 'D.mat');

        data.mag = readNiiVol(magfile);
        disp('Loaded 4D-Mag (MAG.nii)');
        data.T2CUBE = readNiiVol(cubefile);
        disp('Loaded T2-CUBE (r4dT2.nii)');
        data.mag = imrotate(data.mag, -90);
        data.T2CUBE = imrotate(data.T2CUBE, -90);

        data.hasAF = false;
        if ~isempty(findNiiPath(antiflairfile))
            try
                data.AF = readNiiVol(antiflairfile);
                data.AF = imrotate(data.AF, -90);
                data.hasAF = true;
                disp('Loaded anti-FLAIR (r4dAF.nii)');
            catch ME
                disp(['anti-FLAIR load failed: ' ME.message]);
            end
        else
            disp('No anti-FLAIR found (r4dAF.nii)');
        end

        data.noreg.T2 = data.T2CUBE + 0;
        if data.hasAF
            data.noreg.AF = data.AF + 0;
        end

        disp('---Loading velocities.---')
        if ~strcmp(LOADMODE, 'NONE')
            if LOCAL
                fvelsfolder = fullfile(LOCALVELS, subjname, 'fullvels');
                rvelsfolder = fullfile(LOCALVELS, subjname, 'brainvels'); % PRE MASKED TO REDUCE LOADING SIZE
                disp('Loading from LOCAL brainvels folder')
            else
                fvelsfolder = fullfile(subjectFolder, 'fullvels');
                rvelsfolder = fullfile(subjectFolder, 'brainvels'); % PRE MASKED TO REDUCE LOADING SIZE
                disp('Loading from REMOTE brainvels folder')
            end
        end

        if strcmp(LOADMODE, 'MASKED')
            load([rvelsfolder, '/rx.mat'], 'rx');
            disp('rx velocity loaded')
            load([rvelsfolder, '/ry.mat'], 'ry');
            disp('ry velocity loaded')
            load([rvelsfolder, '/rz.mat'], 'rz');
            disp('rz velocity loaded')
            load([rvelsfolder, '/roi.mat'], 'roi');
            data.vx = rx;
            data.vy = ry;
            data.vz = rz;
            data.roi = roi;
            data.hasVel = true;
        elseif strcmp(LOADMODE, 'FULL') % Note these are still same format as masked velocities atm, just a mask of ones
            load([fvelsfolder, '/rx.mat'], 'rx');
            disp('rx velocity loaded')
            load([fvelsfolder, '/ry.mat'], 'ry');
            disp('ry velocity loaded')
            load([fvelsfolder, '/rz.mat'], 'rz');
            disp('rz velocity loaded')
            data.vx = rx;
            data.vy = ry;
            data.vz = rz;
            data.roi = ones(size(data.mag));
            data.hasVel = true;
        else
            disp('Load mode NONE: skipping velocity load');
            data.hasVel = false;
        end

        % TEMP: adding T1-w and FS seg instead of distance for CA definition?
        aafile = fullfile(subjectFolder, 'FSproc', 'aa_nn4d.nii.gz');
        t1file = fullfile(subjectFolder, 'FSproc', 'T1_nn4d.nii.gz');
        if strcmp(LOADMODE, 'NONE') % No need to load T1-w and FS output
            aafile = ''; t1file = '';
        end
        try
            if ~isempty(t1file) && ~isempty(findNiiPath(t1file))
                data.T1 = readNiiVol(t1file);
                data.T1 = imrotate(data.T1, -90);
            else
                data.T1 = zeros(size(data.mag));
            end
            if ~isempty(aafile) && ~isempty(findNiiPath(aafile))
                data.aa = readNiiVol(aafile);
                data.aa = imrotate(data.aa, -90);
            else
                data.aa = zeros(size(data.mag));
            end
        catch ME
            disp(['T1/FS load failed: ' ME.message]);
            data.T1 = zeros(size(data.mag));
            data.aa = zeros(size(data.mag));
        end

        % If exists, load CSF geodesic distance (might need flip/rotation)
        try
            load(dmatfile, 'D')
            data.dist = D;
        catch
            data.dist = zeros(size(data.mag));
        end

        % Global ROI and within-ROI velocities
        if data.hasVel
            data.groi = data.roi > 0;
            data.ginds = find(data.groi(:));
            data.imap = zeros(size(data.groi));
            data.imap(data.ginds) = 1:numel(data.ginds);
            data.imap = flip(data.imap, 2);
        else
            direction.pca = [0; 0; 1];
            direction.man = [0; 0; 1];
            direction.nolr = [0; 0; 1];
            DIRMODE = 'man';
            dirBtn.Text = 'ArrowDir: Manual';
        end

        vstdfile = fullfile(subjectFolder, 'VSTD.nii.gz');
        if isempty(findNiiPath(vstdfile))
            uialert(fig, ['VSTD not found in ' subjectFolder], 'Load error');
            return;
        end
        VSTD = readNiiVol(vstdfile);
        % data.vstd = imrotate(VSTD, -90);
        data.vstd = flip(VSTD, 2); % Why does

        data = initRegShifts(data);
        data.RECONISORES = RECONISORES;

        finishLoadData();
    end

    function loadDataCIMA()
        % Load T.G. CIMA data: user selects the velocity-*/ folder
        % directly - it contains vx/vy/vz/MAG/T2 NIfTI files with no
        % further subfolders.
        basefolder = uigetdir();
        if basefolder == 0, return; end

        [~, subjname] = fileparts(basefolder);
        fig.Name = ['4D CSF Flow Viewer | ' subjname];
        disp(['Loading ' subjname ' (CIMA)']);

        SEGMODE = 'VxVSTD';
        CUBEMODE = 'CUBE';

        % Unlike GE, CIMA data has no pre-existing 'processed' folder -
        % create it (mirroring the GE layout) so results can be saved
        % under basefolder/processed/OUTFOLDER.
        subjectFolder = fullfile(basefolder, 'processed');
        if ~isfolder(subjectFolder)
            mkdir(subjectFolder);
            disp(['Created processed folder: ' subjectFolder])
        end
        savefolder = fullfile(subjectFolder, OUTFOLDER);
        ensureSaveFolder(subjectFolder, savefolder);

        data.hasAF = false; % No anti-FLAIR for T.G. data

        [vlr_path, vap_path, vsi_path, mag_path, t2_path, ok, errMsg] = resolveFolderPaths(basefolder);
        if ~ok
            uialert(fig, errMsg, 'Load error');
            return;
        end

        % T.G. CIMA velocity data is XYTZ not XYZT.
        FLIPTZ = true;
        ok = loadTaoVolumes(vlr_path, vap_path, vsi_path, mag_path, t2_path, FLIPTZ);
        if ~ok, return; end

        data = initRegShifts(data);
        data.RECONISORES = 1.0; % NOTE: this needs to be handled better 

        finishLoadData();
    end

    function loadDataPhilips()
        % Load T.G. PHILIPS data: same layout as CIMA - user selects
        % the velocity-*/ folder directly, which contains vx/vy/vz/MAG/T2
        % NIfTI files with no further subfolders.
        basefolder = uigetdir();
        if basefolder == 0, return; end

        [~, subjname] = fileparts(basefolder);
        fig.Name = ['4D CSF Flow Viewer | ' subjname];
        disp(['Loading ' subjname ' (Philips)']);

        SEGMODE = 'VxVSTD';
        CUBEMODE = 'CUBE';

        % Unlike GE, PHILIPS data has no pre-existing 'processed' folder -
        % create it (mirroring the GE layout) so results can be saved
        % under basefolder/processed/OUTFOLDER.
        subjectFolder = fullfile(basefolder, 'processed');
        if ~isfolder(subjectFolder)
            mkdir(subjectFolder);
            disp(['Created processed folder: ' subjectFolder])
        end
        savefolder = fullfile(subjectFolder, OUTFOLDER);
        ensureSaveFolder(subjectFolder, savefolder);

        data.hasAF = false; % No anti-FLAIR for T.G. data

        [vlr_path, vap_path, vsi_path, mag_path, t2_path, ok, errMsg] = resolveFolderPaths(basefolder);
        if ~ok
            uialert(fig, errMsg, 'Load error');
            return;
        end

        % PHILIPS may not need the XYTZ->XYZT flip that CIMA needs (untested).
        FLIPTZ = false;
        ok = loadTaoVolumes(vlr_path, vap_path, vsi_path, mag_path, t2_path, FLIPTZ);
        if ~ok, return; end

        data = initRegShifts(data);
        data.RECONISORES = 1.0; % NOTE: this needs to be handled better 

        finishLoadData();
    end

    function ok = loadTaoVolumes(vlr_path, vap_path, vsi_path, mag_path, t2_path, flipTZ)
        % Shared T.G. (CIMA/Philips) NIfTI loading: velocities, MAG,
        % VSTD (always computed, not cached to disk), ROI/imap
        % linearization, and T2 - identical for both data layouts once
        % the file paths are resolved by the caller.
        ok = true;

        disp('---Loading velocities.---')
        vx4d = double(MRIread(vlr_path).vol) * FLIPX; disp('VLR (vx) loaded');
        vy4d = double(MRIread(vap_path).vol) * FLIPY; disp('VAP (vy) loaded');
        vz4d = double(MRIread(vsi_path).vol) * FLIPZ; disp('VSI (vz) loaded');

        % T.G. velocity data (CIMA at least) is XYTZ not XYZT
        if flipTZ
            vx4d = permute(vx4d, [1 2 4 3]);
            vy4d = permute(vy4d, [1 2 4 3]);
            vz4d = permute(vz4d, [1 2 4 3]);
        end

        if ROTATE4D ~= 0
            disp(['Rotating velocities by ' num2str(ROTATE4D) ' degrees...'])
            vx4d = rot90(vx4d, ROTATE4D/90);
            vy4d = rot90(vy4d, ROTATE4D/90);
            vz4d = rot90(vz4d, ROTATE4D/90);
        end

        [nx, ny, nz, nt] = size(vx4d); %#ok<ASGLU>
        data.hasVel = true;

        % maxFrame must match the actual number of cardiac phases in
        % this data (T.G. data may have a different count than the
        % 20 hardcoded above).
        maxFrame = nt;
        disp(['maxFrame set to ' num2str(nt) ' (from velocity 4th dimension)']);

        % --- MAG: 4D flow magnitude, on the same grid as the velocities
        %     (same acquisition, so no resampling needed - unlike T2). ---
        if isfile(mag_path)
            magVol = double(MRIread(mag_path).vol);
            if ndims(magVol) == 4
                if flipTZ
                    magVol = permute(magVol, [1 2 4 3]);
                end
                magVol = magVol(:,:,:,1); % magnitude is typically time-averaged/single-frame
            end
            if ROTATE4D ~= 0
                magVol = rot90(magVol, ROTATE4D/90);
            end
            if isequal(size(magVol), [nx ny nz])
                data.mag = magVol;
                data.hasMag = true;
                disp('Loaded 4D flow magnitude (MAG)');
            else
                warning(['MAG dims ' mat2str(size(magVol)) ' do not match velocity dims ' ...
                    mat2str([nx ny nz]) '; ignoring MAG.']);
                data.mag = zeros(nx, ny, nz);
                data.hasMag = false;
            end
        else
            disp('MAG not found; AutoReg-3D target and ax(2,1) will fall back to VSTD.');
            data.mag = zeros(nx, ny, nz);
            data.hasMag = false;
        end

        % --- VSTD: always computed fresh (no disk cache for CIMA/Philips -
        %     unlike loadDataGE, which loads a precomputed VSTD.nii.gz). ---
        disp('Computing VSTD (voxelwise velocity-magnitude std across frames)...')
        vmag = sqrt(vx4d.^2 + vy4d.^2 + vz4d.^2);
        data.vstd = std(vmag, 0, 4);
        clear vmag

        % --- ROI = nonzero-variance voxels; linearize vx/vy/vz.
        %     NOTE: unlike loadDataGE, imap is NOT flipped along dim 2
        %     here. That flip compensates for a mismatch between roi.mat
        %     and rx/ry/rz.mat specific to the TV/ZY preprocessing
        %     pipeline; TAO's roi/vstd and vx/vy/vz are all derived
        %     directly from the same raw arrays with no such mismatch, so
        %     flipping would misalign clicks. ---
        data.roi = data.vstd > 0;
        data.groi = data.roi > 0;
        data.ginds = find(data.groi(:));
        data.imap = zeros(size(data.groi));
        data.imap(data.ginds) = 1:numel(data.ginds);
        disp(sprintf('ROI (VSTD>0): %d / %d voxels (%.1f%%)', ...
            nnz(data.roi), numel(data.roi), 100*nnz(data.roi)/numel(data.roi)));

        vx_lin = reshape(vx4d, nx*ny*nz, nt); clear vx4d
        vy_lin = reshape(vy4d, nx*ny*nz, nt); clear vy4d
        vz_lin = reshape(vz4d, nx*ny*nz, nt); clear vz4d
        data.vx = vx_lin(data.ginds, :); clear vx_lin
        data.vy = vy_lin(data.ginds, :); clear vy_lin
        data.vz = vz_lin(data.ginds, :); clear vz_lin

        % --- T2 ---
        disp('---Loading structural T2.---')
        data.hasT2 = false;
        if isfile(t2_path)
            t2Mri = MRIread(t2_path);
            disp('Loaded T2');
            if ResampleT2
                disp('Resampling T2 onto velocity grid (FreeSurfer MRIvol2vol, no coreg)...')
                data.T2CUBE = resampleT2ToVelocityGrid(t2Mri, vlr_path, flipTZ);
                disp('T2 resampled successfully');
                if ROTATE4D ~= 0
                    disp(['Rotating resampled T2 by ' num2str(ROTATE4D) ' degrees...'])
                    data.T2CUBE = rot90(data.T2CUBE, ROTATE4D/90);
                end
            else
                data.T2CUBE = double(t2Mri.vol(:,:,:,1));
                if ~isequal(size(data.T2CUBE), [nx ny nz])
                    warning(['T2 dims ' mat2str(size(data.T2CUBE)) ' do not match velocity dims ' ...
                        mat2str([nx ny nz]) '. Set ResampleT2 = true to align them.']);
                end
            end
            data.hasT2 = true;
        else
            warning('T2 not found; using zeros.');
            data.T2CUBE = zeros(nx, ny, nz);
        end
        data.noreg.T2 = data.T2CUBE + 0;

        % No T1/FreeSurfer segmentation or D.mat geodesic distance for T.G. data
        data.T1 = zeros(size(data.vstd));
        data.aa = zeros(size(data.vstd));
        data.dist = zeros(size(data.vstd));
    end

    function ensureSaveFolder(subjFolder, saveFolder)
        % Ensure saveFolder (OUTFOLDER) exists under subjFolder, creating
        % it if needed, and list any .mat files already in it. Shared by
        % all three load functions.
        if exist(saveFolder, 'dir')
            disp(['Outfolder exists: ' saveFolder])
        else
            disp(['Outfolder does not exist: ' saveFolder])
            if exist(subjFolder, 'dir')
                mkdir(saveFolder);
                disp(['Outfolder created: ' saveFolder])
            else
                disp('Subject folder missing')
            end
        end

        if exist(saveFolder, 'dir')
            matFiles = dir(fullfile(saveFolder, '*.mat'));
            if isempty(matFiles)
                disp('Outfolder has no .mat files')
            else
                disp('Outfolder .mat files:')
                for k = 1:numel(matFiles)
                    disp(['  ' matFiles(k).name])
                end
            end
        end
    end

    function finishLoadData()
        % Shared tail for all three load functions: called once data.*
        % and data.RECONISORES have been populated by the caller.
        refreshVolMaps();
        updateCubeBtnState();
        updateSegBtnText();

        % OPTIONAL DATA IN AX21
        data.VENTS = ismember(data.aa, [14 15 4 5 44 45]);
        disp(['AX21: ' AX21])
        if strcmp(AX21, 'T1')
            data.ax21 = data.T1;
        elseif strcmp(AX21, 'FST1')
            data.ax21 = data.T1 + ( data.VENTS * 0.5 * max(data.T1(:)) ); % TEMP
        elseif strcmp(AX21, 'VENTS')
            data.ax21 = data.VENTS;
        elseif strcmp(AX21, 'DIST')
            data.ax21 = data.dist; % CSF geodesic distance (spinal-to-cranial)
        elseif isfield(data, 'hasMag') && ~data.hasMag
            data.ax21 = data.vstd; % CIMA/Philips fallback: MAG not available, show VSTD instead
        else
            data.ax21 = data.mag;
        end

        [~, ~, zres] = size(data.VxVSTD);
        s_slice.Limits = [1 zres];
        s_slice.Value = round(zres/2);

        currentFrame = 1; % Start at first frame

        clickableAxes = [ax(1,2), ax(1,3), ax(2,1), ax(2,2), ax(2,3), ax(1,3)];
        linkaxes([ax(2,1), ax(2,2), ax(2,3)], 'xy');

        updateDisplays();
        updateFlowPlane();

        disp('LoadData complete.')

        toggleSaved();
    end

    function updateDisplays()
        if isempty(fieldnames(data)), return; end
        slice = round(s_slice.Value);

        if ~isempty(marker)
            % Only delete valid handles that still exist
            validMarkers = marker(ishandle(marker));
            if ~isempty(validMarkers)
                delete(validMarkers);
            end
            marker = [];
        end

        % TEMP: no zoom state preserve
        prevLim = axis(ax(2,1));  % Save zoom state
        cla(ax(2,1));
        imagesc(ax(2,1), squeeze(data.ax21(:,:,slice))');
        if ~isequal(prevLim, [0 1 0 1])  % If zoomed, restore view
            axis(ax(2,1), prevLim);
        else
            axis(ax(2,1), 'image');
        end
        title(ax(2,1), AX21);

        prevLim = axis(ax(2,2));  % Save zoom state
        cla(ax(2,2));
        imagesc(ax(2,2), squeeze(data.CUBE(:,:,slice))');
        if ~isequal(prevLim, [0 1 0 1])  % If zoomed, restore view
            axis(ax(2,2), prevLim);
        else
            axis(ax(2,2), 'image');
        end
        title(ax(2,2), anatTitleWithShift());

        prevLim = axis(ax(2,3));  % Save zoom state
        cla(ax(2,3));
        vstdSl = squeeze(data.vstd(:,:,slice))';
        vstdClip = prctile(data.vstd(:), 99);
        if isempty(vstdClip) || ~isfinite(vstdClip) || vstdClip <= 0
            vstdClip = max(data.vstd(:), [], 'omitnan');
        end
        if isempty(vstdClip) || ~isfinite(vstdClip) || vstdClip <= 0
            vstdClip = 1;
        end
        vstdSl(vstdSl > vstdClip) = vstdClip;
        imagesc(ax(2,3), vstdSl);
        if ~isequal(prevLim, [0 1 0 1])  % If zoomed, restore view
            axis(ax(2,3), prevLim);
        else
            axis(ax(2,3), 'image');
        end

        % Allow pointer to follow slice scroll / refresh patch at click
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, slice);
        end
        title(ax(2,3), 'VSTD');
        clim(ax(2,3), [0, VSTDLIM * vstdClip]);

        for k = 1:numel(clickableAxes) %#ok<*FXUP>
            axx = clickableAxes(k);
            axx.PickableParts = 'all';
            axChildren = axx.Children;
            if ~isempty(axChildren)
                axChildren(end).HitTest = 'on';
                axChildren(end).ButtonDownFcn = @(src, event) updateWaveformsFromClick(event, slice);
            end
        end

        fig.Pointer = 'crosshair';

        % Show time-resolved PCA-aligned 2D plane (proj2D) in ax(1,4)
        if velocitiesLoaded() && isfield(data, 'proj2D') && ~isempty(data.proj2D)
            frame = currentFrame;
            imagesc(ax(1,4), flip(data.proj2D(:,:,frame)', 1));
            colormap(ax(1,4), gray);
            d2d = data.proj2D .* data.bseg;
            CSCALE = 0.01*str2double(cscDropdown.Value);
            clim(ax(1,4), [CSCALE * min(d2d(:)), CSCALE * max(d2d(:))]);
            hold(ax(1,4), 'on');
            visboundaries(ax(1,4), flip(data.bseg', 1), 'Color', 'r', 'LineWidth', 1.5);
            hold(ax(1,4), 'off');
        end

    end

    function updateFlowPlane()
        if ~isfield(data, 'proj2D') || isempty(data.proj2D), return; end
        frame = currentFrame; % use current frame tracker

        switch toggle.Value
            case 'proj'
                img = data.proj2D(:,:,frame);
            case 'vx'
                img = data.velx2D(:,:,frame);
            case 'vy'
                img = data.vely2D(:,:,frame);
            case 'vz'
                img = data.velz2D(:,:,frame);
        end

        imagesc(ax(1,4), flip(img', 1));
        axis(ax(1,4), 'image');
        colormap(ax(1,4), gray);
        title(ax(1,4), sprintf('Flow plane (%s), frame %d', toggle.Value, frame));
        hold(ax(1,4), 'on');
        visboundaries(ax(1,4), flip(data.bseg', 1), 'Color', 'r', 'LineWidth', 1.5);
        hold(ax(1,4), 'off');
        d2d = data.proj2D .* data.bseg;
        CSCALE = 0.01*str2double(cscDropdown.Value);
        clim(ax(1,4), [CSCALE * min(d2d(:)), CSCALE * max(d2d(:))]);
    end

    function saveWaveforms(filename)

        if strcmp(CUBEMODE, 'AF')
            filename = ['AF-' filename];
        end

        if ~velocitiesLoaded()
            uialert(fig, 'Load mode None: waveforms not available.', 'Save Error');
            return;
        end

        if isempty(subjectFolder)
            uialert(fig, 'No subject folder loaded. Load data first.', 'Save Error');
            return;
        end
        if isempty(marker)
            uialert(fig, 'Select a point on RMS image first.', 'Save Error');
            return;
        end

        if isempty(clickedX) || isempty(clickedY)
            uialert(fig, 'No click selected for waveforms.', 'Save Error');
            return;
        end

        x = clickedX;
        y = clickedY;
        z = round(s_slice.Value);

        [xres, yres, zres, ~] = size(data.vstd);
        if any([x y z] < 1) || x > xres || y > yres || z > zres
            uialert(fig, 'Invalid position for waveforms.', 'Save Error');
            return;
        end

        WF.vel.x = data.velx2D;
        WF.vel.y = data.vely2D;
        WF.vel.z = data.velz2D;
        WF.proj = data.proj2D;
        WF.flow = data.flow;
        WF.pc1 = data.pc1;
        WF.PC1 = data.PC1;
        if isfield(data, 'PC1')
            WF.PC1 = data.PC1;
        end

        WF.coords.x = x;
        WF.coords.y = y;
        WF.coords.z = z;
        WF.dist = data.dist(x, y, z);
        WF.patch = data.patch;
        WF.bseg = data.bseg;
        WF.size = str2num(szDropdown.Value); %#ok<*ST2NM>
        WF.thr = str2num(thrDropdown.Value);
        WF.dilate = str2double(dilateDropdown.Value);

        save(fullfile(savefolder, filename), 'WF');

        disp(['Saved waveforms to ', fullfile(savefolder, filename)]);
    end

    function updateWaveformsFromClick(event, slice)
        pos = round(event.IntersectionPoint(1:2));
        clickedX = pos(1);
        clickedY = pos(2);
        updateWaveformsFromCoords(clickedX, clickedY, slice);
    end

    function plotClickMarker(x, y)
        if ~isempty(marker)
            delete(marker(ishandle(marker)));
        end
        marker = gobjects(1, 3);
        for j = 1:3
            hold(ax(2,j), 'on');
            marker(j) = plot(ax(2,j), x, y, 'ro', 'MarkerSize', 4, ...
                'MarkerFaceColor', 'r', 'LineWidth', 1);
            hold(ax(2,j), 'off');
        end
    end

    function showPatchPanels(cube_patch, patch, bseg)
        imagesc(ax(1,2), flip(cube_patch', 1));
        axis(ax(1,2), 'image');
        title(ax(1,2), ['Flow plane: ' anatTitle()]);
        colormap(ax(1,2), gray);
        hold(ax(1,2), 'on');
        visboundaries(ax(1,2), flip(bseg', 1), 'Color', 'r', 'LineWidth', 1.5);
        hold(ax(1,2), 'off');
        ax(1,2).XTick = [];
        ax(1,2).YTick = [];

        imagesc(ax(1,3), flip(patch', 1));
        axis(ax(1,3), 'image');
        title(ax(1,3), ['Flow plane: ' segVolLabel()]);
        colormap(ax(1,3), gray);
        hold(ax(1,3), 'on');
        visboundaries(ax(1,3), flip(bseg', 1), 'Color', 'r', 'LineWidth', 1.5);
        hold(ax(1,3), 'off');
        ax(1,3).XTick = [];
        ax(1,3).YTick = [];
    end

    % This needs to be called for within ROI data
    function updateWaveformsFromCoords(x, y, z, bsegManual)

        if nargin < 4
            bsegManual = [];
        end

        [xres, yres, zres] = size(data.vstd);
        if any([x y z] < 1) || x > xres || y > yres || z > zres
            disp('Point outside volume');
            return;
        end

        hasVel = velocitiesLoaded();
        pc1 = [];
        PC1 = [];

        if hasVel
            ind = data.imap(x, y, z); % ind within ROI

            if ind == 0
                disp('Point outside ROI')
                return;
            end

            % Voxel (in current coordinate) waveforms
            vx_t = squeeze(data.vx(ind, :))';
            vy_t = squeeze(data.vy(ind, :))';
            vz_t = squeeze(data.vz(ind, :))';

            % Volume PCA (shouldnt help alot when regularization is high)
            dilmap = zeros(size(data.imap));
            dilmap(x, y, z) = 1;
            dilmap = imdilate(dilmap, strel('sphere', 2));
            inds = data.imap(find(dilmap));
            inds(inds==0) = [];

            % Speherical volume (around voxel) waveforms
            VX_t = squeeze(data.vx(inds, :))';
            VY_t = squeeze(data.vy(inds, :))';
            VZ_t = squeeze(data.vz(inds, :))';

            plotWaveforms(ax(3,1), vx_t, vy_t, vz_t);

            % Perform PCA to get CSF flow direction
            V = [vx_t vy_t vz_t]; % (frames x 3)
            [coeff, score, ~] = pca(V, 'NumComponents', 1);
            pc1 = score(:,1); % Time series
            direction.pca = coeff(:,1); % PCA direction loadings

            % PCA on AP/SI only (exclude LR component)
            V_ap_si = [vy_t vz_t]; % (frames x 2)
            [coeff_ap_si, ~, ~] = pca(V_ap_si, 'NumComponents', 1);
            direction.nolr = [0; coeff_ap_si(:,1)];

            % Perform PCA to get CSF flow direction
            V = [VX_t VY_t VZ_t]; % (frames x (voxels x 3))
            [~, score, ~] = pca(V, 'NumComponents', 1);
            PC1 = score(:,1); % Time series
        else
            cla(ax(3,1), 'reset');
        end

        patch_width = str2double(szDropdown.Value);
        local_thresh = str2double(thrDropdown.Value);
        if strcmpi(clipDropdown.Value, 'Off')
            clip_on = false;
            clip_val = 99;
        else
            clip_on = true;
            clip_val = str2double(clipDropdown.Value);
        end
        dilate_val = str2double(dilateDropdown.Value);
        edge_mask_val = str2double(edgeMaskDropdown.Value);

        % *** SPECIFY SEG/DIR/SHAPE MODES IN TOP OF GUI ***
        [flow, cube_patch, patch, bseg, ~, proj2D] = ...
            extractThroughPlaneFlow_V3D(data, [x, y, z], direction, patch_width, segVolField(), local_thresh, DIRMODE, SHAPEMODE, clip_on, clip_val, dilate_val, bsegManual, LOCALCSMODE, edge_mask_val);

        data.patch = patch;
        data.bseg = bseg;

        if hasVel
            data.proj2D = proj2D.proj;
            data.velx2D = proj2D.velx;
            data.vely2D = proj2D.vely;
            data.velz2D = proj2D.velz;
            data.flow = flow;
            data.pc1 = pc1;
            data.PC1 = PC1;
        else
            data.proj2D = [];
            data.velx2D = [];
            data.vely2D = [];
            data.velz2D = [];
            data.flow = [];
            cla(ax(1,4), 'reset');
            cla(ax(3,2), 'reset');
        end

        % Clear old arrow if it exists
        if isgraphics(flowArrow)
            delete(flowArrow);
            flowArrow = [];
        end
        if ~isempty(marker)
            delete(marker(ishandle(marker)));
        end
        marker = [];
        if hasVel
            dir_xy = direction.(DIRMODE)([2, 3]);
            arrowLength = 15;
            if norm(dir_xy) > 0
                dir_xy = dir_xy / norm(direction.(DIRMODE)) * arrowLength;
            else
                dir_xy = [0 arrowLength];
            end
            for j = 1:3, hold(ax(2,j), 'on'); end
            marker = [ ...
                quiver(ax(2,1), x, y, dir_xy(1), dir_xy(2), 'Color', 'r', 'LineWidth', 2.5, 'AutoScale', 'off', 'MaxHeadSize', 2.5);
                quiver(ax(2,2), x, y, dir_xy(1), dir_xy(2), 'Color', 'r', 'LineWidth', 2.5, 'AutoScale', 'off', 'MaxHeadSize', 2.5);
                quiver(ax(2,3), x, y, dir_xy(1), dir_xy(2), 'Color', 'r', 'LineWidth', 2.5, 'AutoScale', 'off', 'MaxHeadSize', 2.5)];
            for j = 1:3, hold(ax(2,j), 'off'); end
        else
            plotClickMarker(x, y);
        end

        showPatchPanels(cube_patch, patch, bseg);

        if hasVel
            % Clear and prepare left axis
            cla(ax(3,2), 'reset');

            if strcmp(WFSHOWMODE, 'ALL')
                yyaxis(ax(3,2), 'left');
                hold(ax(3,2), 'on');

                plot(ax(3,2), zscore(pc1), 'c--', 'LineWidth', 1.5); %#ok<*UNRCH> % voxel PCA
                plot(ax(3,2), zscore(PC1), 'b-', 'LineWidth', 1.5); %#ok<*UNRCH> % volume PCA
                ylabel(ax(3,2), 'PCA vel. (z-score)');

                % Right Y-axis: Flow through plane
                yyaxis(ax(3,2), 'right');
                hold(ax(3,2), 'on'); % need to reapply hold on for each axis?
                plot(ax(3,2), flow, 'Color', 'r', 'LineWidth', 1.5);
                ylabel(ax(3,2), 'Flow rate (ml/s)');

                % Final touches
                title(ax(3,2), directionTitleStr());
                legend(ax(3,2), 'Voxel PCA', 'Volume PCA', 'Through-plane flow')
            elseif strcmp(WFSHOWMODE, 'FLOW') % Just show the through-plane flow rate waveforms
                hold(ax(3,2), 'on'); % need to reapply hold on for each axis?
                plot(ax(3,2), flow, 'Color', 'r', 'LineWidth', 1.5);
                ylabel(ax(3,2), 'Flow rate (ml/s)');
                title(ax(3,2), directionTitleStr());

                atpf = max(flow) - min(flow);
                legend(ax(3,2), ['Flow amp.: ' num2str(atpf)]);
            end

            % Plot coronal view in ax(2,4)
            cla(ax(2,4), 'reset');
            cor = squeeze(data.CUBE(clickedX, :, :)); % could use data.MIXED
            nz = size(cor, 2);
            ys = clickedY-nz/2; ye = clickedY+nz/2;
            if ye > size(data.CUBE, 2)
                ye = size(data.CUBE, 2);
            end
            cor = cor(ys:ye, :);
            imagesc(ax(2,4), cor);
            axis(ax(2,4), 'image');
            colormap(ax(2,4), gray);
            title(ax(2,4), [vstdTitle() ' (coronal)']);
            clim(ax(2,4), [0, 1.0 * max(data.CUBE(:))]);
            hold(ax(2,4), 'on');

            % Add velocity direction as quiver
            dir_xz = direction.(DIRMODE)([1, 3]);  % vx and vz components
            dir_xz = dir_xz / norm(direction.(DIRMODE)) * 10;  % scale for visibility

            FLIPDXZ = 1; % Based on FMo, it seems like this needs to be flipped? But not based on CBF, keep 1?
            quiver(ax(2,4), z, (nz/2) - 1, FLIPDXZ*dir_xz(1), dir_xz(2), ...
                'Color', 'r', 'LineWidth', 1.5, 'AutoScale', 'off', 'MaxHeadSize', 1.5);

            hold(ax(2,4), 'off');
            ax(2,4).XTick = [];
            ax(2,4).YTick = [];

            updateFlowPlane();
        end

    end

    % TEMP: Voxel/Volume PCA or flow rate for propagation delay?
    function printDelay()
        d = dir(fullfile(savefolder, '*.mat'));
        nwf = numel(d);
        sc = [];
        try
            load(fullfile(savefolder, 'SC.mat'), 'WF');
            sc = WF.flow';
            sc = zscore(sc);
        catch
            disp('No point in SC');
        end
        for i = 1:nwf
            wn = fullfile(savefolder, d(i).name);
            load(wn, 'WF');

            if contains(d(i).name, 'LV')
                wf = WF.PC1;
            else
                wf = WF.flow';
            end
            if ~isempty(sc)
                if corr(sc, wf) < 0
                    wf = -wf;
                end
            end

            maxlag = 5; % 5 frames ~ 250 ms
            [rmax, mlag] = waveformCoupling_V3D(sc', wf', maxlag);
            disp(['ROI: ' d(i).name ' | rmax: ' num2str(rmax) ' | mlag: ' num2str(mlag)])
        end
    end

    % TODO this clears correctly? not a toggle, just a show?
    function toggleSaved()
        d = dir(fullfile(savefolder, '*.mat'));
        cla(ax(3,3), 'reset');
        hold(ax(3,3), 'off');

        y_coords = zeros(numel(d), 1);
        z_coords = zeros(numel(d), 1);
        plotHandles = gobjects(numel(d), 1); % Preallocate handles

        % Try to load SC reference waveform
        sc = [];
        try
            load(fullfile(savefolder, 'SC.mat'), 'WF');
            sc = WF.pc1;
        catch
            disp('No point in SC');
        end

        for i = 1:numel(d)
            wn = fullfile(savefolder, d(i).name);
            load(wn, 'WF');

            if contains(d(i).name, 'LV')
                wf = WF.PC1;
            else
                wf = WF.flow';
            end

            % TEMP: Flip sign if negatively correlated with SC?
            if ~isempty(sc)
                if corr(sc, wf) < 0
                    wf = -wf;
                end
            end

            % Plot and store handle
            hold(ax(3,3), 'on');

            x = 1:numel(wf);
            xq = linspace(1, 20, 100);
            wf = interp1(x,wf,xq, "pchip");
            wf = zscore(wf);
            plotHandles(i) = plot(ax(3,3), wf, 'LineWidth', 1.5);

            % Save coords
            y_coords(i) = WF.coords.x;
            z_coords(i) = WF.coords.y;
        end

        % Create legend with handles + filenames
        legend(ax(3,3), plotHandles, {d.name}, 'Interpreter', 'none');

        % Clear and re-scatter points
        delete(scatterHandles);
        updateDisplays();
        for j = 1:3
            hold(ax(2,j), 'on');
            scatterHandles = scatter(ax(2,j), y_coords, z_coords, 10, ...
                'filled', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'r');
        end
    end

    function togglePlay()
        % Create timer if it doesn't exist
        if isempty(playTimer) || ~isvalid(playTimer)
            playTimer = timer( ...
                'ExecutionMode', 'fixedRate', ...
                'Period', 0.2, ...
                'TimerFcn', @(~,~) nextFrame());
        end

        % Toggle playback state
        if ~isPlaying
            isPlaying = true;
            playBtn.Text = 'Stop';
            start(playTimer);
        else
            isPlaying = false;
            playBtn.Text = 'Play';
            stop(playTimer);
        end
    end

    function nextFrame()
        if isempty(data) || ~isfield(data, 'proj2D') || isempty(data.proj2D), return; end
        if isempty(maxFrame) || maxFrame < 1, return; end

        currentFrame = currentFrame + 1;
        if currentFrame > maxFrame
            currentFrame = 1;
        end
        updateFlowPlane();
    end

    % Feb 2026: simple export of current ROI data with user-defined name
    function showOverlay2D()
        if isempty(fieldnames(data))
            uialert(fig, 'Load data first.', 'Show Volumes');
            return;
        end
        ShowVolumes(fig, data, round(s_slice.Value));
    end

    function exportProj()
        proj2D = [];
        proj2D.tvel = data.proj2D;
        proj2D.patch = data.patch;
        proj2D.bseg = data.bseg;
        proj2D.flow = data.flow';
        proj2D.pc1 = data.pc1;
        if ~exist('EXPORT', 'dir')
            mkdir('EXPORT');
        end
        savename = input('Enter save name (e.g., CA): ', 's');
        fname = fullfile('EXPORT', sprintf('%s-%s.mat', savename, subjname));
        save(fname, 'proj2D');
    end

    function exportAllAxes()
        if isempty(subjname)
            uialert(fig, 'Load data first.', 'Export All');
            return;
        end

        outDir = fullfile('EXPORT', ['AXES-' subjname]);
        if ~exist(outDir, 'dir')
            mkdir(outDir);
        end

        exportList = [
            1 2; 1 3; 1 4;
            2 1; 2 2; 2 3; 2 4;
            3 1; 3 2; 3 3
        ];

        nExported = 0;
        for k = 1:size(exportList, 1)
            r = exportList(k, 1);
            c = exportList(k, 2);
            targetAx = ax(r, c);

            if ~isgraphics(targetAx) || isempty(targetAx.Children)
                disp(['Skipping empty ax(' num2str(r) ',' num2str(c) ')']);
                continue;
            end

            fname = fullfile(outDir, sprintf('ax_%d_%d.png', r, c));
            exportgraphics(targetAx, fname, 'Resolution', 300, 'BackgroundColor', 'white');
            disp(['Exported ' fname]);
            nExported = nExported + 1;
        end

        if nExported == 0
            uialert(fig, 'No axes with content to export.', 'Export All');
        else
            uialert(fig, sprintf('Exported %d axes to %s', nExported, outDir), 'Export All');
        end
    end

    function toggleLOADMODE()
        % Note: LOADMODE only affects "Load GE" (see loadDataGE()). It has
        % no effect on "Load CIMA"/"Load Philips" - those always load
        % full-volume raw NIfTI data and compute their own ROI.
        if strcmp(LOADMODE, 'MASKED')
            LOADMODE = 'FULL';
            mvBtn.Text = 'Load Mode: Full';
        elseif strcmp(LOADMODE, 'FULL')
            LOADMODE = 'NONE';
            mvBtn.Text = 'Load Mode: None';
        else
            LOADMODE = 'MASKED';
            mvBtn.Text = 'Load Mode: Masked';
        end
    end

    function toggleDIRMODE()
        % Cycle: PCA-NoLR (standard) -> PCA-Full -> Manual -> PCA-NoLR
        if strcmp(DIRMODE, 'nolr')
            DIRMODE = 'pca';
            dirBtn.Text = 'ArrowDir: PCA-Full';
        elseif strcmp(DIRMODE, 'pca')
            DIRMODE = 'man';
            dirBtn.Text = 'ArrowDir: Manual';
        else
            DIRMODE = 'nolr';
            dirBtn.Text = 'ArrowDir: PCA-NoLR';
        end

        % Update flow-plane and waveforms if a point is selected
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
            if velocitiesLoaded()
                updateFlowPlane();
            end
        end
    end

    function toggleSHAPEMODE()
        if strcmp(SHAPEMODE, 'CIRC')
            SHAPEMODE = 'RECT';
            shapeBtn.Text = 'Shape: Rect.';
        elseif strcmp(SHAPEMODE, 'RECT')
            SHAPEMODE = 'ANY';
            shapeBtn.Text = 'Shape: Any';
        elseif strcmp(SHAPEMODE, 'ANY')
            SHAPEMODE = 'CIRC';
            shapeBtn.Text = 'Shape: Circular';
        end

        % Update flow-plane and waveforms if a point is selected
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
        end
    end

    function toggleLOCALCSMODE()
        if strcmp(LOCALCSMODE, 'FULL')
            LOCALCSMODE = 'CENTRAL';
            localCsBtn.Text = 'Local CS: Central';
        elseif strcmp(LOCALCSMODE, 'CENTRAL')
            LOCALCSMODE = 'LARGEST';
            localCsBtn.Text = 'Local CS: Largest';
        else
            LOCALCSMODE = 'FULL';
            localCsBtn.Text = 'Local CS: Full';
        end

        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
        end
    end

    function toggleSEGMODE()
        % Cycle through segmentation modes: T2xVSTD -> T2 -> VSTD -> VSTD/MAG -> T2xVSTD
        % Available to all users (TV/ZY/TAO); VSTD and VSTD/MAG work for
        % any user that has data.vstd and data.mag loaded.
        switch SEGMODE
            case 'VxVSTD'
                SEGMODE = 'ANAT';
            case 'ANAT'
                SEGMODE = 'VSTD';
            case 'VSTD'
                SEGMODE = 'VSTDMAG';
            otherwise
                SEGMODE = 'VxVSTD';
        end
        updateSegBtnText();
        if ~isempty(fieldnames(data))
            updateDisplays();
        end

        % Update flow-plane and waveforms if a point is selected
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
        end
    end

    function toggleCUBEAF()
        if ~isfield(data, 'hasAF') || ~data.hasAF
            return
        end
        if strcmp(CUBEMODE, 'CUBE')
            CUBEMODE = 'AF';
        else
            CUBEMODE = 'CUBE';
        end
        refreshVolMaps();
        updateCubeBtnState();
        updateSegBtnText();
        updateDisplays();
        updateFlowPlane();
    end

    function titleStr = directionTitleStr()
        d = direction.(DIRMODE)(:);
        switch DIRMODE
            case 'nolr'
                prefix = 'PCA-NoLR dir';
            case 'man'
                prefix = 'Manual dir';
            otherwise
                prefix = 'PCA-Full dir';
        end
        titleStr = sprintf('%s: [%.2f  %.2f  %.2f]', prefix, d(1), d(2), d(3));
    end

    function toggleWFSHOWMODE()
        if strcmp(WFSHOWMODE, 'ALL')
            WFSHOWMODE = 'FLOW';
            wfsBtn.Text = 'WF-Vis: Flow only';
        elseif strcmp(WFSHOWMODE, 'FLOW')
            WFSHOWMODE = 'ALL';
            wfsBtn.Text = 'WF-Vis: Flow + PCA';
        end

        % Update flow-plane and waveforms if a point is selected
        if velocitiesLoaded() && ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
        end
    end

    function setRotation(idx, val)
        rotation(idx) = val;  % update rotation array

        % Normalize vector to length 1
        direction.man = rotation / norm(rotation);
        direction.man = direction.man(:);

        % If a point is selected, update flow-plane
        if ~isempty(clickedX) && ~isempty(clickedY)
            updateWaveformsFromCoords(clickedX, clickedY, round(s_slice.Value));
        end
    end

end
