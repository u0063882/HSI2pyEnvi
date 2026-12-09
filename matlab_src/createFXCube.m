function [HC,set] = createFXCube(folder,options)
%CREATEFXCUBE Build a hyperspectral cube from a folder of line images.
% calibrationfile accepts a .wls path, "FX10", "FX17", or "auto".
% Use camera="FX10" or camera="FX17" to select the calibration in auto mode.
% clip=[A B] clamps the final cube to [A B]. Use Inf for an open upper bound.
% info.config contains the acquisition XML settings for each input folder.
% Explicit exposure/gain options override XML values. See info.exposureSource and info.gainSource.
% The second output contains wavelength_nm and fwhm_nm in cube band order.
% FWHM is NaN for bands formed by averaging multiple calibrated channels.
%INPUT:
%   Supply the measurement folder followed by name-value options.
%
%   'file':     select an image file from the data folder. All files of one
%               cube should be contained in a single folder. When not
%               specified the function will ask to select it in
%               explorer or auto-select eligble images
%   folder:     Name of the folder containing the image files. When not
%               specified the function will ask to select it in explorer
%   'fileD':    Filename of a dark image. Same rules as for 'file'
%   'pathD':    Name of folder with Dark Images. Same rules as for 'path'
%   'fileW':    Filename of a white ref image. Same rules as for 'file'
%   'pathW':    Name of folder with White ref Images. Same rules as for 
%               'path'
%   'fileDW':   Filename of a dark ref images belonging to white ref - to
%               use when you want to use specific folder for dark ref.
%               Same rules as for 'file'
%   'pathDW':   Name of folder belongin to fileDW. Same rules as for 'path'
%   'DIC':      Remove Dark Image (true) or not (false). Should be logical
%               If pathD is valid, this will be set true
%                   DEFAULT: false (do not remove it)
%   'WIC':      Correct white balance (true) or not (false). Should be
%               logical. If pathW is valid, this will be set true
%                   DEFAULT: false (do not correct)
%   'Xres':     Resolution of X-axis (for binning)
%                   DEFAULT: 1
%   'Yres':     Resolution of X-axis (for binning)
%                   DEFAULT: 1
%   'Yrange':   Select image lines [start_image end_image] before loading.
%   'Xrange':   Select spatial columns [start_pixel end_pixel], after Xres binning.
%   'Lrange':   Select spectral bands [start_band end_band] after Lres binning,
%               spectral calibration/trimming, and optional compression.
%               DEFAULT for each range: [1 Inf] (all indices).
%               For Xrange, Yrange, and Lrange, a NEGATIVE second element
%               is relative to the axis length: [1 -1] excludes the last
%               sample, [1 -10] excludes the last ten samples.
%               The first element must be a positive index.
%   'Lres':     Resolution of X-axis (for binning)
%                   DEFAULT: 1
%   'exp':      Exposure time of sample (default: from XML)
%   'expD':     Exposure time of dark ref (default: from XML)
%   'expW':     Exposure time of white ref (default: from XML)
%   'expDW':    Exposure time of white ref's dark ref (default: from XML)
%   'gain':     Linear gain of sample (default: Gain from XML)
%   'gainD':    Linear gain of dark ref (default: Gain from XML)
%   'gainW':    Linear gain of white ref (default: Gain from XML)
%   'gainDW':   Linear gain of white ref's dark ref (default: Gain from XML)
%   'reportCorrections': Print acquisition settings and reference scaling
%                        in the Command Window (default: true).
%   'spectralcalib':   struct with info spectral calibration (range,
%                           S2N, etc)
%   'waitbarname': string that can be passed to the waitbar
%   'waitbarpos':  position info that can be passed to waitbar (bbox)
%   'saturationcorrection': attempt to correct saturated white ref with
%                   impaincoherent.m, use with care. A warning is triggered
%                   when this method is used.
%                   DEFAULT: true
%	'inputfilter_type' : string, {'none','median','gaussian'}, type of
%                       filter applied to spectral-spatial images
%                     DEFAULT: 'none'
%   'inputfilter_size' : 2-element numeric array [rows cols]
%                   size of convolutional filter
%                   DEFAULT: [3 3]
%   'inputfilter_timing': string, {'pre','post'}, timing on when to apply
%                       the correction
%                       * 'pre': after reading in raw images (before white
%                       ref and dark ref are applied !). This reduces
%                       quality of white and dark ref slightly
%                       * 'post': after full HC construction, dark and
%                       white ref are not affect (DEFAULT)
%   'compression':  numeric array
%                       * option 1: single value, use this to compress HC 
%                       in blocks approx the size specified by this value
%                       * option 2: array, numel(array) has to equal
%                       size(HC,3), (raw size before S2N application),
%                       bands are grouped as specified in this array
%                       DEFAULT: 1 (no compression)
%   'norm_by_ref_region,validCompr': numeric, indices (in X-direction) of
%                   region to use for rebalancing the HC: somtimes bright /
%                   dark horizontal stripes are visible, if a 'unchanging'
%                   region like a ref or background is present in the 
%                   image, this can be used as a ref to find this pattern
%                   and reduce it by renormalizing each band. Take any 
%                   binning into account when specifying the indices.
%                   DEFAULT: NaN (not in use)
%   'autoref':  true / FALSE will look for folders named 'DarkRef*' and
%               'WhiteRef*' and use them if available. Search dir is same
%               as root folder of data
%
% Assumption1: White & Darkrefs provided should have same size (w x h) 
%               as data files !
% Assumption2: Exposure overrides use the same units as ExposureTime in XML.
% Assumption3: Spectral calibration file should be build for raw size of
%               the images
%
% Examples:
% HC = createFXCube(); % Open the file picker.
% HC = createFXCube(folder, autoref=true);
% HC = createFXCube(folder, Xrange=[100 -10], Yrange=[1 -5], Lrange=[1 -2]);
% [HC,info] = createFXCube(folder, calibrationfile="auto", camera="FX10");
%
% - 17/12/2018 created 
% - 20/12/2018 added functionality to use spectral calibration info, 
%      can also include 4tap correction of dark images (< Lt365 camera)
% - 14/02/2020 added saturation check
% - 02/06/2021 added option to select custom dark ref for a white ref
% - 11/02/2022 added options for input corrections and HC compression
%parse inputs
arguments
    folder (1,1) string {mustBeFolderOrEmpty} = ""
    options.Xres (1,1) {mustBeNumeric,mustBePositive} = 1
    options.Yres (1,1) {mustBeNumeric,mustBePositive} = 1
    options.Lres (1,1) {mustBeNumeric,mustBePositive} = 1
    options.exp double {mustBePositive,mustBeFinite} = []
    options.expD double {mustBePositive,mustBeFinite} = []
    options.expW double {mustBePositive,mustBeFinite} = []
    options.expDW double {mustBePositive,mustBeFinite} = []
    options.gain double {mustBePositive,mustBeFinite} = []
    options.gainD double {mustBePositive,mustBeFinite} = []
    options.gainW double {mustBePositive,mustBeFinite} = []
    options.gainDW double {mustBePositive,mustBeFinite} = []
    options.reportCorrections (1,1) logical = true
    options.file (1,1) string = ""
    options.fileD (1,1) string = ""
    options.pathD (1,1) string {mustBeFolderOrEmpty} = ""
    options.fileW (1,1) string = ""
    options.pathW (1,1) string {mustBeFolderOrEmpty} = ""
    options.fileDW (1,1) string = ""
    options.pathDW (1,1) string {mustBeFolderOrEmpty} = ""
    options.DIC {mustBeA(options.DIC,'logical')} = false
    options.WIC {mustBeA(options.WIC,'logical')} = false
    options.autoref {mustBeA(options.autoref,'logical')} = false
    options.saturationcorrection {mustBeA(options.saturationcorrection,'logical')} = true
    options.waitbarname (1,1) string = "hypercube"
    options.waitbarpos {mustBeNumeric,mustHaveElements(options.waitbarpos,4)} = [440 295 270 57]
    options.Yrange {mustBeNumeric,mustHaveElements(options.Yrange,2)} = [1 Inf]
    options.Xrange {mustBeNumeric,mustHaveElements(options.Xrange,2)} = [1 Inf]
    options.Lrange {mustBeNumeric,mustHaveElements(options.Lrange,2)} = [1 Inf]
    options.spectralcalib {mustBeA(options.spectralcalib,'struct')} = struct()
    options.calibrationfile (1,1) string = ""
    options.camera (1,1) string {mustBeMember(options.camera,["","FX10","FX17"])} = ""
    options.inputfilter_type (1,1) string = "none"
    options.inputfilter_timing (1,1) string = "post"
    options.inputfilter_size {mustBeNumeric,mustHaveElements(options.inputfilter_size,2)} = [3 3]
    options.compression {mustBeNumeric} = 1
    options.norm_by_ref_region {mustBeNumeric} = NaN
    options.clip (1,2) double {mustBeReal,mustBeNonNan} = [-Inf Inf]
end

assert(options.clip(1) <= options.clip(2), 'createFXCube:InvalidClipRange', ...
    'clip must be [lower upper] with lower <= upper.');

set = options;
set.path = char(folder);
textFields = {'file','fileD','pathD','fileW','pathW','fileDW','pathDW', ...
    'waitbarname','inputfilter_type','inputfilter_timing'};
for k = 1:numel(textFields)
    field = textFields{k};
    set.(field) = char(options.(field));
end
set = resolveFiles(set);
set.wavelength_nm = [];
set.fwhm_nm = [];

if isequal(set.file,0), HC = 0; return; end
set = readAcquisitionSettings(set);
exposureScale = set.exp ./ [set.expD, set.expW, set.expDW];
gainScale = set.gain ./ [set.gainD, set.gainW, set.gainDW];

% set saturation validation
if ~isfield(set,'saturation')
    if isfield(set.spectralcalib,'bitdepth')
        set.saturation = round(0.995*(2^set.spectralcalib.bitdepth));
        set.restoreWhite = 2^set.spectralcalib.bitdepth; % for white refcorrection
    elseif isfield(set.spectralcalib,'hsi_system')
        switch set.spectralcalib.hsi_system
            case 'VNIR_Baumer'
                set.saturation = 4050;
                
            case 'SWIR_Headwall'
                set.saturation = 16300;

            case 'FX10'
                set.saturation = 4050;
                
            case 'FX17'
                set.saturation = 4050;
                
            otherwise
                warning('unknown camera, no saturation check performed');
                set.saturation = NaN;
        end
        set.restoreWhite = round(set.saturation./0.995);
    end
end

if ~set.saturationcorrection || ~isfield(set,'saturation')
    set.saturation = NaN;
end


%create sorted list of all names in the data folder
[set.file,set.Yrange] = parseHSIdir(set.path,set.fileextension,set.Yres,set.Yrange);

if set.DIC
    set.fileD = parseHSIdir(set.pathD,set.fileDextension);
    [Dark,Dark_raw] = createCorrIm(set.pathD,set.fileD,set,'dark');
    Dark = Dark * exposureScale(1) * gainScale(1); % correct for exposure and gain
else
    Dark = 0;
    Dark_raw = 0;
end

if set.WIC
    set.fileW = parseHSIdir(set.pathW,set.fileWextension);
    [White,White_raw] = createCorrIm(set.pathW,set.fileW,set,'white');
else
    White = 1;
    White_raw = 1;
end

white_saturated = isnan(White);
if any(white_saturated(:))
    cnt_nanWhites = sum(white_saturated(:))./numel(White);
    warning(['White reference contains ',num2str(100*cnt_nanWhites),...
        ' % ''nan''-values (i.e. saturated). Will attempt to correct missing values via inpaintCoherent.m> use with care !'])
    if set.saturationcorrection
        try
            White_restored = White;
            White_restored(white_saturated) = set.restoreWhite;
            White = inpaintCoherent(White_restored,white_saturated);
        catch
            warning('unsuccesfull inpainting - no correction applied to White ref');
        end
        
    end
end

%correct for exposure and gain AFTER saturation correction
if set.WIC,     White = White * exposureScale(2) * gainScale(2); end



if set.DIC_W
    set.fileDW = parseHSIdir(set.pathDW,set.fileDWextension);
    [Dark_White,Dark_White_raw] = createCorrIm(set.pathDW,set.fileDW,set,'dark');
    Dark_White = Dark_White * exposureScale(3) * gainScale(3); % correct for exposure and gain
else
    %check if we only have dark ref >ignore denumerator
    if ~set.WIC && set.DIC
        Dark_White = 0;
        Dark_White_raw = 0;
    else
        Dark_White = Dark;
        Dark_White_raw = Dark_raw;
    end
end

if set.reportCorrections
    printCorrections(set,exposureScale,gainScale);
end

set.refs.white = White_raw;
set.refs.dark = Dark_raw;
set.refs.dark_white = Dark_White_raw;

% allocate memory
info = imfinfo(fullfile(set.path,set.file{1}));
if strlength(set.calibrationfile) > 0
    [set.calibrationfile,set.wavelength_nm,set.fwhm_nm] = ...
        loadFXCalibration(set.calibrationfile,set.camera,set.path,info.Height,set.Lres);
end
HC = NaN(numel(set.file),info.Width/set.Xres,info.Height/set.Lres);

%Progress bar
h = waitbar(0.0,'','Name','Building Hypercube','CreateCancelBtn','setappdata(gcbf,''canceling'',1)',...
    'Pos',set.waitbarpos);

%check for I16 images
I = readImage(fullfile(set.path,set.file{1}),[set.Lres, set.Xres],set.saturation);
set.isI16 = min(I(:)) > 2^15;

for i = 1:numel(set.file)
    HC(i,:,:) = (readImage(fullfile(set.path,set.file{i}),[set.Lres, set.Xres],set.saturation,set.isI16,set) - Dark)./(White - Dark_White);
    
    waitbar(i/numel(set.file),h,[set.waitbarname,' ', num2str(i), '/',num2str(numel(set.file))]);
    
    %do correction if need be
    switch set.inputfilter_timing
        case 'post'
            HC(i,:,:) = applyRawImfilter(squeeze(HC(i,:,:)),set);
    end
    
    if getappdata(h,'canceling')
        delete(h);
        error('createHCube:Cancelled','Hypercube construction cancelled.');
    end
end

% Restrict spatial columns. HC is ordered [Y, X, L].
% Resolve negative end indices while the full X axis is still available.
set.Xrange = resolveIndexRange(set.Xrange,size(HC,2),'Xrange');
HC = HC(:,set.Xrange(1):set.Xrange(2),:);

%spectral correction
if isfield(set.spectralcalib,'apply')
    if set.spectralcalib.apply
        full_n = numel(set.spectralcalib.WLfull);
        s2n_full = false(1,full_n); 
        s2n_full(set.spectralcalib.s2n_idx(1):set.spectralcalib.s2n_idx(end)) = true;
        s2n_bin = s2n_full(1:set.Lres:end);
        ok_WLs = find(s2n_bin,1,'first'):find(s2n_bin,1,'last');

        
        rmv=~ismember(1:size(HC,3),ok_WLs);
        HC(:,:,rmv)=[];
        if ~isempty(set.wavelength_nm)
            set.wavelength_nm(rmv) = [];
            set.fwhm_nm(rmv) = [];
        end
   end
end

%compression
docompression = true; % can be turned off in lines below
if numel(set.compression) == 1
    if set.compression == 1
        docompression = false; %skip compression
    else
        set.compression_vector = sort(mod(1:size(HC,3),ceil(size(HC,3)./set.compression))+1); %create grouping vector
    end
else
    set.compression_vector = set.compression;
end

if docompression
    [u,ui,uj] = unique(set.compression_vector);
    for i = 1:numel(u)
        HC(:,:,ui(i)) = mean(HC(:,:,uj == i),3); %replace each 'unique' band with mean
    end
    HC = HC(:,:,ui); %only retain those bands
    if ~isempty(set.wavelength_nm)
        % A grouped band has a representative centre but no measured FWHM.
        set.wavelength_nm = accumarray(uj(:),set.wavelength_nm,[],@mean);
        set.fwhm_nm = set.fwhm_nm(ui);
        set.fwhm_nm(accumarray(uj(:),1) > 1) = NaN;
    end
end

if isfield(set.spectralcalib,'apply') && docompression
    if set.spectralcalib.apply
        set.wl_compressed = set.spectralcalib.WLs2n(ui);
    end
end

% Restrict spectral bands *after* calibration/trimming and compression.
% Resolve negative end indices against this final spectral axis; keep the
% accompanying wavelength metadata in the same order as the cropped cube.
nBands = size(HC,3);
set.Lrange = resolveIndexRange(set.Lrange,nBands,'Lrange');
bandIndices = set.Lrange(1):set.Lrange(2);
HC = HC(:,:,bandIndices);
if ~isempty(set.wavelength_nm)
    set.wavelength_nm = set.wavelength_nm(bandIndices);
    set.fwhm_nm = set.fwhm_nm(bandIndices);
end
if isfield(set,'wl_compressed') && numel(set.wl_compressed) == nBands
    set.wl_compressed = set.wl_compressed(bandIndices);
end

%use user specified region to re-balance the hc
if ~any(isnan(set.norm_by_ref_region))
    for i = 1:size(HC,3) %per band !
        ref_sign=mean(squeeze(HC(:,set.norm_by_ref_region,i)),2); avg_ref = mean(ref_sign(:));
        HC(:,:,i) = HC(:,:,i) ./ (ref_sign(:) ./ avg_ref);
    end
end

if exist('h'), delete(h); end %#ok<EXIST>

if sum((HC(:) < 0))/numel(HC) > 0.01
    warning('Hypercube contains many negative values, please check input arguments if this was not expected');
end

% Clamp the output and preserve NaN values from earlier processing.
if set.clip(1) > -Inf
    HC(HC < set.clip(1)) = set.clip(1);
end
if set.clip(2) < Inf
    HC(HC > set.clip(2)) = set.clip(2);
end

end %end main function

%create averaged out White/Dark ref
function [I,Ref_raw] = createCorrIm(p,files,set,type)
if nargin < 4; type = 'white'; end

%remove first ref file > always too dark (= cam issue)
files(1) = [];

%create average dark or white ref image
info = imfinfo(fullfile(p,files{1}));
HC = NaN(numel(files),info.Width/set.Xres,info.Height/set.Lres);

%check for I16 image
I = readImage(fullfile(p,files{1}),[set.Lres set.Xres],set.saturation);
isI16 = min(I(:))>2^15; 

for i = 1:numel(files)
    HC(i,:,:) = readImage(fullfile(p,files{i}),[set.Lres set.Xres],set.saturation,isI16,set);
end

avgImageIntensity(:,:,i) = squeeze(mean(HC,2));
avgLineIntensity(:,i) = mean(avgImageIntensity(:,:,i),2);

outlier_idx = isoutlier(avgLineIntensity(:,1));
if sum(outlier_idx) > 0
    warning('Removed reference frames: %s', mat2str(find(outlier_idx).'));
end

Ref_raw = HC(~outlier_idx,:,:);
I = squeeze(mean(HC(~outlier_idx,:,:),1));

if strcmp(type,'dark') && isfield(set,'spectralcalib')
    if isfield(set.spectralcalib,'applyQTapCorr')
        if set.spectralcalib.applyQTapCorr
            I = correctQuadTapEffect(I,set.spectralcalib.quadTapCorrection);
        end
    end
end

end %end createCorrIm

%read image from file (png,tif,tiff) and parse appropriatly
function I = readImage(p,bin,sat,isI16,set)
if nargin < 2, bin = [1 1]; end
if nargin < 3, sat = NaN; end
if nargin < 4, isI16 = false; end
if nargin < 5, set = []; end

[~,~,ext] =fileparts(p);
info=imfinfo(p); I=imread(p)'; %transpose !
switch ext
    case '.png'
        I=bitshift(I, info.SignificantBits-16);
    case {'.tiff','.tif'}
        if isI16,            I = I - 2^15;         end
                       
    otherwise
        error('unknown image type')
end

if ~isempty(set)
    switch set.inputfilter_timing
        case 'pre',    I = applyRawImfilter(I,set);
        otherwise %do nothing
    end
end

%resample & convert to double (otherwise no dividing is possible)
if ~all(bin == [1 1]), I = I(1:bin(2):end,1:bin(1):end); end
I = double(I);
%check for saturation
if ~isnan(sat)
    I(I>=sat) = NaN;
end

end %readImage

%apply any type of filter on input image
function I = applyRawImfilter(I,set)
switch set.inputfilter_type
    case 'none' %do nothing
    case 'median', I = medfilt2(I,set.inputfilter_size);
    case 'gaussian', I = imgaborfilt(I,'FilterSize',set.inputfilter_size);
    otherwise
        error('unknown filter option')
end
end

%correct quadtap effect of Lt365 camerea (< legacy function)
function I = correctQuadTapEffect(I,corrv)
%split I into 4 quadrants (Q1 -- Q4) = (top left, top right, btm lef, btm
%right)

sz = size(I);

if all(sz==[300 360])
    sz(1) = 240;% custom mode as not divided by 2
end
sz = sz/2; %divide by 2!!
I(1:sz(1),1:sz(2))          = I(1:sz(1),1:sz(2))*corrv(1); %Q1
I(1:sz(1),(sz(2)+1):end)    = I(1:sz(1),(sz(2)+1):end)*corrv(2); %Q2 
I((sz(1)+1):end,1:sz(2))    = I((sz(1)+1):end,1:sz(2))*corrv(3); %Q3
I((sz(1)+1):end,(sz(2)+1):end) = I((sz(1)+1):end,(sz(2)+1):end)*corrv(4); %Q4


end

%list all images in a folder and sort correctly
function [files,range] = parseHSIdir(p,ext,bin,range)
if nargin < 3, bin = 1; end
if nargin < 4, range = [1 Inf]; end

% Check folder content and sort by numeric filename component.
D = dir(fullfile(p,['*',ext]));
nms = {D(:).name};
idx = cellfun(@(x) str2double(x(isstrprop(x,'digit'))),nms,'un',false);
[~,sidx] = sort(cell2mat(idx));
files = nms(sidx);

% Yrange is resolved against the available input image count, BEFORE
% Yres sub-sampling and BEFORE constructing HC (where Y is dimension 1).
range = resolveIndexRange(range,numel(files),'Yrange');
files = files(range(1):range(2));
files = files(1:bin:end);
end

% Resolve [first last] against an axis length, allowing negative LAST.
% MATLAB-style relative end: -1 -> n-1 (excludes final element).
function range = resolveIndexRange(range,nAvailable,axisName)
assert(nAvailable >= 1, 'createFXCube:EmptyAxis', ...
    '%s has no samples to select.',axisName);
assert(isreal(range) && numel(range) == 2 && ...
    isfinite(range(1)) && ~isnan(range(2)), ...
    'createFXCube:InvalidRange','%s must be [first last] with a finite first index.',axisName);

range = double(range);
if isinf(range(2))
    assert(range(2) > 0,'createFXCube:InvalidRange', ...
        '%s: only +Inf is supported as an open last index.',axisName);
    range(2) = nAvailable;
elseif range(2) < 0
    range(2) = nAvailable + range(2);
end
range = round(range);
assert(range(1) >= 1 && range(1) <= nAvailable && ...
       range(2) >= range(1), 'createFXCube:InvalidRange', ...
       '%s resolved to [%g %g], invalid for %d available samples.', ...
       axisName,range(1),range(2),nAvailable);
if range(2) > nAvailable
    warning('createFXCube:RangeClipped', ...
        '%s endpoint %d exceeds %d samples; clipping to %d.', ...
        axisName,range(2),nAvailable,nAvailable);
    range(2) = nAvailable;
end
end

%auto select a file if only a folder is provided
function file = auto_fileselect(p)
Dpng = dir(fullfile(p,'*.png'));
Dtiff = dir(fullfile(p,'*.tiff'));
Dtif = dir(fullfile(p,'*.tif'));

D = [Dpng; Dtiff; Dtif];

file = D(1).name; % select first available;

end

function printCorrections(settings,exposureScale,gainScale)
fprintf('\ncreateFXCube acquisition settings and reference scaling\n');
fprintf('Exposure is in XML units. Gain is linear.\n');
fprintf('Each active reference is multiplied by (sample exposure / reference exposure)\n');
fprintf('times (sample gain / reference gain). The sample is used as acquired.\n\n');

labels = {'Sample','Dark','White','DarkW'};
suffixes = {'','D','W','DW'};
active = [true, settings.DIC, settings.WIC, settings.DIC_W];
exposureScale = [1, exposureScale];
gainScale = [1, gainScale];
folders = repmat({''},size(labels));
rowFormat = '%-8s %-23s %-20s %13s %13s %15s  %s\n';
fprintf(rowFormat,'Input','Exposure (source)','Gain (source)', ...
    'Exposure x','Gain x','Total x','Status');
for k = 1:numel(labels)
    input = k;
    status = 'Used';
    if k == 1
        status = 'Sample settings';
    elseif k == 4 && ~active(k) && settings.WIC && settings.DIC
        input = 2;
        status = 'Reuses Dark';
    elseif ~active(k)
        fprintf(rowFormat,labels{k},'-','-','-','-','-','Not used');
        continue
    end

    suffix = suffixes{input};
    exposureField = ['exp',suffix];
    gainField = ['gain',suffix];
    exposure = sprintf('%.9g (%s)',settings.(exposureField), ...
        char(settings.exposureSource.(exposureField)));
    gain = sprintf('%.9g (%s)',settings.(gainField), ...
        char(settings.gainSource.(gainField)));
    folders{k} = settings.(['path',suffix]);
    fprintf(rowFormat,labels{k},exposure,gain, ...
        sprintf('%.9g',exposureScale(input)),sprintf('%.9g',gainScale(input)), ...
        sprintf('%.9g',exposureScale(input)*gainScale(input)),status);
end

fprintf('\nAcquisition folders\n');
for k = 1:numel(labels)
    if ~isempty(folders{k})
        fprintf('  %-8s %s\n',labels{k},folders{k});
    end
end
end

function settings = readAcquisitionSettings(settings)
inputs = {'measurement','path','exp','gain'; 'dark','pathD','expD','gainD'; ...
          'white','pathW','expW','gainW'; 'darkWhite','pathDW','expDW','gainDW'};
for k = 1:size(inputs,1)
    [label,pathField,exposureField,gainField] = inputs{k,:};
    folder = settings.(pathField);
    config = struct();
    if isfolder(folder)
        try
            config = readFXconfig_file(folder);
        catch ME
            warning('createFXCube:ConfigRead','Cannot read FX XML in %s: %s',folder,ME.message);
        end
    end
    settings.config.(label) = config;

    exposure = settings.(exposureField);
    if ~isempty(exposure)
        validateattributes(exposure,{'double'},{'scalar'},'createFXCube',exposureField);
        settings.exposureSource.(exposureField) = "argument";
    elseif isfield(config,'ExposureTime')
        exposure = str2double(string(config.ExposureTime));
        if isscalar(exposure) && isfinite(exposure) && exposure > 0
            settings.(exposureField) = exposure;
            settings.exposureSource.(exposureField) = "XML";
        end
    end

    gain = settings.(gainField);
    if ~isempty(gain)
        validateattributes(gain,{'double'},{'scalar'},'createFXCube',gainField);
        settings.gainSource.(gainField) = "argument";
    elseif isfield(config,'Gain')
        gain = str2double(string(config.Gain));
        if isscalar(gain) && isfinite(gain) && gain > 0
            settings.(gainField) = gain;
            settings.gainSource.(gainField) = "XML";
        end
    end
end

% Missing reference exposures are assumed equal to their target acquisition.
if isempty(settings.exp)
    known = [settings.expD, settings.expW, settings.expDW, 1];
    settings.exp = known(1);
    settings.exposureSource.exp = "assumed";
end
if isempty(settings.expD)
    settings.expD = settings.exp;
    settings.exposureSource.expD = "assumed";
end
if isempty(settings.expW)
    settings.expW = settings.exp;
    settings.exposureSource.expW = "assumed";
end
if isempty(settings.expDW)
    settings.expDW = settings.expW;
    settings.exposureSource.expDW = "assumed";
end

% Missing reference gains are assumed equal to their target acquisition.
if isempty(settings.gain)
    known = [settings.gainD, settings.gainW, settings.gainDW, 1];
    settings.gain = known(1);
    settings.gainSource.gain = "assumed";
end
if isempty(settings.gainD)
    settings.gainD = settings.gain;
    settings.gainSource.gainD = "assumed";
end
if isempty(settings.gainW)
    settings.gainW = settings.gain;
    settings.gainSource.gainW = "assumed";
end
if isempty(settings.gainDW)
    settings.gainDW = settings.gainW;
    settings.gainSource.gainDW = "assumed";
end
end

function [file,wl,fwhm] = loadFXCalibration(file,camera,measurementFolder,nRawBands,step)
if strcmpi(file,"auto")
    if camera == ""
        [ok,folderInfo] = fileattrib(measurementFolder);
        assert(ok,'createFXCube:CalibrationCamera','Cannot resolve folder %s.',measurementFolder);
        cameraPath = folderInfo.Name;
        isFX10 = contains(cameraPath,'FX10','IgnoreCase',true);
        isFX17 = contains(cameraPath,'FX17','IgnoreCase',true);
        assert(xor(isFX10,isFX17),'createFXCube:CalibrationCamera', ...
            'Cannot identify a unique FX10 or FX17 camera from %s. Specify camera explicitly.',cameraPath);
        if isFX10
            camera = "FX10";
        else
            camera = "FX17";
        end
    end
    file = camera;
end
if any(strcmpi(file,["FX10","FX17"]))
    file = upper(file);
else
    assert(isfile(file),'createFXCube:CalibrationFile','Calibration file not found: %s.',file);
end
cal = read_FXcalibFile(char(file));
assert(isfield(cal,'wavelength_nm') && isfield(cal,'fwhm_nm'), ...
    'createHCube:CalibrationFields','Calibration must contain wavelength_nm and fwhm_nm.');
assert(numel(cal.wavelength_nm) == nRawBands && numel(cal.fwhm_nm) == nRawBands, ...
    'createHCube:CalibrationBandCount', ...
    'Calibration has %d wavelengths and %d FWHM values, but the input frames have %d spectral rows.', ...
    numel(cal.wavelength_nm),numel(cal.fwhm_nm),nRawBands);
wl = cal.wavelength_nm(:);
fwhm = cal.fwhm_nm(:);
wl = wl(1:step:end);
fwhm = fwhm(1:step:end);
end

function mustBeFolderOrEmpty(value)
assert(value == "" || isfolder(value),'createHCube:InvalidFolder', ...
    'Folder does not exist: %s.',value);
end

function mustHaveElements(value,count)
assert(numel(value) == count,'createHCube:InvalidLength', ...
    'Expected %d elements.',count);
end

function settings = resolveFiles(settings)
filterspec = {'*.png;*.tiff;*.tif'};
% check if file & path are empty, if so, open a prompt
%% data
if isempty(settings.path) %no path selected
    [settings.file, settings.path] = ...
        uigetfile(filterspec,'select an image in a data folder');
else %path selected
    if isempty(settings.file) %no filename, auto select
        settings.file = auto_fileselect(settings.path);
    else %do nothing as file & path are selected
    end
end

if ~isempty(settings.file) && any(settings.file) ~= 0 %#ok<COMPNOP>
    [~,~,settings.fileextension] = fileparts(settings.file);
end

if isequal(settings.file,0), return; end

%%  dark ref
if settings.autoref && isempty(settings.pathD)
    settings.pathD = find_autoreffolder(settings.path,'DarkRef');
end

if ~isempty(settings.pathD), settings.DIC = true; end

if settings.DIC
    if isempty(settings.pathD) % no path selected
        [settings.fileD, settings.pathD] = ...
            uigetfile(filterspec,'select an image in a dark ref folder');

    else % path selected
        if isempty(settings.fileD) %no filename, auto select
            settings.fileD = auto_fileselect(settings.pathD);
        else %do nothing as file & path are selected
        end
    end
end

if settings.DIC && ~isempty(settings.fileD) && any(settings.fileD ~= 0)
    [~,~,settings.fileDextension] = fileparts(settings.fileD);
end

%% White ref

if settings.autoref && isempty(settings.pathW)
    settings.pathW = find_autoreffolder(settings.path,'WhiteRef');
end

if ~isempty(settings.pathW), settings.WIC = true; end

if settings.WIC
    if isempty(settings.pathW) % no path selected
        [settings.fileW, settings.pathW] = ...
            uigetfile(filterspec,'select an image in a white ref folder');

    else % path selected
        if isempty(settings.fileW) %no filename, auto select
            settings.fileW = auto_fileselect(settings.pathW);
        else %do nothing as file & path are selected
        end
    end
end

if settings.WIC && ~isempty(settings.fileW) && any(settings.fileW ~= 0)
    [~,~,settings.fileWextension] = fileparts(settings.fileW);
end

%% Dark ref custom to Whiteref
if ~isempty(settings.pathDW), settings.DIC_W = true; 
else
    settings.DIC_W = false;
end

if settings.DIC_W
    if isempty(settings.pathDW) % no path selected
        [settings.fileDW, settings.pathDW] = ...
            uigetfile(filterspec,'select an image in a dark ref folder');

    else % path selected
        if isempty(settings.fileDW) %no filename, auto select
            settings.fileDW = auto_fileselect(settings.pathDW);
        else %do nothing as file & path are selected
        end
    end
end

if settings.DIC_W && ~isempty(settings.fileDW) && any(settings.fileDW ~= 0)
    [~,~,settings.fileDWextension] = fileparts(settings.fileDW);
end

end

function pathfound = find_autoreffolder(path,query)

path = regexprep(char(path),'[\\/]+$','');
parent = fileparts(path);
if isempty(parent), parent = pwd; end
D = dir(fullfile(parent,[query,'*']));
D = D([D.isdir]);
if isempty(D)
    error('createHCube:MissingReference','No %s folder found in %s.',query,parent);
end

if numel(D) > 1
    warning(['found multiple ',query,' in root folder of data. Using first available'])
end

pathfound = fullfile(D(1).folder,D(1).name);


end %find_autoreffolder


% function opt_out = set_opt(varargin)
% %helper function to set default values for opt structure that can be used
% %for passing custom parameter values to functions
% %
% % function call
% % opt_out = set_opt(opt_in,arg1,arg2,...argN)
% % opt_out = set_opt(arg1,arg2,...argN)
% %
% % opt_***:  structure containing param / value combo's. If opt is passed as
% %           first input argument, new param / value combo's are added to it
% %           and returned in opt_out
% % arg*:     cells, containing 2 elements: {Name,Value}
% %                 -Name: String, name of the parameter (no white spaces !)
% %                 -Value: any format, value associated with 'Name'
% %
% % This function checks if a specified field is already present in opt_out:
% %     - if not: add it, using specified value
% %     - if yes: do not overwrite
% %
% % 19/1/2022 - niels.wouters@kuleuven.be
% %
% 
% if isstruct(varargin{1})
%     opt_out = varargin{1};
%     varargin = varargin(2:end);
% else
%     opt_out = struct;
% end
% 
% for i = 1:numel(varargin)
%     if ~isfield(opt_out,varargin{i}{1})
%         opt_out = setfield(opt_out,varargin{i}{1},varargin{i}{2}); %#ok<SFLD>
%     end
% end
% 
% end
