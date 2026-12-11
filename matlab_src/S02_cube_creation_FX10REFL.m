addpath(genpath('C:\Users\u0063882\OneDrive - KU Leuven\Software\Matlab\MeBioS_hyperspectral_Toolbox'));
mebiosENVI = 'C:\Users\u0063882\OneDrive - KU Leuven\Software\Matlab\MeBioS_hyperspectral_Toolbox\ENVI';
rmpath(mebiosENVI)
%%
root = "D:\MOBA\MOBA_F10X_REFLECTANCE_4COLS\FX10";

[Tref,unmatched] = matchFXReferences(root,...
    "TakeClosestRefInTime",true,...
    "excludeRefs",["Testei"],...
     excludeMeasurements=["test", "repeat"]);

%% test refs for similarity, eg. for FX10 we have different intensities of thr ref board
% so make sure we use consistent refs, use "excludeRefs" argument in
% matchFXReferences if need be
% R1 = createHCube(fullfile(root,"WhiteRef_Testei_1213433328"));
% R2 = createHCube(fullfile(root,"WhiteRef_WIT3_1316374805"));
% exploreHC({R1,R2})
%% create a hypercube for FX10 reflectance data
datatype = "int16"; % "int16" or "single"
XRANGE = [250 750];
applySavgol = true;
FrameLen = 11; degr = 2;

for i = 1:size(Tref,1)
    % build all paths
    pathMeasurement = fullfile(root,Tref.Measurement{i});
    pathDark = fullfile(root,Tref.DarkRefs{i});
    pathWhite = fullfile(root,Tref.WhiteRefs{i});

    [HC,info] = createFXCube(pathMeasurement, ...
        pathD=pathDark, pathW=pathWhite, ...
        calibrationfile="auto", Xrange=XRANGE,...
        clip=[-2 Inf]);

    if applySavgol
        HC = smoothdata(HC, 3, "sgolay", FrameLen, Degree=degr);
    end

    if datatype == "int16"
        info.reflectance_scale_factor = 1e4;
        info.data_ignore_value = -32768;
        valid = isfinite(HC);
        HC = round(HC .* info.reflectance_scale_factor);

        assert(all(HC(valid) >= -32767 & HC(valid) <= 32767), ...
            'Reflectance exceeds the int16 range at scale 1e4.');
        HC(~valid) = info.data_ignore_value;
        HC = int16(HC);
    else
        info.reflectance_scale_factor = 1;
        info.data_ignore_value = NaN;
        HC = single(HC);
    end

    enviwrite(HC2hypercube(HC,info),Tref.Measurement{i},DataType=datatype);
end
%% TEST READ ALL DATA
D = dir(".\FX10_VISNIR_REFLECTANCE\*.hdr");
for i = 1:numel(D)
    name = fullfile(D(i).folder,D(i).name);
    hc = imhypercube(name);

    hdr = fileread(name);
    description = regexp(hdr, ...
        '(?mi)^[ \t]*description[ \t]*=[ \t]*\{([^}]*)\}', 'tokens', 'once');

    token = regexp(description{1}, ...
        '(?:^|\|)\s*reflectance_scale_factor:\s*([^|\s]+)', 'tokens', 'once');

    scale = str2double(token{1});

    description = string(hc.Metadata.Description);
    scale = str2double(extractBefore( ...
        extractAfter(description, "reflectance_scale_factor: ") + " |", " |"));
    HC = single(hc.gather)/scale; wl = hc.Wavelength;

    rgb = HC2rgb_usingspectralsensitivity(HC,wl,"D65");
end

%% read ENVI cubes and save brightness-corrected RGB
[RGB,rgbCollage,HCCollage,wlCollage] = MOBA_produceRGBs(pwd, ...
    MakeHCCollage=true, Save=false,useOnly=["BLAUW","BRUIN","GROEN","WIT"]);
%%
hc = imhypercube(".\Collages\HC_FX10_Refl_collage_4x4.dat");
HCCollage = single(hc.gather); wlCollage = hc.Wavelength;
exploreHC3(HCCollage,wlCollage)
%% open HCCollage in exploreHC3, select regions - 1 per egg class - and export
nms = ["BLAUW","BRUIN","GROEN","WIT"];
normSpectra = true;

for i = 1:numel(nms)
    tmp = exploreHC3_regions.Selections(i).Cube;
    if normSpectra
        spectra = normHC(tmp.PixelSpectra,alpha=1);
    else
        spectra = tmp.PixelSpectra;
    end

    DBi = SpectralDataset(1e4*spectra,tmp.Wavelength,"",nms(i));

    if i == 1
        DBL = DBi;
    else
        DBL = cat(1,DBL,DBi);
    end
end

%%
classcol = {
    {'BLAUW'; 'BRUIN'; 'GROEN'; 'WIT'}, ...
    [0.00 0.35 0.75;   % blauw
     0.55 0.30 0.12;   % bruin
     0.12 0.55 0.25;   % groen
     0.45 0.45 0.45]   % wit, weergegeven in grijs
};

plotDatabase(DBL, 'classcol', classcol);