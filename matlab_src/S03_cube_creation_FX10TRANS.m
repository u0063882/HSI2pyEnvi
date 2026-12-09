addpath(genpath('C:\Users\u0063882\OneDrive - KU Leuven\Software\Matlab\MeBioS_hyperspectral_Toolbox'));
mebiosENVI = 'C:\Users\u0063882\OneDrive - KU Leuven\Software\Matlab\MeBioS_hyperspectral_Toolbox\ENVI';
rmpath(mebiosENVI)
%%
root = "D:\MOBA\MOBA_F10X_TRANSMITTANCE_4COLS\FX10";

[Tref,unmatched] = matchFXReferences(root,...
    "TakeClosestRefInTime",true,...
    "excludeRefs",["Testei"],...
    excludeMeasurements=["test", "repeat"]);

%% load white refs and deduces are reference spectra from them
refs = MOBA_inspectBareLineLights(root, ["WhiteRef_GROEN14_2018253555", "WhiteRef_GROEN14_2018527854"], camera="FX10");
%% select
pickthisone = 1; %chosen from graph in previous section
[response, responseWL, validResponse] = MOBA_createTransmissionNormalization( ...
    refs, pickthisone, "norm2peak", false);
refIdx = find(arrayfun(@(r) any(r.stripeIndices == pickthisone), refs), 1);
refInfo = refs(refIdx).info;
%% check the white ref line S2N statistics
[stats, bands, fig] = MOBA_analyzeBareLineLightSNR(refs, pickthisone, ...
    MinWhiteSNR=10, MinDarkSNR=10, MinRunBands=3);
disp(bands)
%% check info content of sample file itself, the variation
idx = 1;   %pick a file
pathMeasurement = fullfile(root,Tref.Measurement{idx});
[stats,bands,fig] = analyzeFXDarkRatio(pathMeasurement, ...
    camera="FX10", Mask=@segmentEggMask, MaskWavelength=820);
%% based on two previous cells, select the cutouft wl from this analysis
valid_Lrange_n = [525 970];
%% create a hypercube for FX10 transmittance data
datatype = "int16"; % "int16" or "single"
XRANGE = [170 600]; YRANGE = [5 -50];
applySavgol = true; FrameLen = 11; degr = 2;

keepBands = find(responseWL >= valid_Lrange_n(1) & ...
    responseWL <= valid_Lrange_n(2));
LRANGE = [keepBands(1) keepBands(end)];
responseDN = reshape(response(keepBands), 1, 1, []);


for i = 1:size(Tref,1)
    % build all paths
    pathMeasurement = fullfile(root,Tref.Measurement{i});
    pathDark = fullfile(root,Tref.DarkRefs{i});

    [HC,info] = createFXCube(pathMeasurement, ...
        pathD=pathDark, pathW="", ...
        calibrationfile="auto", ...
        Xrange=XRANGE,...
        Yrange=YRANGE,...
        Lrange=LRANGE,...
        clip=[-2 Inf]);

    % Scale the dark-subtracted bare-light DN to the sample settings.
    responseScale = (info.exp/refInfo.exp) * (info.gain/refInfo.gain);
    HC = HC ./ (responseDN .* responseScale); % Fraction of bare-light signal.


    if applySavgol
        HC = smoothdata(HC, 3, "sgolay", FrameLen, Degree=degr);
    end
    if datatype == "int16"
        info.reflectance_scale_factor = 1e7;
        info.data_ignore_value = -32768;
        valid = isfinite(HC);
        HC = round(HC .* info.reflectance_scale_factor);

        clipped = valid & (HC < -32767 | HC > 32767);
        nClipped = nnz(clipped);
        if nClipped > 0
            warning('Clipped %d pixel-band values to the int16 range at scale 1e4.', ...
                nClipped);
            HC(clipped) = min(max(HC(clipped), -32767), 32767);
        end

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
D = dir(".\FX10_VISNIR_TRANSMITTANCE\*.hdr");

for i = 1:numel(D)
        name = fullfile(D(i).folder,D(i).name);
[HC,wl,rgb] = FXreadEnvi(name);
end
%% MOVE DIRTY EGGS TO DIRTY EGGS FOLDER
%% PCA deconstruction
result = MOBA_eggPCA(HC, wl, Normalize=true);
%% Move dirty egg cubes
names = ["GROEN140", "GROEN130", "BLAUW130", "BLAUW140"];
destination = fullfile(pwd, "FX10_VISNIR_TRANSMITTANCE_DIRTY");

if ~isfolder(destination)
    mkdir(destination);
end

for name = names
    files = name + [".dat", ".hdr"];
    sources = fullfile(pwd, files);
    targets = fullfile(destination, files);

    if ~all(isfile(sources))
        warning('Skipping %s because its .dat or .hdr file is missing.', name);
        continue
    end
    for k = 1:numel(files)
        movefile(sources(k), targets(k));
    end
end
%% read ENVI cubes and save brightness-corrected RGB
destination = fullfile(pwd, "FX10_VISNIR_TRANSMITTANCE");
[RGB,rgbCollage,HCCollage,wlCollage] = MOBA_produceRGBs(destination, ...
    MakeHCCollage=true, Save=true,useOnly=["BLAUW","BRUIN","GROEN","WIT"]);
%%
exploreHC3(HCCollage,wlCollage)
%% open HCCollage in exploreHC3, select regions - 1 per egg class - and export
nms = ["BLAUW","BRUIN","GROEN","WIT"];
normSpectra = true;

for i = 1:numel(nms)
    tmp = exploreHC3_regions.Selections(i).Cube;
    if normSpectra
        spectra =  100*normHC(tmp.PixelSpectra);
    else
        spectra = 100*tmp.PixelSpectra;
    end


    DBi = SpectralDataset(spectra,tmp.Wavelength,"",nms(i));

    if i == 1
        DBL = DBi;
    else
        DBL = cat(1,DBL,DBi);
    end
end

classcol = {
    {'BLAUW'; 'BRUIN'; 'GROEN'; 'WIT'}, ...
    [0.00 0.35 0.75;   % blauw
    0.55 0.30 0.12;   % bruin
    0.12 0.55 0.25;   % groen
    0.45 0.45 0.45]   % wit, weergegeven in grijs
    };

plotDatabase(DBL, 'classcol', classcol);
ylabel('transmittance [% of direct source]')
% ylim([0 .8])
h = legend; h.Location = "northeast";