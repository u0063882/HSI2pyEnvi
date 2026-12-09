function [refs,fig] = MOBA_inspectBareLineLights(root,whiteRefs,options)
%MOBA_INSPECTBARELINELIGHTS Compare bare line-light captures from one FX camera.
%   [refs,fig] = MOBA_inspectBareLineLights(root, ["WhiteRef_1","WhiteRef_2"], ...
%       camera="FX17", darkRefs=["DarkRef_1","DarkRef_2"]);
%
%   Folder names are relative to root. By default, match darks by XML
%   settings. Supply darkRefs to override matching with a shared dark
%   or one per capture. Use darkRefs="" to inspect without subtraction.
%   refs(k).spectra has one column per stripe, in camera counts.
%   refs(k).referenceSpectrum is the peak-normalized mean stripe spectrum.
%   Use a plotted index with MOBA_createTransmissionNormalization.
%   MinPeakHeight is in camera counts above the spatial baseline.

arguments
    root (1,1) string {mustBeFolder}
    whiteRefs (1,:) string
    options.camera (1,1) string {mustBeMember(options.camera,["","FX10","FX17"])} = ""
    options.calibrationfile (1,1) string = "auto"
    options.darkRefs (1,:) string = strings(1,0)
    options.MinPeakHeight (1,1) double {mustBeFinite,mustBeNonnegative} = 200
    options.HalfWidth (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative} = 1
    options.dofig (1,1) logical = true
end

n = numel(whiteRefs);
assert(n >= 1 && all(strlength(whiteRefs) > 0), 'Supply at least one white reference folder.');
assert(any(numel(options.darkRefs) == [0 1 n]), ...
    'Supply one shared dark reference or one dark reference per capture.');

darkRefs = options.darkRefs;
if isempty(darkRefs)
    matches = matchFXReferences(root,MeasurementFolders=whiteRefs,excludeRefs="WhiteRef");
    darkRefs = strings(size(whiteRefs));
    for k = 1:n
        row = find(matches.Measurement == whiteRefs(k),1);
        candidates = matches.DarkRefs{row};
        if isempty(candidates)
            warning('MOBA:NoMatchingDark', ...
                'No compatible dark for %s (%s). Inspecting without dark subtraction.', ...
                whiteRefs(k),matches.XMLStatus(row));
        else
            darkRefs(k) = candidates(1);
        end
    end
elseif isscalar(darkRefs)
    darkRefs = repmat(darkRefs,size(whiteRefs));
end

nextIndex = 1;
for k = 1:n
    pathDark = "";
    if strlength(darkRefs(k)) > 0
        pathDark = fullfile(root,darkRefs(k));
    end

    [W,info] = createFXCube(fullfile(root,whiteRefs(k)), ...
        calibrationfile=options.calibrationfile, camera=options.camera, ...
        pathD=pathDark, autoref=false);
    % Average scan lines. The result is sensor columns by wavelengths.
    imageMean = reshape(mean(W,1,'omitnan'),size(W,2),size(W,3));
    clear W
    wl = info.wavelength_nm(:);
    assert(numel(wl) == size(imageMean,2), ...
        'Expected one calibrated wavelength per band in %s.',whiteRefs(k));

    % Use up to five bright bands so a single noisy band cannot set the profile.
    bandMax = max(imageMean,[],1,'omitnan');
    validBands = find(isfinite(bandMax));
    assert(~isempty(validBands), 'No finite band in %s.',whiteRefs(k));
    [~,order] = sort(bandMax(validBands),'descend');
    profileBands = validBands(order(1:min(5,numel(order))));
    profile = mean(imageMean(:,profileBands),2,'omitnan');
    baseline = median(profile(isfinite(profile)));
    profile = profile - baseline;
    detectionProfile = profile;
    detectionProfile(~isfinite(detectionProfile)) = -Inf;

    % Pad so a stripe centered at the first or last column can be detected.
    [~,locations] = findpeaks([-Inf; detectionProfile; -Inf], ...
        'MinPeakHeight',options.MinPeakHeight, ...
        'MinPeakDistance',2*options.HalfWidth + 1);
    columns = locations - 1;
    spectra = nan(numel(wl),numel(columns));
    for j = 1:numel(columns)
        first = max(1,columns(j)-options.HalfWidth);
        last = min(size(imageMean,1),columns(j)+options.HalfWidth);
        spectra(:,j) = mean(imageMean(first:last,:),1,'omitnan').';
    end

    stripeIndices = nextIndex + (0:numel(columns)-1);
    nextIndex = nextIndex + numel(columns);
    meanIndex = [];
    referenceSpectrum = nan(size(wl));
    if isempty(columns)
        warning('MOBA:NoLightStripe','No stripe met MinPeakHeight in %s.',whiteRefs(k));
    else
        referenceSpectrum = peakNormalize(mean(spectra,2,'omitnan'));
        if numel(columns) > 1
            meanIndex = nextIndex;
            nextIndex = nextIndex + 1;
        end
    end

    refs(k) = struct('name',whiteRefs(k),'wavelength_nm',wl, ...
        'columns',columns,'profile',profile,'spectra',spectra, ...
        'referenceSpectrum',referenceSpectrum,'stripeIndices',stripeIndices, ...
        'meanIndex',meanIndex,'info',info); %#ok<AGROW>
end

fig = [];
if options.dofig
    fig = figure('Name','Bare line lights','Color','w');
    tiles = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
    axProfile = nexttile(tiles,[1 2]);
    axShape = nexttile(tiles);
    axCounts = nexttile(tiles);
    % Use the same color and index wherever a spectrum is displayed.
    palette = [0.08 0.45 0.58; 0.84 0.37 0.07; 0.48 0.28 0.63; ...
               0.22 0.55 0.32; 0.73 0.23 0.48; 0.43 0.35 0.22];
    colors = palette(mod(0:nextIndex-2,size(palette,1))+1,:);
    profileColors = parula(n+2);
    hold(axProfile,'on')
    hold(axShape,'on')
    hold(axCounts,'on')
    for k = 1:n
        ref = refs(k);
        plot(axProfile,ref.profile,'Color',profileColors(k+1,:),'DisplayName',ref.name);
        for j = 1:numel(ref.columns)
            idx = ref.stripeIndices(j);
            color = colors(idx,:);
            label = sprintf('[%d] %s | col %d',idx,ref.name,ref.columns(j));
            plot(axProfile,ref.columns(j),ref.profile(ref.columns(j)),'o', ...
                'Color',color,'MarkerFaceColor',color,'HandleVisibility','off');
            text(axProfile,ref.columns(j),ref.profile(ref.columns(j)), ...
                sprintf('  [%d]',idx),'Color',color,'VerticalAlignment','bottom');
            plot(axCounts,ref.wavelength_nm,ref.spectra(:,j), ...
                'Color',color,'LineWidth',1.2,'DisplayName',label);
            plot(axShape,ref.wavelength_nm,peakNormalize(ref.spectra(:,j)), ...
                'Color',color,'LineWidth',1.2,'DisplayName',label);
        end
        if ~isempty(ref.meanIndex)
            idx = ref.meanIndex;
            plot(axShape,ref.wavelength_nm,ref.referenceSpectrum,'--', ...
                'Color',colors(idx,:),'LineWidth',1.8, ...
                'DisplayName',sprintf('[%d] %s | mean',idx,ref.name));
        end
    end
    yline(axProfile,options.MinPeakHeight,':','Detection threshold', ...
        'HandleVisibility','off');
    title(axProfile,'Illuminated stripes')
    xlabel(axProfile,'Sensor column (px)')
    ylabel(axProfile,'Counts above spatial baseline')
    title(axShape,'Spectral shape')
    ylabel(axShape,'Peak-normalized counts')
    title(axCounts,'Individual stripe spectra')
    ylabel(axCounts,'Camera counts')
    xlabel(axShape,'Wavelength (nm)')
    xlabel(axCounts,'Wavelength (nm)')
    linkaxes([axShape axCounts],'x')
    grid(axProfile,'on')
    grid(axShape,'on')
    grid(axCounts,'on')
    legend(axProfile,'Location','best','Interpreter','none')
    if any(arrayfun(@(ref) ~isempty(ref.columns),refs))
        legend(axShape,'Location','southoutside','Interpreter','none')
        legend(axCounts,'Location','southoutside','Interpreter','none')
    end
end
end

function spectrum = peakNormalize(spectrum)
peak = max(spectrum,[],'omitnan');
if isfinite(peak) && peak > 0
    spectrum = spectrum ./ peak;
else
    spectrum(:) = NaN;
end
end
