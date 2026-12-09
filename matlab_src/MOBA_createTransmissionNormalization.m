function [response,wl,valid,fig] = MOBA_createTransmissionNormalization(refs,index,options)
%MOBA_CREATETRANSMISSIONNORMALIZATION Select a numbered bare-light spectrum.
%   [response,wl,valid] = MOBA_createTransmissionNormalization(refs,3)
%   returns the peak-normalized divisor on its native wavelength grid.
%   Bands at or below MinResponse are NaN in response. Divide a
%   dark-corrected cube by reshape(response,1,1,[]) after checking that its
%   wavelengths match wl.

arguments
    refs (1,:) struct
    index (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.MinResponse (1,1) double {mustBeInRange(options.MinResponse,0,1,'exclude-upper')} = 0.01
    options.dofig (1,1) logical = true
    options.norm2peak = false;
end

spectrum = [];
for k = 1:numel(refs)
    ref = refs(k);
    stripe = find(ref.stripeIndices == index,1);
    if ~isempty(stripe)
        spectrum = ref.spectra(:,stripe);
        label = sprintf('[%d] %s | col %d',index,ref.name,ref.columns(stripe));
    elseif isequal(ref.meanIndex,index)
        spectrum = ref.referenceSpectrum;
        label = sprintf('[%d] %s | mean',index,ref.name);
    else
        continue
    end
    wl = ref.wavelength_nm(:);
    break
end
assert(~isempty(spectrum),'Index %d is missing. Use an index shown by MOBA_inspectBareLineLights.',index);

spectrum(~isfinite(spectrum)) = NaN;
peak = max(spectrum,[],'omitnan');
assert(isfinite(peak) && peak > 0,'Spectrum %d has no positive finite peak.',index);
if options.norm2peak
    normalized = spectrum ./ peak;
    valid = normalized > options.MinResponse;
    response = normalized;
else
    response = spectrum;
    normalized = response;
    valid = response > 0 & response < 4090;
end
response(~valid) = NaN;

fig = [];
if options.dofig
    fig = figure('Name','Transmission normalization','Color','w');
    ax = axes(fig);
    hold(ax,'on')
    plot(ax,wl,normalized,'Color',[0.68 0.68 0.68],'DisplayName','Selected response');
    plot(ax,wl,response,'Color',[0.08 0.45 0.58],'LineWidth',1.8, ...
        'DisplayName','Usable divisor');
    yline(ax,options.MinResponse,':','Minimum response','HandleVisibility','off');
    title(ax,label,'Interpreter','none')
    xlabel(ax,'Wavelength (nm)')
    ylabel(ax,'Relative response')
    legend(ax,'Location','best')
    grid(ax,'on')
end
end
