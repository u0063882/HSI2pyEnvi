function [HC,wl,rgb] = FXreadEnvi(name)
%FXREADENVI Read an ENVI header and decode the stored hyperspectral cube.
%   [HC,wl] = FXreadEnvi("sample.hdr") returns the scaled single cube and
%   its wavelength vector. [HC,wl,rgb] also renders RGB with HC2rgb.
%   Reads the scale and ignore value from ENVI fields or the description.
%   A missing scale defaults to 1.

arguments
    name (1,1) string {mustBeFile}
end

hc = imhypercube(name);
wl = hc.Wavelength;
raw = gather(hc);
hdr = fileread(name);
scale = headerNumber(hdr,'reflectance scale factor','reflectance_scale_factor',1);
if ~isfinite(scale) || scale <= 0
    error('FXreadEnvi:InvalidScale','Invalid reflectance scale factor in %s.',name);
end

defaultIgnore = NaN;
if isa(raw,'int16') && scale ~= 1
    defaultIgnore = -32768;
end
ignore = headerNumber(hdr,'data ignore value','data_ignore_value',defaultIgnore);
HC = single(raw);
HC(HC == ignore) = NaN;
HC = HC ./ scale;

if nargout >= 3
    rgb = HC2rgb(HC,wl,'v');
end
end

function value = headerNumber(hdr,headerKey,descriptionKey,default)
pattern = ['(?mi)^[ \t]*',headerKey,'[ \t]*=[ \t]*([^\s|}]+)'];
token = regexp(hdr,pattern,'tokens','once');
if isempty(token)
    pattern = ['(?i)\<',descriptionKey,'[ \t]*:[ \t]*([^|\s}]+)'];
    token = regexp(hdr,pattern,'tokens','once');
end
value = default;
if ~isempty(token)
    value = str2double(token{1});
end
end
