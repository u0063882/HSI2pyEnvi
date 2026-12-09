function out = read_FXcalibFile(path)
% read calibration file from specim FX camera, containing wavelength info
% out = read_FXcalibFile(path)

switch path
    case 'FX10'
        path = "C:\Users\u0063882\OneDrive - KU Leuven\Software\Labview\Hyper- and multispectral\mebios_hyperspectral_lab_setup\mebios_hyperspectral_lab_setup\FX10 Camera\Calibrations\wlcal2b_3210322.wls";
    case 'FX17'
        path =  "C:\Users\u0063882\OneDrive - KU Leuven\Software\Labview\Hyper- and multispectral\mebios_hyperspectral_lab_setup\mebios_hyperspectral_lab_setup\FX17 Camera\Calibrations\wlcal1b.wls";
    otherwise
end

T = textread(path);

out = struct;
out.wavelength_nm = T(:,1);
out.fwhm_nm = T(:,2);