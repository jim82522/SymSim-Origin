function [Sw,Aw] = calculate_irregular_spectra(w_wave,h_wave,w_spectrum,w_delta)
%% CALCULATE_IRREGULAR_SPECTRA Calculates an irregular wave excitation force using BS spectrum
% Calculate spectrum and phase
Sw = (5/16)*(w_wave^4./w_spectrum.^5)*h_wave^2.*exp(-1.25*(w_wave^4./w_spectrum.^4));
Aw = sqrt(2*Sw*w_delta);