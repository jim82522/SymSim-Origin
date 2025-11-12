function Fex_irreg = excitation_force_irregular_series_3DOF(t,w_wave,h_wave,w_spectrum,w_delta,w_BEM,phase,F11_vector_re,F11_vector_im,F33_vector_re,F33_vector_im,F55_vector_re,F55_vector_im)
%% EXCITATION_FORCE_IRREGULAR_SERIES_3DOF Calculates an irregular wave excitation force using BS spectrum
% Calculate spectrum and phase
Sw = (5/16)*(w_wave^4./w_spectrum.^5)*h_wave^2.*exp(-1.25*(w_wave^4./w_spectrum.^4));
Aw = sqrt(2*Sw*w_delta);
% Interpolate the force vectors
F11_vector_re_I = interp1(w_BEM,F11_vector_re,w_spectrum);
F11_vector_im_I = interp1(w_BEM,F11_vector_im,w_spectrum);
F33_vector_re_I = interp1(w_BEM,F33_vector_re,w_spectrum);
F33_vector_im_I = interp1(w_BEM,F33_vector_im,w_spectrum);
F55_vector_re_I = interp1(w_BEM,F55_vector_re,w_spectrum);
F55_vector_im_I = interp1(w_BEM,F55_vector_im,w_spectrum);
% Calculate excitation force
F11_irreg_All = zeros(length(w_spectrum),length(t));
F33_irreg_All = zeros(length(w_spectrum),length(t));
F55_irreg_All = zeros(length(w_spectrum),length(t));
for i = 1:length(w_spectrum)
    F11_irreg_All(i,:) = Aw(i)*(F11_vector_re_I(i).*cos(w_spectrum(i)*t+phase(i)) - F11_vector_im_I(i).*sin(w_spectrum(i)*t+phase(i)));
    F33_irreg_All(i,:) = Aw(i)*(F33_vector_re_I(i).*cos(w_spectrum(i)*t+phase(i)) - F33_vector_im_I(i).*sin(w_spectrum(i)*t+phase(i)));
    F55_irreg_All(i,:) = Aw(i)*(F55_vector_re_I(i).*cos(w_spectrum(i)*t+phase(i)) - F55_vector_im_I(i).*sin(w_spectrum(i)*t+phase(i)));
end
F11_irreg = sum(F11_irreg_All,1);
F33_irreg = sum(F33_irreg_All,1);
F55_irreg = sum(F55_irreg_All,1);
Fex_irreg = [F11_irreg;F33_irreg;F55_irreg];
end