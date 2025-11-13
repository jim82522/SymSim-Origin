function Fex_irreg = excitation_force_irregular_3DOF(t,w_wave,h_wave,w_spectrum,w_delta,w_BEM,phase,F11_vector_re,F11_vector_im,F33_vector_re,F33_vector_im,F55_vector_re,F55_vector_im)
%% EXCITATION_FORCE_IRREGULAR_3DOF Calculates an irregular wave excitation force using BS spectrum
% Sign/phase convention:
% For each frequency ω_j, AQWA provides Fexc(ω_j) = Fre + i*Fim.
% The synthesized irregular force uses per-frequency random phase φ_j and
% amplitude A_j = sqrt(2 * S(ω_j) * Δω), giving:
%   Re{ A_j * Fexc(ω_j) * e^(i*(ω_j*t + φ_j)) }
% = A_j * [ Fre*cos(ω_j*t + φ_j) − Fim*sin(ω_j*t + φ_j) ].
% Here the Bretschneider spectrum S(ω) correctly scales with Hs^2 (h_wave^2).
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
F11_irreg_All = zeros(length(w_spectrum),1);
F33_irreg_All = zeros(length(w_spectrum),1);
F55_irreg_All = zeros(length(w_spectrum),1);
for i = 1:length(w_spectrum)
    F11_irreg_All(i) = Aw(i)*(F11_vector_re_I(i).*cos(w_spectrum(i)*t+phase(i)) - F11_vector_im_I(i).*sin(w_spectrum(i)*t+phase(i)));
    F33_irreg_All(i) = Aw(i)*(F33_vector_re_I(i).*cos(w_spectrum(i)*t+phase(i)) - F33_vector_im_I(i).*sin(w_spectrum(i)*t+phase(i)));
    F55_irreg_All(i) = Aw(i)*(F55_vector_re_I(i).*cos(w_spectrum(i)*t+phase(i)) - F55_vector_im_I(i).*sin(w_spectrum(i)*t+phase(i)));
end
F11_irreg = sum(F11_irreg_All);
F33_irreg = sum(F33_irreg_All);
F55_irreg = sum(F55_irreg_All);
Fex_irreg = [F11_irreg;F33_irreg;F55_irreg];
end