%% Generate matlabfunctions for regular and irregular wave excitation

clear; clc;
%% Create symbolic variables

syms F11_re F11_im F33_re F33_im F55_re F55_im real  % BEM parameters
syms w_wave h_wave t % wave parameters and time
%% Format excitation coefficient vectors

Fex_re = [F11_re; F33_re; F55_re];
Fex_im = [F11_im; F33_im; F55_im];
%% Regular wave excitation

Fex_reg = sym(zeros(3,1)); 
Fex_reg_1 = (h_wave/2)*((cos(w_wave*t)*Fex_re)-(sin(w_wave*t)*Fex_im));

Fex_reg(1:3) = Fex_reg_1

matlabFunction(Fex_reg,'File','excitation_force_regular_3DOF','Vars',symvar(Fex_reg));