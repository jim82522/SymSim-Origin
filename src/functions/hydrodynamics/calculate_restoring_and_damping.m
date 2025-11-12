function [f_b,f_rad] = calculate_restoring_and_damping(x,x_dot,BEM)
%% CALCULATE_RESTORING_AND_DAMPING Calculates the coupled restoring and damping forces 
K = BEM.K;
C = BEM.C;
f_b = -K*x;
f_rad = -C*x_dot;
end