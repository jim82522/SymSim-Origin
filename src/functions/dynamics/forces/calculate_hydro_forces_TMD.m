function [hydroForces] = calculate_hydro_forces_TMD(x, BEM)
%  CALCULATE_HYDRO_FORCES_TMD Brief summary of this function.
% 
% Detailed explanation of this function.
%% Unpack the body struct()
K = BEM.K;
K11 = K.K11;     
K33 = K.K33;     
K55 = K.K55;
A = BEM.A;
A11 = A.A11;     
A33 = A.A33;     
A55 = A.A55; 
C = BEM.C;
C11 = C.C11;     
C33 = C.C33;     
C55 = C.C55;
%% Assign variable names to "x" vector
x1 = x(:,1);
z1 = x(:,2);
theta = x(:,3);
x1_dot = x(:,7);
z1_dot = x(:,8);
theta_dot = x(:,9);
%% Calculate forces and mass matrix
f_B = [-K11*x1,-K33*z1,-K55*theta];
f_rad = [-C11*x1_dot,-C33*z1_dot,-C55*theta_dot];
hydroForces.f_B = f_B;
hydroForces.f_rad = f_rad;
end