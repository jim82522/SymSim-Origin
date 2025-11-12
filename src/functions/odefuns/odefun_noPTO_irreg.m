function xdot = odefun_noPTO_irreg(t,x,body,BEM,waveData,Fex_irreg_fun)
%% ODEFUN_NOPTO_IRREG ODEFUN for Systematic Reductions Model
% 
% 
% Impliment the differential equation of interest using state space representation
%% Unpack the problem struct()                           
m1 = body.m1;               
J1 = body.J1;                               
A = BEM.A;
h_wave = waveData.h_wave;
w_wave = waveData.w_wave;
t_ramp = waveData.t_ramp;
%% Assign variable names to "x" vector
x1 = x(1);
z1 = x(2);
theta = x(3);
x1_dot = x(4);
theta_dot = x(5);
z1_dot = x(6);
%% Calculate forces and mass matrix
[f_b,f_rad] = calculate_restoring_and_damping([x1;z1;theta],[x1_dot;z1_dot;theta_dot],BEM);
Fex_irreg = Fex_irreg_fun(t);
M = [m1 0 0
     0 m1 0;
     0 0 J1];
M = M + A;
%% Calculate ramp function
if t/t_ramp < 1
    ramp = (1/2)*(1+cos(pi+pi*(t/t_ramp)));
else
    ramp = 1;
end
%% Format output 
xdot = zeros(6,1);
xdot(1:3) = x(4:6);
xdot(4:6) = M\(f_b + f_rad + ramp*Fex_irreg);
end