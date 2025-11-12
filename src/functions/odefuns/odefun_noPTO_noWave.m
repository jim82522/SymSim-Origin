function xdot = odefun_noPTO_noWave(t,x,body,BEM)
%% ODEFUN_NOPTO_NOWAVE ODEFUN for Systematic Reductions Model
%% Unpack the problem struct()                           
m1 = body.m1;               
J1 = body.J1;                               
A = BEM.A;
%% Assign variable names to "x" vector
x1 = x(1);
z1 = x(2);
theta = x(3);
x1_dot = x(4);
z1_dot = x(5);
theta_dot = x(6);
%% Calculate forces and mass matrix
[f_b,f_rad] = calculate_restoring_and_damping([x1;z1;theta],[x1_dot;z1_dot;theta_dot],BEM);
M = [m1 0 0
     0 m1 0;
     0 0 J1];
M = M + A;
%% Format output 
xdot = zeros(6,1);
xdot(1:3) = x(4:6);
xdot(4:6) = M\(f_b + f_rad);
end