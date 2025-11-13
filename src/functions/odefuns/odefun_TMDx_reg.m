function xdot = odefun_TMDx_reg(t,x,body,BEM,tmd,waveData)
%% ODEFUN_TMDx_REG ODEFUN for 4DOF Lagrange Model
%% Unpack the Problem Struct
L_x = body.L_x;                
L_z = body.L_z;           
L2_0 = body.L2_0;     
L3_0 = body.L3_0;        
L4_0 = body.L4_0;     
m1 = body.m1;             
J1 = body.J1;                                   
m2 = body.m; m3 = m2; m4 = m2;
J2 = body.J2; J3 = J2; J4 = J2;
k2 = tmd(1); k3 = tmd(1); k4 = tmd(1);
c2 = tmd(2); c3 = tmd(2); c4 = tmd(2);
A = BEM.A;
A11 = A(1,1); A13 = A(1,2); A15 = A(1,3); 
A31 = A(2,1); A33 = A(2,2); A35 = A(2,3); 
A51 = A(3,1); A53 = A(3,2); A55 = A(3,3); 
Fex = BEM.Fex;
F11_re = Fex.real.Fex11_re;     
F33_re = Fex.real.Fex33_re;     
F55_re = Fex.real.Fex55_re;
F11_im = Fex.imag.Fex11_im;     
F33_im = Fex.imag.Fex33_im;     
F55_im = Fex.imag.Fex55_im;
h_wave = waveData.h_wave;     
w_wave = waveData.w_wave; 
t_ramp = waveData.t_ramp;
%% Assign variable names to "x" vector
x1 = x(1);
z1 = x(2);
theta = x(3);
L2 = x(4);
L3 = x(5);
L4 = x(6);
x1_dot = x(7);
z1_dot = x(8);
theta_dot = x(9);
L2_dot = x(10);
L3_dot = x(11);
L4_dot = x(12);
%% Calculate Matrices
left_hand_matrix = calculate_left_hand_matrix_TMDx(A11,A13,A15,A31,A33,A35,A51,A53,A55,J1,J2,J3,J4,L2,L3,L4,L_x,L_z,m1,m2,m3,m4,theta);
right_hand_vector = calculate_right_hand_vector_TMDx(L2,L3,L4,L2_0,L3_0,L4_0,L2_dot,L3_dot,L4_dot,L_x,L_z,c2,c3,c4,k2,k3,k4,m2,m3,m4,theta,theta_dot);
f_b = zeros(6,1);
f_rad = zeros(6,1);
[f_b(1:3),f_rad(1:3)] = calculate_restoring_and_damping([x1;z1;theta],[x1_dot;z1_dot;theta_dot],BEM);
Fex_reg = zeros(6,1);
Fex_reg(1:3) = excitation_force_regular_3DOF(F11_im,F11_re,F33_im,F33_re,F55_im,F55_re,h_wave,t,w_wave);
%% Calculate ramp function
if t/t_ramp < 1
    ramp = (1/2)*(1+cos(pi+pi*(t/t_ramp)));
else
    ramp = 1;
end
%% Format xdot
xdot = zeros(10,1);
xdot(1:6) = x(7:12);
xdot(7:12) = left_hand_matrix\(right_hand_vector + ramp*Fex_reg + f_b + f_rad);
end

