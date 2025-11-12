function [dynamics] = calculate_system_dynamics(x, t, body)
%% CALCULATE_SYSTEM_DYNAMICS Function to carry out position and velocity functions
L_x = body.L_x;
L_z = body.L_z;
x_2 = zeros(length(t),1);
x_3 = zeros(length(t),1);
x_4 = zeros(length(t),1);
z_2 = zeros(length(t),1);
z_3 = zeros(length(t),1);
z_4 = zeros(length(t),1);
x_A = zeros(length(t),1);
x_B = zeros(length(t),1);
x_C = zeros(length(t),1);
z_A = zeros(length(t),1);
z_B = zeros(length(t),1);
z_C = zeros(length(t),1);
x_2_dot = zeros(length(t),1);
x_3_dot = zeros(length(t),1);
x_4_dot = zeros(length(t),1);
z_2_dot = zeros(length(t),1);
z_3_dot = zeros(length(t),1);
z_4_dot = zeros(length(t),1);
x_A_dot = zeros(length(t),1);
x_B_dot = zeros(length(t),1);
x_C_dot = zeros(length(t),1);
z_A_dot = zeros(length(t),1);
z_B_dot = zeros(length(t),1);
z_C_dot = zeros(length(t),1);
for i = 1:length(t)
    x1 = x(i,1);
    z1 = x(i,2);
    theta = x(i,3);
    L2 = x(i,4);
    L3 = x(i,5);
    L4 = x(i,6);
    
    x1_dot = x(i,7);
    z1_dot = x(i,8);
    theta_dot = x(i,9);
    L2_dot = x(i,10);
    L3_dot = x(i,11);
    L4_dot = x(i,12);
    x_mass = calculate_mass_positions(L2,L3,L4,L_x,L_z,theta,x1,z1);
    x_dot_mass = calculate_mass_velocities(L2,L3,L4,L2_dot,L3_dot,L4_dot,L_x,L_z,theta,theta_dot,x1_dot,z1_dot);
    x_platform = calculate_platform_positions(L_x,L_z,theta,x1,z1);
    x_dot_platform = calculate_platform_velocities(L_x,L_z,theta,theta_dot,x1_dot,z1_dot);
    x_2(i) = x_mass(1); x_3(i) = x_mass(2); x_4(i) = x_mass(3);
    z_2(i) = x_mass(4); z_3(i) = x_mass(5); z_4(i) = x_mass(6);
    x_2_dot(i) = x_dot_mass(1); x_3_dot(i) = x_dot_mass(2); x_4_dot(i) = x_dot_mass(3);
    z_2_dot(i) = x_dot_mass(4); z_3_dot(i) = x_dot_mass(5); z_4_dot(i) = x_dot_mass(6);
    x_A(i) = x_platform(1); x_B(i) = x_platform(2); x_C(i) = x_platform(3);
    z_A(i) = x_platform(4); z_B(i) = x_platform(5); z_C(i) = x_platform(6);
    x_A_dot(i) = x_dot_platform(1); x_B_dot(i) = x_dot_platform(2); x_C_dot(i) = x_dot_platform(3);
    z_A_dot(i) = x_dot_platform(4); z_B_dot(i) = x_dot_platform(5); z_C_dot(i) = x_dot_platform(6);
end 
dynamics.x_2 = x_2; dynamics.x_3 = x_3; dynamics.x_4 = x_4;
dynamics.x_2_dot = x_2_dot; dynamics.x_3_dot = x_3_dot; dynamics.x_4_dot = x_4_dot;
dynamics.z_2 = z_2; dynamics.z_3 = z_3; dynamics.z_4 = z_4;
dynamics.z_2_dot = z_2_dot; dynamics.z_3_dot = z_3_dot; dynamics.z_4_dot = z_4_dot;
dynamics.x_A = x_A; dynamics.x_B = x_B; dynamics.x_C = x_C;
dynamics.x_A_dot = x_A_dot; dynamics.x_B_dot = x_C_dot; dynamics.x_C_dot = x_C_dot;
dynamics.z_A = z_A; dynamics.z_B = z_B; dynamics.z_C = z_C;
dynamics.z_A_dot = z_A_dot; dynamics.z_B_dot = z_C_dot; dynamics.z_C_dot = z_C_dot;
end