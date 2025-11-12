function [totalEnergy,T,U,I] = calculate_total_energy(t,x,body,BEM,tmd,PTO)
%% CALCULATE_TOTAL_ENERGY Checks the total energy of a ODE45 result
%% Set certain values to zero for energy tests
BEM.C = zeros(3,3);
%% Define variables needed for energy test from BEM struct
A = BEM.A;
A33 = A(2,2);
K = BEM.K;
K33 = K(2,2);
%% Set up if statement and calculate energies
if contains(PTO,'No PTO')
    m1 = body.m1;             
    J1 = body.J1;
    T = zeros(length(t),1);
    U = zeros(length(t),1);
    for i = 1:length(t)
        x1 = x(i,1);
        z1 = x(i,2);
        theta = x(i,3);
    
        x1_dot = x(i,4);
        z1_dot = x(i,5);
        theta_dot = x(i,6);
    
        T(i) = (1/2)*m1.*x1_dot.^2 + (1/2)*m1.*z1_dot.^2 + (1/2)*J1.*theta_dot.^2;
        U(i) = sum(1/2*K*[x1^2;z1^2;theta^2]);
    end
    totalEnergy = T + U;
end
if contains(PTO,'TMD')
    m2 = body.m; m3 = m2; m4 = m2;
    J2 = body.J2; J3 = J2; J4 = J2;
    k2 = tmd(1); k3 = tmd(1); k4 = tmd(1);
    
    c2 = tmd(2); c3 = tmd(2); c4 = tmd(2);
    L_x = body.L_x;                 
    L_z = body.L_z;   
    L2_0 = body.L2_0;         
    L3_0 = body.L3_0;
    L4_0 = body.L4_0;
    m1 = body.m1;             
    J1 = body.J1;
    x1 = x(:,1);
    z1 = x(:,2);
    theta = x(:,3);
    L2 = x(:,4);
    L3 = x(:,5);
    L4 = x(:,6);
    
    x1_dot = x(:,7);
    z1_dot = x(:,8);
    theta_dot = x(:,9);
    L2_dot = x(:,10);
    L3_dot = x(:,11);
    L4_dot = x(:,12);
    
    T = zeros(length(t),1);
    U = zeros(length(t),1);
    
    for i = 1:length(t)
        T(i) = calculate_kinetic_energy_TMD(J1,J2,J3,J4,L2(i),L3(i),L4(i),L2_dot(i),L3_dot(i),L4_dot(i),L_x,L_z,m1,m2,m3,m4,theta(i),theta_dot(i),x1_dot(i),z1_dot(i));
        U(i) = calculate_potential_energy_TMD(L2(i),L3(i),L4(i),L2_0,L3_0,L4_0,k2,k3,k4) + sum(1/2*K*[x1(i)^2;z1(i)^2;theta(i)^2]);
    end
    
    totalEnergy = T + U;
    
elseif contains(PTO,'TID')
    m2 = body.m; m3 = m2; m4 = m2;
    J2 = body.J2; J3 = J2; J4 = J2;
    k2 = tmd(1); k3 = tmd(1); k4 = tmd(1);
    
    c2 = tmd(2); c3 = tmd(2); c4 = tmd(2);
    
    k5 = tmd(3); k6 = tmd(3); k7 = tmd(3);
    
    b2 = tmd(4); b3 = tmd(4); b4 = tmd(4);
    L_x = body.L_x;                 
    L_z = body.L_z;           
    L2_0 = body.L2_0;     
    L3_0 = body.L3_0;         
    L4_0 = body.L2_0;     
    L5_0 = body.L3_0;     
    L6_0 = body.L2_0;     
    L7_0 = body.L3_0;
    m1 = body.m1;             
    J1 = body.J1; 
    x1 = x(:,1);
    z1 = x(:,2);
    theta = x(:,3);
    L2 = x(:,4);
    L3 = x(:,5);
    L4 = x(:,6);
    L5 = x(:,7);
    L6 = x(:,8);
    L7 = x(:,9);
    
    x1_dot = x(:,10);
    z1_dot = x(:,11);
    theta_dot = x(:,12);
    L2_dot = x(:,13);
    L3_dot = x(:,14);
    L4_dot = x(:,15);
    L5_dot = x(:,16);
    L6_dot = x(:,17);
    L7_dot = x(:,18);
    
    T = zeros(length(t),1);
    U = zeros(length(t),1);
    I = zeros(length(t),1);
    
    for i = 1:length(t)
        T(i) = calculate_kinetic_energy_TID(J1,J2,J3,J4,L2(i),L3(i),L4(i),L2_dot(i),L3_dot(i),L4_dot(i),L5_dot(i),L6_dot(i),L7_dot(i),L_x,L_z,b2,b3,b4,m1,m2,m3,m4,theta(i),theta_dot(i),x1_dot(i),z1_dot(i));
        U(i) = calculate_potential_energy_TID(L2(i),L3(i),L4(i),L5(i),L6(i),L7(i),L2_0,L3_0,L4_0,L5_0,L6_0,L7_0,k2,k3,k4,k5,k6,k7) + sum(1/2*K*[x1(i)^2;z1(i)^2;theta(i)^2]);
    end
    
    totalEnergy = T + U;
elseif contains(PTO,'Heave_TM')
    m2 = body.m; m3 = m2; m4 = m2;
    
    k2 = tmd(1); k3 = tmd(1); k4 = tmd(1);
    
    c2 = tmd(2); c3 = tmd(2); c4 = tmd(2);
    L2_0 = body.L2_0;         
    L3_0 = body.L3_0;
    L4_0 = body.L4_0;
    m1 = body.m1;             
    J1 = body.J1;
    z1 = x(:,1);
    L2 = x(:,2);
    L3 = x(:,3);
    L4 = x(:,4);
    
    z1_dot = x(:,5);
    L2_dot = x(:,6);
    L3_dot = x(:,7);
    L4_dot = x(:,8);
    
    T = zeros(length(t),1);
    U = zeros(length(t),1);
    
    for i = 1:length(t)
        T(i) = calculate_kinetic_energy_heave_TMD(A33,L2_dot(i),L3_dot(i),L4_dot(i),m1,m2,m3,m4,z1_dot(i));
        U(i) = calculate_potential_energy_heave_TMD(K33,L2(i),L3(i),L4(i),L2_0,L3_0,L4_0,k2,k3,k4,z1(i));
    end
    
    totalEnergy = T + U;
elseif contains(PTO,'Heave_TI')
    m2 = body.m; m3 = m2; m4 = m2;
    
    k2 = tmd(1); k3 = tmd(1); k4 = tmd(1);
    
    c2 = tmd(2); c3 = tmd(2); c4 = tmd(2);
        
    k5 = tmd(3); k6 = tmd(3); k7 = tmd(3);
    
    b2 = tmd(4); b3 = tmd(4); b4 = tmd(4);
    L2_0 = body.L2_0;         
    L3_0 = body.L3_0;
    L4_0 = body.L4_0;
    L5_0 = body.L3_0;     
    L6_0 = body.L2_0;     
    L7_0 = body.L3_0;
    m1 = body.m1;             
    J1 = body.J1;
    z1 = x(:,1);
    L2 = x(:,2);
    L3 = x(:,3);
    L4 = x(:,4);
    L5 = x(:,5);
    L6 = x(:,6);
    L7 = x(:,7);
    
    z1_dot = x(:,8);
    L2_dot = x(:,9);
    L3_dot = x(:,10);
    L4_dot = x(:,11);
    L5_dot = x(:,12);
    L6_dot = x(:,13);
    L7_dot = x(:,14);
    
    T = zeros(length(t),1);
    U = zeros(length(t),1);
    
    for i = 1:length(t)
        T(i) = calculate_kinetic_energy_heave_TID(A33,L2_dot(i),L3_dot(i),L4_dot(i),L5_dot(i),L6_dot(i),L7_dot(i),b2,b3,b4,m1,m2,m3,m4,z1_dot(i));
        U(i) = calculate_potential_energy_heave_TID(K33,L2(i),L3(i),L4(i),L5(i),L6(i),L7(i),L2_0,L3_0,L4_0,L5_0,L6_0,L7_0,k2,k3,k4,k5,k6,k7,z1(i));
    end
    
    totalEnergy = T + U;
end
end