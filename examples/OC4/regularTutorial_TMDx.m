%% Time Domain - Regular Wave (TMDx horizontal nacelle TMD)
%% Define all shared variables

clc; clear;
%%
% Get script directory for relative path resolution
scriptDir = fileparts(mfilename('fullpath'));
% Run Read_AQWA and process_hydro
hydro = struct();
ah1_file = fullfile(scriptDir, 'BEMData', 'FullScale', 'ANALYSIS.ah1');
lis_file = fullfile(scriptDir, 'BEMData', 'FullScale', 'ANALYSIS.lis');
hydro = Read_AQWA2(hydro, ah1_file, lis_file);
%%
% Wave Data 
T_wave = 5;
f_wave = 1/T_wave;
w_wave = f_wave*(2*pi);
h_wave = 1.5;
t_ramp = T_wave*60;
BEM = process_hydro(hydro,T_wave);

% WaveData struct for regular waves 
waveData = struct();
waveData.h_wave = h_wave;
waveData.w_wave = w_wave;
waveData.t_ramp = t_ramp;

% Body
body_file = fullfile(scriptDir, 'bodies', 'body.mat');
load(body_file)
% Optional: set nacelle attachment at platform-x direction
body.L_x = 0;           % centerline
% For nacelle height, measure L_z from platform origin (typically CG)
% If origin at platform CM 13.46 m below SWL and nacelle at 87.6 m above SWL:
% body.L_z = 87.6 + 13.46; % = 101.06 m  (adjust if your origin differs)

% Mass ratio
mu = 0.03;
m1 = body.m1;
m = (m1*mu)/3;
body.m = m;

% Tuned Parameters (example)
tmd_TMDx = [85320 592];

% Length of simulation
fs = 10;
duration = 1000;
N = fs*duration; %#ok<NASGU>
t = 0:1/fs:duration;

% Initial conditions (reuse TMD layout for now; will be reduced in final TMDx implementation)
r0_noPTO = [0 0 deg2rad(0)];
v0_noPTO = [0 0 0];
y0_noPTO = [r0_noPTO v0_noPTO];

r0_TMDx = [0 0 deg2rad(0) body.L2_0 body.L3_0 body.L4_0];
v0_TMDx = [0 0 0 0 0 0];
y0_TMDx = [r0_TMDx v0_TMDx];

% Run studies - regular
[t, x_noPTO_regular] = run_dynamic_study(t,body,BEM,y0_noPTO,'PTO','No PTO','waveType','Regular','waveData',waveData);
[t, x_tmdx_regular] = run_dynamic_study(t,body,BEM,y0_TMDx,tmd_TMDx,'PTO','TMDx','waveType','Regular','waveData',waveData);

% Plot results
close all;
figure(1)
plot(t,x_noPTO_regular(:,2),'k','LineWidth',2)
hold on
plot(t,x_tmdx_regular(:,2),'b','LineWidth',2)
set(gca,'FontSize',13)
title('\textbf{Heave Response}','Interpreter','latex',"FontSize",18')
xlabel('\textbf{Time (s)}','Interpreter','latex',"FontSize",18)
ylabel('\boldmath$z_{1}(t) (m)$','Interpreter','latex',"FontSize",18)
legend('Baseline', 'TMDx','Location','southeast','interpreter', 'latex',"FontSize",14)
hold off

figure(2)
plot(t,x_noPTO_regular(:,3)*(180/pi),'k','LineWidth',2)
hold on
plot(t,x_tmdx_regular(:,3)*(180/pi),'b','LineWidth',2)
set(gca,'FontSize',13)
title('\textbf{Pitch Response}','Interpreter','latex',"FontSize",18)
xlabel('\textbf{Time (s)}','Interpreter','latex',"FontSize",18)
ylabel('\boldmath$\theta_{1}(t) (^{\circ})$','Interpreter','latex',"FontSize",18)
legend('Baseline', 'TMDx','Location','southeast','interpreter', 'latex',"FontSize",14)
hold off

