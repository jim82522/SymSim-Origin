%% Time Domain Optimization - Free Decay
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
T_wave = 6;
h_wave = 0.5;
BEM = process_hydro(hydro,T_wave);
%%
% Body
body_file = fullfile(scriptDir, 'bodies', 'body.mat');
load(body_file)
%%
% Mass ratio
mu = 0.05;

m1 = body.m1;
m = (m1*mu)/3;

body.m = m;
%%
% Tuned Parameters
k = 15000;
c = 1000;
k_i = 1000;
b = 15000;

tmd_TMD = [k c];
tmd_TID = [k c k_i b];
%%
% Length of simulation
t = 0:0.05:250;
%% Set up optimization

k_lb = 1000; k_ub = 50000;
c_lb = 10; c_ub = 20000;
k_i_lb = 10; k_i_ub = 5000;
b_lb = 100; b_ub = 20000;

lb_TMD = [k_lb,c_lb];
ub_TMD = [k_ub,c_ub];

lb_TID = [k_lb,c_lb,k_i_lb,b_lb];
ub_TID = [k_ub,c_ub,k_i_ub,b_ub];
%% Set up initial conditions - heave

r0_baseline = [0 3 deg2rad(0)];
v0_baseline = [0 0 0];
y0_baseline = [r0_baseline v0_baseline];

r0_TMD = [0 3 deg2rad(0) body.L2_0 body.L3_0 body.L4_0];
v0_TMD = [0 0 0 0 0 0];
y0_TMD = [r0_TMD v0_TMD];

r0_TID = [0 3 deg2rad(0) body.L2_0 body.L3_0 body.L4_0 body.L5_0 body.L6_0 body.L7_0];
v0_TID = [0 0 0 0 0 0 0 0 0];
y0_TID = [r0_TID v0_TID];
%% Run optimization - heave

options = optimoptions('patternsearch','Display','iter','PlotFcn',@psplotbestf,'MeshTolerance',1e-3,'MaxIterations',2400,'Cache','on');

f_TMD = @(tmd) objfun_TD_FreeDecay(t,body,BEM,y0_TMD,tmd,'TMD','heave');
[tmd_opt, fval_TMD] = patternsearch(f_TMD,tmd_TMD,[],[],[],[],lb_TMD,ub_TMD,[],options);

% f_TID = @(tmd) objfun_TD_FreeDecay(t,body,BEM,y0_TID,tmd,'TID','heave');
% [tid_opt, fval_TID] = patternsearch(f_TID,tmd_TID,[],[],[],[],lb_TID,ub_TID,[],options);
%% Run studies - heave

[t, x_baseline_noWave] = run_dynamic_study(t,body,BEM,y0_baseline,'PTO','No PTO','waveType','No Wave');
[t, x_TMD_noWave] = run_dynamic_study(t,body,BEM,y0_TMD,tmd_opt,'PTO','TMD','waveType','No Wave');
% [t, x_TID_noWave] = run_dynamic_study(t,body,BEM,y0_TID,round(tid_opt),'PTO','TID','waveType','No Wave');
%% Plot results - heave

figure(1)
plot(t,x_baseline_noWave(:,2),'k','LineWidth',2)
hold on
plot(t,x_TMD_noWave(:,2),'b','LineWidth',2)
% plot(t,x_TID_noWave(:,2),'r','LineWidth',2)
xlim([0 250])
set(gca,'FontSize',12)
xlabel('Time (s)')
ylabel('Heave (m)')
legend('No Control','TMD','TID')
hold off
%% Set up initial conditions - pitch

r0_baseline = [0 0 deg2rad(5)];
v0_baseline = [0 0 0];
y0_baseline = [r0_baseline v0_baseline];

r0_TMD = [0 0 deg2rad(5) body.L2_0 body.L3_0 body.L4_0];
v0_TMD = [0 0 0 0 0 0];
y0_TMD = [r0_TMD v0_TMD];

r0_TID = [0 0 deg2rad(5) body.L2_0 body.L3_0 body.L4_0 body.L5_0 body.L6_0 body.L7_0];
v0_TID = [0 0 0 0 0 0 0 0 0];
y0_TID = [r0_TID v0_TID];

%% Run optimization - pitch

options = optimoptions('patternsearch','Display','iter','PlotFcn',["psplotbestf","psplotbestx"],'MeshTolerance',1e-3,'MaxIterations',2400,'Cache','off');

f_TMD = @(tmd) objfun_TD_FreeDecay(t,body,BEM,y0_TMD,tmd,'TMD','pitch');
[tmd_opt, fval_TMD] = patternsearch(f_TMD,tmd_TMD,[],[],[],[],lb_TMD,ub_TMD,[],options);

f_TID = @(tmd) objfun_TD_FreeDecay(t,body,BEM,y0_TID,tmd,'TID','pitch');
[tid_opt, fval_TID] = patternsearch(f_TID,tmd_TID,[],[],[],[],lb_TID,ub_TID,[],options);
%% Run studies

[t, x_baseline_noWave] = run_dynamic_study(t,body,BEM,y0_baseline,'PTO','No PTO','waveType','No Wave');
[t, x_TMD_noWave] = run_dynamic_study(t,body,BEM,y0_TMD,tmd_opt,'PTO','TMD','waveType','No Wave');
[t, x_TID_noWave] = run_dynamic_study(t,body,BEM,y0_TID,tid_opt,'PTO','TID','waveType','No Wave');
%% Plot results - pitch

figure(2)
plot(t,x_baseline_noWave(:,3)*(180/pi),'k','LineWidth',2)
hold on
plot(t,x_TMD_noWave(:,3)*(180/pi),'b','LineWidth',2)
plot(t,x_TID_noWave(:,3)*(180/pi),'r','LineWidth',2)
xlabel('Time (s)')
ylabel('Pitch (Deg)')
legend('No PTO','TMD','TID')
hold off