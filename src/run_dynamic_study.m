function [t,x] = run_dynamic_study(t,body,BEM,y0,varargin)
%% RUN_DYNAMIC_STUDY ODEFUN for all possibilities
%% Set up input parser
defaultTMD = [0 0 0];
defaultPTO = 'No PTO';
defaultWaveType = 'No Wave';
defaultWaveData = struct();
defaultFexIrregFun = 0;
expectedPTO = {'No PTO','TMD','TID','TMDx','TIDx'};
expectedWaveType = {'No Wave','Regular','Irregular'};
p = inputParser;
p.StructExpand=0;
addRequired(p,'t');
addRequired(p,'body');
addRequired(p,'BEM');
addRequired(p,'y0');
addOptional(p,'tmd',defaultTMD);
addParameter(p,'waveData',defaultWaveData);
addParameter(p,'Fex_irreg_fun',defaultFexIrregFun);
addParameter(p,'PTO',defaultPTO,@(x) any(validatestring(x,expectedPTO)));
addParameter(p,'waveType',defaultWaveType,@(x) any(validatestring(x,expectedWaveType)));
parse(p,t,body,BEM,y0,varargin{:});
%% Parse through parse results
tmd = p.Results.tmd;
Fex_irreg_fun = p.Results.Fex_irreg_fun;
PTO = p.Results.PTO;
waveType = p.Results.waveType;
waveData = p.Results.waveData;
%% Set up for loops to run different odefuns
if contains(PTO,'No PTO')
    if contains(waveType,'No Wave')
        [t, x] = ode45(@(t,x) odefun_noPTO_noWave(t,x,body,BEM),t,y0);
    elseif contains(waveType,'Regular')
        [t, x] = ode45(@(t,x) odefun_noPTO_reg(t,x,body,BEM,waveData),t,y0);
    elseif contains(waveType,'Irregular')
        [t, x] = ode45(@(t,x) odefun_noPTO_irreg(t,x,body,BEM,waveData,Fex_irreg_fun),t,y0);
    end
elseif contains(PTO,'TMD')
    if contains(waveType,'No Wave')
        [t, x] = ode45(@(t,x) odefun_TMD_noWave(t,x,body,BEM,tmd),t,y0);
    elseif contains(waveType,'Regular')
        [t, x] = ode45(@(t,x) odefun_TMD_reg(t,x,body,BEM,tmd,waveData),t,y0);
    elseif contains(waveType,'Irregular')
        [t, x] = ode45(@(t,x) odefun_TMD_irreg(t,x,body,BEM,waveData,tmd,Fex_irreg_fun),t,y0);
    end
elseif contains(PTO,'TID')
    if contains(waveType,'No Wave')
        [t, x] = ode45(@(t,x) odefun_TID_noWave(t,x,body,BEM,tmd),t,y0);
    elseif contains(waveType,'Regular')
        [t, x] = ode45(@(t,x) odefun_TID_reg(t,x,body,BEM,tmd,waveData),t,y0);
    elseif contains(waveType,'Irregular')
        [t, x] = ode45(@(t,x) odefun_TID_irreg(t,x,body,BEM,waveData,tmd,Fex_irreg_fun),t,y0);
    end
elseif contains(PTO,'TMDx')
    if contains(waveType,'No Wave')
        [t, x] = ode45(@(t,x) odefun_TMDx_noWave(t,x,body,BEM,tmd),t,y0);
    elseif contains(waveType,'Regular')
        [t, x] = ode45(@(t,x) odefun_TMDx_reg(t,x,body,BEM,tmd,waveData),t,y0);
    elseif contains(waveType,'Irregular')
        [t, x] = ode45(@(t,x) odefun_TMDx_irreg(t,x,body,BEM,waveData,tmd,Fex_irreg_fun),t,y0);
    end
elseif contains(PTO,'TIDx')
    if contains(waveType,'No Wave')
        [t, x] = ode45(@(t,x) odefun_TIDx_noWave(t,x,body,BEM,tmd),t,y0);
    elseif contains(waveType,'Regular')
        [t, x] = ode45(@(t,x) odefun_TIDx_reg(t,x,body,BEM,tmd,waveData),t,y0);
    elseif contains(waveType,'Irregular')
        [t, x] = ode45(@(t,x) odefun_TIDx_irreg(t,x,body,BEM,waveData,tmd,Fex_irreg_fun),t,y0);
    end
end 
end