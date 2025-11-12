function f = objfun_TD_REG(t,body,BEM,y0,tmd,PTO,DOF,waveData)
%% OBJFUN_TD_REG Objective function for free decay optimization 
[t, x] = run_dynamic_study(t,body,BEM,y0,tmd,'PTO',PTO,'waveType','Regular','waveData',waveData);
if contains(DOF,'heave')
    x_heave = x(:,2);
    f = sqrt(mean(x_heave.^2));
elseif contains(DOF,'pitch')
    x_pitch = x(:,3);
    f = sqrt(mean(x_pitch.^2));
elseif contains(DOF,'both')
    x_heave = x(:,2);
    x_pitch = x(:,3);
    f = sqrt(mean(x_heave.^2)) + sqrt(mean(x_pitch.^2));
end
end