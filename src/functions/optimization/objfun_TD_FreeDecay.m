function f = objfun_TD_FreeDecay(t,body,BEM,y0,tmd,PTO,DOF)
%% OBJFUN_TD_FREEDECAY Objective function for free decay optimization 
[t, x] = run_dynamic_study(t,body,BEM,y0,tmd,'PTO',PTO,'waveType','No Wave');
if contains(DOF,'heave')
    x_heave = x(:,2);
    f = sqrt(mean(x_heave.^2));
elseif contains(DOF,'pitch')
    x_pitch = x(:,3)*(180/pi);
    f = sqrt(mean(x_pitch.^2));
end
end