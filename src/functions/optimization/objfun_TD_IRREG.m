function f = objfun_TD_IRREG(t,body,BEM,y0,tmd,PTO,DOF,waveData,Fex_irreg_fun)
%% OBJFUN_TD_IRREG Objective function for free decay optimization 
[t, x] = run_dynamic_study(t,body,BEM,y0,tmd,'PTO',PTO,'waveType','Irregular','waveData',waveData,'Fex_irreg_fun',Fex_irreg_fun);
if contains(DOF,'heave')
    x_heave = x(:,2);
    f = sqrt(mean(x_heave.^2));
elseif contains(DOF,'pitch')
    x_pitch = x(:,3).*(180/pi);
    f = sqrt(mean(x_pitch.^2));
elseif contains(DOF,'both')
    x_heave = x(:,2);
    x_pitch = x(:,3).*(180/pi);
    f = sqrt(mean(x_heave.^2)) + sqrt(mean(x_pitch.^2));
end
end