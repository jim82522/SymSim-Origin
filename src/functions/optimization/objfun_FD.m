function f = objfun_FD(w,body,BEM,tmd,PTO)
%  OBJFUN_FD Brief summary of this function.
% 
% Detailed explanation of this function.
X = run_frequency_domain_analysis(w,body,BEM,tmd,PTO);
Z = X(:,1);
f = max(Z)+trapz(w,Z);
end