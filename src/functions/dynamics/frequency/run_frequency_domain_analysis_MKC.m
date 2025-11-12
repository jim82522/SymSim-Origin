function X = run_frequency_domain_analysis_MKC(w,body,BEM,tmd,PTO)
%% RUN_FREQUENCY_DOMAIN_ANALYSIS_MKC Scripts to execute frequency domain functions
 
if contains(PTO,'TMD')
    L2_0 = body.L2_0;     
    L3_0 = body.L3_0;        
    L4_0 = body.L4_0;     
    m1 = body.m1; 
    j_w = sqrt(-1);
    
    k2 = tmd(1); k3 = tmd(1); k4 = tmd(1);
    c2 = tmd(2); c3 = tmd(2); c4 = tmd(2);
    m2 = tmd(3); m3 = m2; m4 = m2;
  
    K = BEM.K;     
    K33 = K(2,2);     
    
    A = BEM.A;    
    A33 = A(2,2);      
    
    C = BEM.C;     
    C33 = C(2,2);   
    F33_re = BEM.Fex.real.Fex33_re;
    F33_im = BEM.Fex.imag.Fex33_im;
    h_wave = BEM.h;
    
    F = zeros(4,1);
    F(1) = abs(F33_re+F33_im*1i)*h_wave;
    X = zeros(length(w),4);
    
    for i = 1:length(w)
        right_hand_vector = calculate_right_hand_vector_FD_TMD(L2_0,L3_0,L4_0,k2,k3,k4);
        left_hand_matrix = calculate_left_hand_matrix_FD_TMD(A33,C33,K33,c2,c3,c4,j_w,k2,k3,k4,m1,m2,m3,m4,w(i));
        X(i,:) = abs(left_hand_matrix\(right_hand_vector+F));
    end
elseif contains(PTO,'TID')
    L2_0 = body.L2_0;
    L3_0 = body.L3_0;
    L4_0 = body.L4_0;
    L5_0 = body.L5_0;     
    L6_0 = body.L6_0;        
    L7_0 = body.L7_0;  
    m1 = body.m1;
    j_w = sqrt(-1);
    
    k2 = tmd(1); k3 = tmd(1); k4 = tmd(1);
    c2 = tmd(2); c3 = tmd(2); c4 = tmd(2);
    k5 = tmd(3); k6 = tmd(3); k7 = tmd(3);
    b2 = tmd(4); b3 = tmd(4); b4 = tmd(4);
    m2 = tmd(5); m3 = m2; m4 = m2;
    
    K = BEM.K;     
    K33 = K(2,2);     
    
    A = BEM.A;    
    A33 = A(2,2);      
    
    C = BEM.C;     
    C33 = C(2,2);   
    F33_re = BEM.Fex.real.Fex33_re;
    F33_im = BEM.Fex.imag.Fex33_im;
    h_wave = BEM.h;
    
    F = zeros(7,1);
    F(1) = abs(F33_re+F33_im*1i)*h_wave;
    X = zeros(length(w),7);
    
    for i = 1:length(w)
        right_hand_vector = calculate_right_hand_vector_FD_TID(L2_0,L3_0,L4_0,L5_0,L6_0,L7_0,k2,k3,k4,k5,k6,k7);
        left_hand_matrix = calculate_left_hand_matrix_FD_TID(A33,C33,K33,b2,b3,b4,c2,c3,c4,j_w,k2,k3,k4,k5,k6,k7,m1,m2,m3,m4,w(i));
        X(i,:) = abs(left_hand_matrix\(right_hand_vector+F));
    end
elseif contains(PTO,'no PTO')
    m1 = body.m1;  
    j_w = sqrt(-1);
    K = BEM.K;     
    K33 = K(2,2);     
    
    A = BEM.A;    
    A33 = A(2,2);      
    
    C = BEM.C;     
    C33 = C(2,2);  
    F33_re = BEM.Fex.real.Fex33_re;
    F33_im = BEM.Fex.imag.Fex33_im;
    h_wave = BEM.h;
    
    F = abs(F33_re+F33_im*1i)*h_wave;
    X = zeros(1,length(w));
    for i = 1:length(w)
        left = -w(i)^2*(m1+A33) + j_w*w(i)*C33 + K33;
        right = F;
        X(i) = abs(left\right);
    end
end