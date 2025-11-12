function [f,S_rescale] = calculate_fourier_transform(x,Fs)
%% CALCULATE_FOURIER_TRANSFORM Fourier Transform
N = length(x);
S = abs(fft(x));
S_oneSide = S(1:N/2); % fft returns a mirrored result -> we only need half of it
S_rescale = S_oneSide/(N/2); % we need to scale since we only use half the points
f = Fs*(0:(N/2)-1)/N; % array of sampled frequencies (t(1:half)^-1)
end