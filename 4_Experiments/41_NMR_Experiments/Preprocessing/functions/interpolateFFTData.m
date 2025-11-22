function[f_interp,d_interp] = interpolateFFTData(freq,FFTdata)
%Interpolate to 0.1Hz

f_stepsize = 0.1; %Hz
f_interp = freq(1):f_stepsize:freq(end);
d_interp = interp1(freq,FFTdata,f_interp,'spline');

end
