function[dat,a0] = apofilt(time,dat,T,k)
% Apodization Filter

time_apo = time - time(1);

a0 = sin(time_apo./T*pi).*exp(-1*time_apo./(T/k));
a0 = a0/max(a0);
dat = dat.*a0;
end