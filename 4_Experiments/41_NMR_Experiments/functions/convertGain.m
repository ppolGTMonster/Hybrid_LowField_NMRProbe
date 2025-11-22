function[G_db,G] = convertGain(Vgain)
% Vgain in mV at the Frontend

G_db = 70 + 50* Vgain/1000; % Voltage Referenced: 20*log(G)
G = 10.^(G_db/20);
end