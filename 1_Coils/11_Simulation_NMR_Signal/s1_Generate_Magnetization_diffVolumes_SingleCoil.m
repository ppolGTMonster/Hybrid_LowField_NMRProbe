%%%%%%%%%%%%%%%%%%%%
%   Estimation overall NMR Signal 
%   Step 1: Calculate transversal Magnetization (solving Bloch Equation for Prepolarization Switch Off)
%%%%%%%%%%%%%%%%%%%%

clc; clear all; close all;

% USER Settings
t_p        = 50e-6;             % s, time of polarizing pulse
ende       = 500e-6;            % s, total simulation time
B_0        = [1 3 5] *1e-3;     % T, B0 Field (all which should be calculated)

T1 =1000e-3;                % s, T1 relaxation Time, inf = no relaxation
T2 =1000e-3;                % s, T2 relaxation Time, inf = no relaxation

RFOV = 6.6*1e-3;    % m, Radius of Sample (here pure water is considered)

Bp_sim =2.8124*1e-3; %mT/A, Efficiency Bp Coil
IBp = [2 4 6 8 10 12 14 16 18 20 22 24 25]; % A, Polarization Current  (all which should be calculated)
t_p_ramp = [354.70 374.16 401.84 437.72 481.82 534.14 594.66 663.40 740.35 825.52 918.90 1020.49 1074.37] *1e-9;    % s, measured Shut Off duration for the set currents


%% Start Analysis
Vol_Sample = 4/3*pi*RFOV^3; % Volume Sample
B_p = IBp*Bp_sim;


for ib0 = 1:length(B_0)
disp(['= = = = ITER ' num2str(ib0) ' of ' num2str(length(B_0)) ' = = = =']);

    for i=1:length(t_p_ramp)
        disp(['   ~~~ ITER ' num2str(i) ' of ' num2str(length(t_p_ramp)) '~~~']);
        tic;
    
        t_pRampCh = t_p_ramp(i);
        B_pCh = B_p(i);
        B_0Ch = B_0(ib0);

   
        [Bxt,Bx,Byt,By,Bzt,Bz,Mx0,My0,Mz0] = setConditions_parallel_loop(t_p,t_pRampCh,B_pCh,ende,B_0Ch);

        % solving Bloch Equations for given B field profiles. By direction is not included!
        options = odeset('RelTol',1e-12, 'AbsTol',1e-15,'MaxStep',2e-9);
        [T,Y] = ode23(@(t,M) Bloch3D_T1_T2(t,M,Bxt,Bx,Byt,By,Bzt,Bz,T1,T2),[0 ende],[Mx0 My0 Mz0],options);
        M_transv = sqrt(Y(:,1).^2 + Y(:,2).^2);
        M_rt = Y;
        
        % Save Data 
        Vol_Sample_txt = strrep(num2str(floor(Vol_Sample*1e6*10)/10),'.','p');
        RFOV_txt = strrep(num2str(RFOV*1e3),'.','p');
                
        save(['Mtrans_Bp=' num2str(IBp(i)) 'A_B0=' num2str(B_0Ch*1e3) 'mT_tpR='  num2str(round(t_pRampCh*1e9)) 'ns_V=' Vol_Sample_txt 'ml_R=' RFOV_txt 'mm.mat'],'M_rt','M_transv','T');
    
        toc;
    end
end



%% Functions

function[Bxt,Bx,Byt,By,Bzt,Bz,Mx0,My0,Mz0] = setConditions_parallel_loop(t_p,t_p_ramp,B_p,ende,B_0)
% Physical constants
gamma =42.57e6*2*pi;             % rad/s/T, gyromagnetic ratio proton
h_quer = 6.62607015e-34 /(2*pi); % Js, Planck constant
I = 0.5;                         % Spin number
NA = 6.02214086e23;              % Avogadro constant
kB = 1.38064852e-23;             % Boltzmann constant
Ts = 300;                        % K, Temperature Sample
Weight_mol_H20 = 18e-3;          % kg/mol, molecular weight water
rho_H20 = 998;                   % kg/m³, Density water

% Timings
Bxt = [0 t_p t_p+t_p_ramp ende];
Bx  = [B_p B_p 0 0];  % Bxt and Bx generate the Bx profile
Byt = [0 ende];
By  = [0 0];
Bzt = [0 ende];
Bz  = [B_0 B_0]; % Bzt and Bz generate the Bz profile

% initial Magnetization (steady state): Linear combination of B0 and Bp
B_M0 = sqrt(B_p^2+B_0^2);

% Calcualte N: Number polarized spins in magnetic field 
Vol = 1; %m*m*m -> SI Units
m_H20 = Vol*rho_H20; %kg per volume
rho_spins = (2*NA*m_H20/Weight_mol_H20);

M0_tot = rho_spins* (I*(I+1)*gamma^2*h_quer^2)/(3*kB*Ts) * B_M0; % Haacke equation 6.10

Mx0 = M0_tot*abs(B_p/B_M0);
My0 = 0;
Mz0 = M0_tot*abs(B_0/B_M0);
end



function dM = Bloch3D_T1_T2(t,M,Bxt,Bx,Byt,By,Bzt,Bz,T1,T2)
Bx = interp1(Bxt,Bx,t); % Interpolate the data set given by Bxt and Bx
By = interp1(Byt,By,t); % Interpolate the data set given by Byt and By
Bz = interp1(Bzt,Bz,t); % Interpolate the data set given by Bzt and Bz

gamma = 42.57e6*2*pi;    % gyromagnetic ratio proton
dM = zeros(3,1);        % predefining the M vector

dM(1) = gamma*(M(2)*Bz-M(3)*By) - M(1)/T2;
dM(2) = gamma*(M(3)*Bx-M(1)*Bz)- M(2)/T2;
dM(3) = gamma*(M(1)*By-M(2)*Bx) - (M(3)-sqrt(M(1).^2+M(2).^2+M(3).^2))/T1;

end
