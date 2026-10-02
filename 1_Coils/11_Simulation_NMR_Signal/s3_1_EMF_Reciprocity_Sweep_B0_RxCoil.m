%%%%%%%%%%%%%%%%%%%%
%   Estimation overall NMR Signal 
%   Step 3: Calculate EMF for the Combination of B0/Bp and Rx coil
%   Calcualted with Faradys induction Law & reciprocity
%   This script takes quite some time (we used a HPC for it)
%
%   HERE: Bp constant, Rx Coil Geo varied, B0 varied
%         Changing Bp by simply changing  "MTfiles" 
%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;
global t_p_ramp;


% USER Settings
gamma = 42.56e6; % Hz/T, gyromagnetic ration of proton
RFOV = 6.6*1e-3; % m, Diameter FOV Water (only water, not with container wall thickness)
t_p_ramp = 1074e-9; % s, Measured duration of switch-off ramp
T2  =500e-3; % s, relaxation time T2 (resp T2*), here set to an "ideal" value 


% % 1) This is what we evaluated, but the simulated files are quite large -> Not in repo, but can be recalcuated with script s1 (or are avaialable upon request)
% B_0 = [1 3 5 10 15 20 25 30 35 40 45 50] *1e-3; % T, all considered B0 Fields
% % Folder, where all precalculated B1 patterns of the Rx Coil are stored (same Volume)
% folders = {'Sim_Bperp_diffCoil_R=7p2mm/'};
% 
% % Files with transversal Magnetization (solved Bloch Eq) for fixed Bp and varied B0
% MTfiles= {'1mT/Mtrans_Bp=25A_B0=1mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '3mT/Mtrans_Bp=25A_B0=3mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '5mT/Mtrans_Bp=25A_B0=5mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '10mT/Mtrans_Bp=25A_B0=10mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '15mT/Mtrans_Bp=25A_B0=15mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '20mT/Mtrans_Bp=25A_B0=20mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '25mT/Mtrans_Bp=25A_B0=25mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '30mT/Mtrans_Bp=25A_B0=30mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '35mT/Mtrans_Bp=25A_B0=35mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '40mT/Mtrans_Bp=25A_B0=40mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '45mT/Mtrans_Bp=25A_B0=45mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
%           '50mT/Mtrans_Bp=25A_B0=50mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat'}; 

% 2) reduced file size of repo, so only calculating EMF for B= 1 & 3mT
B_0 = [1 3] *1e-3; % T, all considered B0 Fields
% Folder, where all precalculated B1 patterns of the Rx Coil are stored (same Volume)
folders = {'Sim_Bperp_diffCoil_R=7p2mm/'};

% Files with transversal Magnetization (solved Bloch Eq) for fixed Bp and varied B0
MTfiles= {'1mT/Mtrans_Bp=25A_B0=1mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
          '3mT/Mtrans_Bp=25A_B0=3mT_tpR=1074ns_V=1p2ml_R=6p6mm.mat',...
          }; 


%% Analysis

for in=1:length(B_0)

B0 = B_0(in);
f = gamma*B0;
w = 2*pi*f;
   
B0_t = [num2str(B0*1000) 'mT'];
ix = find(contains(MTfiles,B0_t),1,'first');
MTfile = ['Sim_Mtrans_diffB0/' MTfiles{ix}];

for i1 =1:length(folders)

    folder_Btrans = folders{i1};
    files = dir([folder_Btrans '*.mat']);

    result = cell(4,length(files));

    for iff=1:length(files)
        disp(['===== Step: ' num2str(iff) ' von ' num2str(length(files)) ' =====' ]);
        tic;
        temp = files(iff);
        fileBperp = [temp.folder '/' temp.name];
        [Bx,By,nLayer,rCu,M,Mtot,R,Rtot,phi_max,T,M0_transv_r,~,stepsize] = loadData(fileBperp,MTfile);
        [R_loss,Rtot_loss] = addaptAddRLosses(R,Rtot,w,rCu,nLayer);

        [CT,CM] = getMatchTuneCaps(Mtot,Rtot_loss,w);

        [emf,emf_Fom] = getEMF(M0_transv_r,Bx,By,T,w,T2,RFOV);
        [emf_max,emf_dBuV,fpeak] = getEMFMax(emf,T);
        toc;

        Eparam.CT = CT;
        Eparam.CM = CM;
        Eparam.R=R_loss;
        Eparam.L=Mtot;

        Coil.RFOV = RFOV;
        Coil.rCu = rCu;
        Coil.nLayer = nLayer;

        NMR.B0 = B0;
        NMR.w=w;
        NMR.T2 = T2;
        NMR.M0 = M0_transv_r;

        Sig.emf_max = emf_max;
        Sig.emf_dBuV = emf_dBuV;
        Sig.emf_FFTpeak = fpeak;

        result{1,iff} = Eparam;
        result{2,iff} = Coil;
        result{3,iff} = NMR;
        result{4,iff} = Sig;
    end

    save(['Sweep_EMF_diffCoils_B0=' num2str(B0*1000) 'mT.mat'], 'result' );
end


end


%% Functions
function[fval,faxis] = CalcFFT(time,data)
% Calcualte FFT of spectrum (for comparison with measurement)
    dt=diff(time(1:2)); %s
    faxis=linspace(-0.5/dt,0.5/dt,length(time));
    N = length(data);

    fft1 = fftshift(fft(data,[],1),1);
    fval = 2/N*fft1; %One sided spectrum
    
    [~,ix] = min(abs(faxis-0));
    
    faxis = faxis(ix:end)';
    fval  = fval(ix:end);  
end

function[emf_max,emf_dBuV,fpeak] = getEMFMax(emf,T)
% Calculate EMF peak for better comparison with measurements 
Uref=1e-6;
[pks,~] = findpeaks(emf,T);
emf_max = mean(pks);
emf_dBuV = 20*log10(emf_max/Uref);

[fval,~] = CalcFFT(T,emf);
fpeak = max(abs(fval));
end


function[CT,CM] = getMatchTuneCaps(L,R,w)
% Calculate Matching and Tuning caps to match to Z0 = 50 Ohm (typical RF condition)
Z0 = 50; % 50 Ohm Matching
Q = L*w/R;
B = R*(1+Q^2);
A = sqrt(B/Z0-1);

CT = (Q-A)/(w*B);
CM = 1/(w*Z0*A);
end


function[Bx,By,nLayer,rCu,M,Mtot,R,Rtot,phi_max,T,M0_transv,RFOV,stepsize] = loadData(fileBperp,fileMT)
% Load Data from precalculated Files
global t_p_ramp;
load(fileBperp);
load(fileMT);

RFOV = extractBetween(fileBperp,'diffCoil_R=','mm');
RFOV=RFOV{1};

t_p        = 50e-6;         % s, time of polarizing pulse, always set to 50µs in our simulations
tM0 = t_p+t_p_ramp+1e-6;    % s, start of evaluation of calculated transversal M (after pulse is finished)
[~,ind] = min(abs(T-tM0));

M0_transv =  mean(M_transv(ind:end));

RFOV = str2num(strrep(RFOV,'p', '.'));
end

function[R_loss,Rtot_loss] = addaptAddRLosses(R,Rtot,w,rCu,nLayer)
% Add Skin and Proximity Effects to calculate real frequency dependent resistance
K_prox = addaptProximityEffect(R,w,rCu,nLayer);
K_skin = addaptSkinEffect(w,rCu);
disp(['Losses R increased by ' num2str((K_skin*K_prox)*100-100) ' %']);
R_loss = K_prox*K_skin*R;
Rtot_loss =  K_prox*K_skin*Rtot;
end

function[K] = addaptProximityEffect(R,w,rCu,nLayer)
% Calculate Influence by Proximity Effect
% PL Dowell, Effects of eddy currents in transformer windings, Proceedings of the Institution of Electrical Engineers, Vol. 113, Issue 8, pp. 1387-1394, https://doi.org/10.1049/piee.1966.023,

sigmaCu = 58e6; %S/m, Sigma wire
rhoCu = 1/sigmaCu; %Ohm*m
u0 = 4*pi*1e-7;

% Convention by original paper
N = floor(length(R)/nLayer); % Turns per Layer
a = rCu; % diameter wire
h = rCu;
m = nLayer;
b = 2*rCu*N; %Width coil -> tightly wound


eta = N*a/b;
alpha = sqrt(1i*w*u0*sigmaCu*eta);
t1 = alpha*h*coth(alpha*h);
t2 = 2*alpha*h*tanh(alpha*h/2);

K = real(t1)+(m^2-1)/3*real(t2);

end

function[faktor] = addaptSkinEffect(w,rCu)
% Calculate Influence by Skin Effect
%Source  https://de.wikipedia.org/wiki/Skin-Effekt

sigmaCu = 58e6; %S/m, Sigma wire
rhoCu = 1/sigmaCu; %Ohm*m
u0 = 4*pi*1e-7;
uCu = (1-6.4e-6)*u0;

delta = sqrt((2*rhoCu)/(w*uCu));
x = rCu/(2*delta);

if x<1
    faktor = 1+(x^4/3);
else
    faktor = x/(1-1/(4*x));
end
end


function[emf,emf_Fom] = getEMF(M0_transv,Bx,By,time,w,T2,RFOV)
% Calculate overall EMF by integrating over sample volume & using induction with Hoult's reciprocity principle

maskVol = ~isnan(Bx);
Vol = 4/3*pi*(RFOV)^3;
dVol = Vol/sum(maskVol,'all');
Uref=1e-6;
[Bperp,theta] = getBperp(Bx,By);
emf = zeros(size(time));
parfor it=1:length(time)
    arg = dVol*M0_transv.*exp(-time(it)/T2).*Bperp.*sin(theta+w*time(it));
    emf(it)=w*sum(arg,'all','omitnan');
end
emf_Fom = 20*log10(emf/Uref);
end

function[Bperp,theta] = getBperp(Bx,By)
% Calculate perpendicular B1 Field
Bperp = sqrt(Bx.^2+By.^2);
theta = acos(Bx./Bperp);
if By<0
    theta = -1*theta;
end
end
