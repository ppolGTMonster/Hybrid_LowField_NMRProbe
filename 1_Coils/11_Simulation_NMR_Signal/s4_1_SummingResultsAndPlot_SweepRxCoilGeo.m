%%%%%%%%%%%%%%%%%%%%
%   Estimation overall NMR Signal 
%   Step 4: Readout the precalculated and evaluated values & plot results
%
%   HERE: Bp constant, Rx Coil Geo varied, B0 varied
%         Changing Bp by simply changing  "MTfiles" 
%%%%%%%%%%%%%%%%%%%%


clear all; close all; clc;

% USER Settings
B_0 = [1 3 5 10 15 20 25 30 35 40 45 50] *1e-3; % T, list of evaluated B0 Fields
nLayer_sw = 1:1:10;                             % list of swept number of Layers on Rx Coil
rCu_sw = (0.1:0.1:1)/2*1e-3;                    % m, swept wire radis on Rx Coil
RFOV = (6.6)*1e-3;                              % m, radius water sample
gamma = 42.56e6;                                % Hz/T, gyromagn ratio protons (water)

% Folder, where all precalculated results are stored (see s3)
folder_Btrans = 'Sim_diffCoils_EMFEvaluated/';



%% Analysis
w = 2*pi*gamma * B_0;
files = dir([folder_Btrans '*.mat']);

% 1) Load Files
empt = zeros(length(RFOV),length(rCu_sw),length(nLayer_sw));
CT = empt;
CM = empt;
R = empt;
L = empt;
emf =empt;
emf_dBuV = empt;
FFTpk = empt;
M0=empt;

for iff=1:length(files)
    disp(['...Step: ' num2str(iff) ' von ' num2str(length(files))]);
    tic;
    temp = files(iff);
    file = [temp.folder '\' temp.name];
    load(file);
    
    B0 = B_0(iff);

    for ic = 1:length(result(1,:))

        ntemp = result{2,ic}.nLayer;
        rtemp = result{2,ic}.rCu;
        B0temp = result{3,ic}.B0;

        [in] = find(nLayer_sw==ntemp);
        [ir] = find(rCu_sw==rtemp);
        [iF] = find(B_0==B0temp);

        CT(iF,ir,in) = result{1,ic}.CT;
        CM(iF,ir,in) = result{1,ic}.CM;
        
        L(iF,ir,in) = result{1,ic}.L;
        emf(iF,ir,in) = result{4,ic}.emf_max;
        emf_dBuV(iF,ir,in) = result{4,ic}.emf_dBuV;        
        FFTpk(iff,ic)  = result{4,ic}.emf_FFTpeak;

        M0(iF,ir,in) = result{3,ic}.M0;

        if length(result{1,ic}.R)>1
            R(iF,ir,in) = sum(result{1,ic}.R,'all');
        else
            R(iF,ir,in) = result{1,ic}.R;
        end
    end
end

clear files result rtemp temp in iff iF ic ir file folder_Btrans empt ntemp rFOVtemp
disp('Loading finsihed');

% 2) Calculate RxCoil Johnson Nyquist Noise
[SNR] = calcSNR(R,emf,FFTpk,B_0);

% 3) Check, if Rx Coil is matchable to LNA (either 50Ohm RF Style, or ideal 200Ohm in our case)
Z0_1 = 50;
Z0_x = 200;

[Q,masksumZ0_50] = calcQMatch(R,L,Z0_1,w);
[~,masksumZ0_x] = calcQMatch(R,L,Z0_x,w);

% Calculate Impedance of coil for the different fields (resp larmor frequencies)
Z = zeros(size(L));
for i=1:length(Z(:,1))
    Z(i,:) = w(i) * L(i,:);
end


%% Plot Heat Map
nP = size(emf,1);

% Heat Map EMF
figure('WindowState','maximized');
ax = tiledlayout(1,nP);
title(ax, 'emf over nLayer and rCu');
for i=1:nP
    plothelper(i,rCu_sw,nLayer_sw,RFOV,B_0,[0,10],'emf (uV)',masksumZ0_50,masksumZ0_x, emf*1e6);
end

% Heat Map Frequency Peak
figure('WindowState','maximized');
ax = tiledlayout(1,nP);
title(ax, 'Peak FFT over nLayer and rCu');
for i=1:nP
    plothelper(i,rCu_sw,nLayer_sw,RFOV,B_0,[0,10],'PeakFFT (uV/Hz)',masksumZ0_50,masksumZ0_x, FFTpk*1e6);
end

% Heat Map SNR
figure('WindowState','maximized');
ax = tiledlayout(1,nP);
title(ax, 'SNR over nLayer and rCu');
for i=1:nP
    plothelper(i,rCu_sw,nLayer_sw,RFOV,B_0,[0,45], 'SNR (dB)',masksumZ0_50,masksumZ0_x, SNR);
end

% Heat Map Q
figure('WindowState','maximized');
ax = tiledlayout(1,nP);
title(ax, 'Q over nLayer and rCu');
for i=1:nP
    plothelper(i,rCu_sw,nLayer_sw,RFOV,B_0,[0,200], 'Q',masksumZ0_50,masksumZ0_x, Q);
end

% Heat Map R
figure('WindowState','maximized');
ax = tiledlayout(1,nP);
title(ax, 'R (incl Skin + Proximity) over nLayer and rCu');
for i=1:nP
    plothelper(i,rCu_sw,nLayer_sw,RFOV,B_0,[0,Z0_x*1.5], 'R (ohm)',masksumZ0_50,masksumZ0_x, R);
end

% Heat Map L
figure('WindowState','maximized');
ax = tiledlayout(1,nP);
title(ax, 'Impedance Z ober nLayer and rCu');
for i=1:nP
    plothelper(i,rCu_sw,nLayer_sw,RFOV,B_0,[0,10000], 'Z_L (Ohm)',masksumZ0_50,masksumZ0_x, Z);
end






%% Functions

function[Q,mask_sum] = calcQMatch(R,L,Z0,w)
% Calculate Q of Matching Network
% Calculating Boundries (mask), where the Rx Coil is not matchable to wished Z0 anymore

Q  =zeros(size(R)); B = Q; A = Q; CT = Q; CM = Q;

for i=1:length(R(:,1))

    Q(i,:) = w(i) * L(i,:)./R(i,:);
    B(i,:) = R(i,:).*(1+Q(i,:).^2);
    A(i,:) = sqrt(B(i,:)/Z0-1);

    CT(i,:) = (Q(i,:)-A(i,:))./(B(i,:)*w(i));
    CM(i,:) = 1./(w(i)*Z0.*A(i,:));  
end

% Assuming, that Caps <50pF are too small (because of parasitic caps of frontend PCB)
CT_thres = 50e-12;
CM_thres = 50e-12; 

% Calculate boundry
mask_Ct = zeros(size(CT));
mask_Ct1=mask_Ct;
mask_Ct2=mask_Ct;
mask_Cm = zeros(size(CM));
mask_Cm1 = mask_Cm;
mask_Cm2 = mask_Cm;

mask_Ct1(imag(CT)==0)=1;
mask_Ct2(real(CT)>=CT_thres)=1;
mask_Ct = mask_Ct1.*mask_Ct2;

mask_Cm1(imag(CM)==0)=1;
mask_Cm2(real(CM)>=CM_thres)=1;
mask_Cm = mask_Cm1.*mask_Cm2;

mask_sum = mask_Ct.*mask_Cm;
end

function[SNR] = calcSNR(R,emf,FFTpk,B0)
% Calculate SNR using Rx Coil Noise

emf_ch = emf/sqrt(2); % RMS Value (sinus signal)

% Ideal Sampling -> for all B0 min 2x Larmor Frequnecy (Nyquist) - >set idealy to 10MSps
MSps = 10e6*ones(size(B0)); % Sps, Samplingfrequency

St = 0.5;                   % s, Sampling Duration
fc_LP = 3e6;                % 3dB frequency used Low Pass Filter
kB = 1.380649e-23;          % J/K, Boltzmann constant
T= 300;                     % K, Temperature Rx Coil

% Calculate real noise for SNR in time domain 
% For 1/3/5mT -> df = MSps/2 (Nyquist)
% For 45mT -> Use Anti Aliasing Filter -> df = 1.006 * 3MHz (for 6th stage Butterworth Filter), source: van der Ziel, A., "Noise in Measurements," Wiley, 1976, Table 3.2
% Note: For 2MSPs (in our experiment for B0<=5mT) noise folds back (Anti Aliasing not good enough) -> effective noise width larger

f0 = 42.577e6 * B0; % Hz, Frequency

df0=[];
for i=1:length(f0)

    if 0.5*MSps(i)<fc_LP % Aliasing must be considered

        % area 1: 0 -> Nyqusit
        df1 =  MSps(i)/2;
        % area 2: Aliasing over Bandpass: 1 -> 3 MHz
        ftemp = 1e6:1000:3e6;
        G = (GainBP(ftemp)).^2; % squared for power 
        atten = mean(G);
        df2 = atten * df1;
        % area 3: Aliasing for f>3Mhz
        ftemp = 3e6:1000:10e6;
        G = (GainBP(ftemp)).^2; % squared for power 
        atten = mean(G);
        df3 = atten * df1;

        df = df1+df2+df3;
    else
        df = 1.006 * 3e6; % valid for 6th stage Butterworth,  source: van der Ziel, A., "Noise in Measurements," Wiley, 1976, Table 3.2
    end

    df0(end+1) = df;
end

UnoiseEff = zeros(size(R));

for i=1:length(B0)

    df_ch = df0(i);
    UnoiseEff(i,:,:) = sqrt(4*kB*T*R(i,:,:)*df_ch); %Johnson-Nyquist noise
end
SNR_t = 20*log10(abs(emf_ch)./UnoiseEff);
SNR_tBU = SNR_t;


% Another bandpass filter is added digitally
% source: van der Ziel, Section 3.1: 
% "The noise power in a given channel is proportional to its effective noise bandwidth. 
% A subsequent narrower filter reduces the observed noise voltage by the square root of the ratio of bandwidths."
df_DF = [8e3 400e3]; % used BW digitally
SNR_improv = sqrt(df./df_DF);
SNR_imp_dB = 20*log10(SNR_improv);

for i=1:length(B0)
    if (B0(i) < 10e-3)
        snr_ch = SNR_imp_dB(1);
    else
        snr_ch = SNR_imp_dB(2);
    end

    SNR_t(i,:,:) = SNR_t(i,:,:) + snr_ch;
end
SNR = SNR_t;
end

function[G] = GainBP(f)
% Gain analog Lowpass Filter

% Built in Low Pass (Bandpass in old designs, thats why BP is written here)
fc = 3e6;   % Hz, -3dB frquency 
n = 2*6;    % filter order 

G = sqrt(1+(f/fc).^n).^-1;
end

function[] = plothelper(index,rCu_sw,nLayer_sw,RFOV,B0,clims,clabel,mask50,mask100,data)
% Function for plotting

    % Geo final coil
    n_ch = 6;
    rCu_ch = 0.2/2; %mm

    xx = rCu_sw*1e3;
    yy = nLayer_sw;
    sig = squeeze(data(index,:,:));
    % vol = (RFOV*1e2)^3*4/3*pi; %ml
    ax = nexttile;

    pcolor(yy,xx,sig);
    hold on;
    contour(yy,xx,sig,20,'LineColor','k');
    contour(nLayer_sw,rCu_sw*1e3,squeeze(mask50(index,:,:))>0,1,'--r','LineWidth',1.5);
    contour(nLayer_sw,rCu_sw*1e3,squeeze(mask100(index,:,:))>0,1,'--y','LineWidth',1.5);
    xline(n_ch,'--w',['n=' num2str(n_ch)],'LineWidth',1.5);
    yline(rCu_ch,'--w',['rCu=' num2str(rCu_ch)],'LineWidth',1.5);
    a = colorbar;
    a.Label.String = clabel;
    shading interp;
    ylabel(ax,'Radius Kupfer [mm]');
    xlabel(ax,'Anzahl Layer');
    title(ax,['B0 = ' num2str(B0(index)*1000) ' mT']);
    if sum(abs(clims))~=0
         caxis(ax,clims);
    end   
    colormap turbo;

end