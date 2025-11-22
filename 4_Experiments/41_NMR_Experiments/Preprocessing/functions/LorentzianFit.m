function[Fit] = LorentzianFit(taxis, ydata,fcenter,phi0_bound)
%taxis: Time in s
%ydata: (Preprocessed) ADC Data

dt=diff(taxis(1:2)); %s
faxis=linspace(-0.5/dt,0.5/dt,length(taxis));


phi0_bound  =deg2rad(phi0_bound);


%% Plot für Peakfinder
% figure;
% tiledlayout(3,1);
% ax=nexttile();
% plot(faxis,real(help_specFft(ydata)));
% hold on;
% plot(faxis,imag(help_specFft(ydata)));
% ax=nexttile();
% plot(faxis,abs(help_specFft(ydata)));
% ax=nexttile();
% plot(real(ydata));


%% Optimizer Setup
f_tol = 300;
phi0_tol = deg2rad(20);

%     amp   freq[Hz]        T2*[s] phi0[rd] phi1 [s]
x0 = [1e-3, fcenter,        20e-3,  -0.0001,       0.1e-6 ];   %amp, freq[Hz], T2*[ms], phi0, phi1 [s]
lb = [0,    fcenter-f_tol,  5e-3,  phi0_bound(1),       0e-6 ];        %amp, freq[Hz], T2*[ms], phi0, phi1 [s]
ub = [Inf,  fcenter+f_tol,  50e-3, phi0_bound(2),   10e-6];  %amp, freq[Hz], T2*[ms], phi0, phi1 [s]

% Optimization options
tol=1e-14;
options = optimoptions(@fmincon, ...
    'Display', 'final', ...
    'Algorithm', 'interior-point', ...
    'UseParallel', true,'StepTol',tol,'OptimalityTol',tol,'FunctionTol',tol,...
    'MaxFunction',inf,'Maxiter',200);

inp_func=@(x,taxis) opt_simulate_fid(x, taxis);
objFunc=@(x) opt_objective(x, taxis, ydata);

% Constraints
ceq = @(x) [];
c_ineq = @(x)opt_constraint(x,taxis);

nonlinfcn = @(x) deal(c_ineq(x), ceq(x));


%% Optimizing

[x_opt,fval,exitflag,output] = fmincon(objFunc,x0,[],[],[],[],lb,ub,nonlinfcn,options);

print_x(x_opt);

phasecorrr=exp(-1i*(x_opt(4)+2*pi*faxis(:)*x_opt(5)));
spec_old = conj(help_specFft(ydata).*phasecorrr);
spec_new = conj(help_specFft(inp_func(x_opt,taxis)).*phasecorrr);


Fit.Optimizer.fval = fval;
Fit.Optimizer.exitflag = exitflag;
Fit.Optimizer.output = output;
Fit.Optimizer.lb = lb;
Fit.Optimizer.ub = ub;
Fit.Optimizer.x0 = x0;
Fit.Optimizer.options = options;





Fit.NMRAmp = x_opt(1);
Fit.NMRfreq = x_opt(2);
Fit.NMRT2 = x_opt(3);
Fit.NMRphase0 = rad2deg(x_opt(4));
Fit.NMRphase1 = x_opt(5);

Fit.Spec_old = [faxis.' spec_old];
Fit.Spec_fit = [faxis.',spec_new ];
Fit.TimeData = [taxis, ydata.*phasecorrr];
Fit.LorentzData = [taxis, inp_func(x_opt,taxis).*phasecorrr];

% %% Plot
% 
% figure;
% plot(faxis,real(spec_old));
% hold on;
% plot(faxis,real(spec_new));
% xlim(fcenter + 2e3*[-1 1]);
% 
% % Test wo Compl Conj herkommt
% 
% data = ydata.*exp(1i*x_opt(4));
% [fft_pavel] = CalculateFFT_realimagMinimum(data,size(data,1));
% faxis_pavel = linspace(0,1,length(fft_pavel(:,1)))'*(2e6)/2;
% 
% figure;
% hold on;
% plot(faxis_pavel, real(fft_pavel)+5e-4)
% plot(faxis, real(spec_old))
% title('Real');
% legend('PP','PV');
% xlim(fcenter + 2e3*[-1 1]);
% 
% 
% figure;
% hold on;
% plot(faxis_pavel, imag(fft_pavel)+5e-4)
% plot(faxis, imag(spec_old))
% title('Imag');
% legend('PP','PV');
% xlim(fcenter + 2e3*[-1 1]);

end



%% FID simulation with phase correction
function fid = opt_simulate_fid(x, taxis)
    %   x0 = [1,1e3,10e-3,pi,0e-6]; %amp,freq[Hz],T2*[ms],phi0, phi1 [s]
    
    taxis=taxis+x(5);
    model_time = @(a,cf,t2)a.*exp(-taxis/t2).*exp(2i*pi*cf*taxis); %  Lorentzian
    fid=model_time(x(1),x(2),x(3));
    % Apply zero-order phase correction
    fid = (fid * exp(-1i * x(4)));
end


function obj = opt_objective(x, taxis, ydata)
    model_fid = opt_simulate_fid(x, taxis);
    residual = (model_fid) - ydata;
    obj = sum(abs(residual(:)).^2);  % Sum of squared residuals
end


function c_ineq = opt_constraint(xset,taxis)

    spec = help_specFft(opt_simulate_fid(xset, taxis));
    [~,maxi] = max(abs(real(spec)));
    extrema = real(spec(maxi));

    % extrema needs to be positive -> extrema>0 -> -1*extrema < 0
    c1 = -1*extrema;
    c_ineq = [c1];
 
end

function [spec] = help_specFft(fid)
% FFT for spectroscopy. Converts fid --> spectrum.
%
% Accounts correctly for the 0.5x weighting for the t=0 FID point arising
% from the one-sided definition of the Fourier Transform relations in
% spectroscopy.
%
% Optional parameter: dim is the dimension to be FFT'd. Default is 1.
%
% EXAMPLE:
% zz=randn(2048,1)+1i*randn(2048,1);maxdiff(zz,specFft(specInvFft(zz)))
% OR
% % zz=randn(2048,128)+1i*randn(2048,128);maxdiff(zz,specFft(specInvFft(zz)));maxdiff(zz,specFft(specInvFft(zz,2),2))
% 
% if nargin<2
%     dim = 1;
% end
% 
% perm = [dim 1:(dim-1) (dim+1):numel(size(fid))];
% 
% % Re-use variable name "spec" to economise on RAM.
% spec = permute(fid,perm);
% 
% % t=0 point is treated differently by convention for a FID
% % spec(1,:) = spec(1,:) * 0.5;
% 
% spec = ipermute(fftshift(fft(spec,[],1),1)/size(spec,1),perm);
fid=fid(:);
spec = 2*fftshift(fft(fid,[],1),1)/size(fid,1);

end



function print_x(x)

    disp([' Result: Amp= ' num2str(round(x(1),4)) ' au | Freq=' num2str(round(x(2)/1000,4)) ' kHz | ' ... 
            'T2*='  num2str(round(x(3)*1000,2)) ' ms | LW=' num2str(round(1/(pi*x(3)),2)) ' Hz | '  ...
            'φ0=' num2str(round(rad2deg(x(4)),2)) ' ° | φ1=' num2str(round(x(5)*1e6,2)) ' µs' ]);

    % fprintf('Amplitude: %.2e\n', x(1));
    % fprintf('Frequency [kHz]: %.4f\n', x(2)/1e3);
    % fprintf('T2* [ms]: %.2f\n', x(3)*1e3);
    % fprintf('Linewidth [Hz]: %.2f\n', 1/(pi*x(3)));
    % fprintf('phi0 [°] %.2e\n', rad2deg(x(4)));
    % fprintf('phi1 [us]: %.2e\n', x(5)*1e6);    
end