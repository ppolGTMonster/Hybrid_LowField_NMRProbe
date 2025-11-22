function[Fit] = LorentzianIntegralFit(taxis, ydata,fcenter)
%taxis: Time in s
%ydata: (Preprocessed) ADC Data

dt=diff(taxis(1:2)); %s
faxis=linspace(-0.5/dt,0.5/dt,length(taxis));

[specCplx] = CalculateFFT_realimagMinimum(ydata,length(taxis));
faxis = faxis((length(faxis)-length(specCplx)+1):end)';

fspan = 500;
[istart] = findClosestIndex(faxis,fcenter-fspan);
[istopp] = findClosestIndex(faxis,fcenter+fspan);

minS = abs(min(...
                    movmean(real(...
                    	specCplx(istart:istopp))...
                            ,10) ...
               ));

maxS = abs(max(...
                    movmean(real(...
                    	specCplx(istart:istopp))...
                            ,10) ...
               ));
th = 0.5;

% figure;
% plot(faxis(istart:istopp),movmean(real(specCplx(istart:istopp)),10))
% yline([-1*minS,0,maxS],'--');
% xlim([-fspan fspan]+fcenter);


if minS > maxS*th % scharfer negativer Dip
    spec = abs(specCplx);
    disp('     -> choose abs(Spec)');
    FitUseRealVal = false;
else
    spec = real(specCplx);
    disp('     -> choose real(Spec)');
    FitUseRealVal = true;
end
%spec=abs(spec);
% spec=real(spec);


Y_int = cumtrapz(faxis,spec,1);


% Fit Parameter
% %       A       Z     OS   g    f0          fcenter
% lb = [-10000, -5000, -10,  0, fcenter-100,  fcenter-100];
% ub = [  1000,  1000,  50, 50, fcenter+100,  fcenter+100];
% x0 = 0.5*(lb + ub);
%      A       OS   g    f0,         Z    
lb = [0     ,  -10,  0, fcenter-100, -5];
ub = [1     ,   10,  5, fcenter+100,  5];
x0 = 0.5*(lb + ub);

% %       A       OS   g    f0          
% lb = [0     ,  -10,  0, fcenter-100];
% ub = [  1000,   50, 50, fcenter+10];
% x0 = 0.5*(lb + ub);


% Lint = @(A,Z,OS,g,f0,fcenter,x) A/pi*atan((x-f0)/g)+OS + Z*(x-fcenter);
% % Lint = @(A,g,f0,OS,f) A/pi*atan((f-f0)/g)+OS + Z*(f-fcenter);
% % Lint=@(f) IntLor(x,A,Z,OS,g,f0,fcenter);
% 
% ft3 = fittype(Lint, ...
%                 'problem','fcenter', ...
%                 'coefficients',{'A','Z','OS','g','f0'}, ...
%                 'independent','x');
% 
% fo3 = fitoptions('Method','NonlinearLeastSquares','Lower',lb,'Upper',ub,'StartPoint',x0);
% [fitres,gof] = fit(faxis,Y_int,ft3,fo3)

% Optimization options
tol=1e-14;
options = optimoptions(@fmincon, ...
    'Display', 'final', ...
    'Algorithm', 'interior-point', ...
    'UseParallel', true,'StepTol',tol,'OptimalityTol',tol,'FunctionTol',tol,...
    'MaxFunction',inf,'Maxiter',200);

% inp_func=@(x,taxis) opt_simulate_fid(x, taxis);
objFunc=@(x) opt_objective(x,fcenter, faxis, Y_int);

% Constraints
ceq = @(x) [];
c_ineq = @(x)opt_constraint(x,faxis);
nonlinfcn = @(x) deal(c_ineq(x), ceq(x));

[x_opt,fval,exitflag,output] = fmincon(objFunc,x0,[],[],[],[],lb,ub,nonlinfcn,options);

fid = opt_simFID(x_opt,faxis);
print_x(x_opt);

A = x_opt(1);
OS = x_opt(2);
g = x_opt(3);
f0 = x_opt(4);
Z = x_opt(5);

LorMax = A/(pi*g)+Z;
LorFWHM = 2*sqrt(g*A/(pi*(A/(2*pi*g) -Z)) -g^2);


Fit.Optimizer.fval = fval;
Fit.Optimizer.exitflag = exitflag;
Fit.Optimizer.output = output;
Fit.Optimizer.lb = lb;
Fit.Optimizer.ub = ub;
Fit.Optimizer.x0 = x0;
Fit.Optimizer.options = options;

Fit.NMRAmp = LorMax;
Fit.NMRfreq = f0;
Fit.NMRfwhm = LorFWHM;
Fit.param.A = A;
Fit.param.OS = OS;
Fit.param.G = g;
Fit.param.Z = Z;
Fit.FitUseRealVal=FitUseRealVal;

Fit.Spec_old = [faxis specCplx];
Fit.Spec_fit = [faxis,fid ];
Fit.TimeData = [taxis, ydata];

% figure;
% tiledlayout(2,1);
% ax1=nexttile();
% hold on;
% yyaxis left;
% plot(faxis, spec);
% ylabel('Measurement');
% yyaxis right;
% plot(faxis, fid);
% ylabel('Optimizer');
%  title('FID');
% xlim([-1000 1000]+fcenter);
% ax2=nexttile();
% hold on;
% plot(faxis, Y_int);
% plot(faxis, opt_simFIDint(x_opt,faxis));
% legend('Measured','Simulated');
% title('Integral');
% xlim([-1000 1000]+fcenter);
% linkaxes([ax1,ax2],'x');


end

function fid = opt_simFID(x,faxis)
A = x(1);
OS = x(2);
g = x(3);
f0 = x(4);
Z = x(5);

fid = A/pi * g./((faxis-f0).^2+g^2) + Z;

end

function Lint = opt_simFIDint(x,faxis)
    % A = x(1);
    % Z = x(2);
    % OS = x(3);
    % g = x(4);
    % f0 = x(5);
    % %fcenter = x(6);
    % fcenter =f0;
    % Lint = A/pi*atan((faxis-f0)/g)+OS + Z*(faxis-fcenter);

     A = x(1);
     % Z = x(2);
     OS = x(2);
     g = x(3);
     f0 = x(4);
     Z = x(5);
    % %fcenter = x(6);
    % fcenter =f0;
    Lint = A/pi*atan((faxis-f0)/g)+OS + Z*(faxis-f0);

end

function obj = opt_objective(x,fcenter, faxis, ydata)
    Lint = opt_simFIDint(x,faxis);

    % Maske/Gewichtung
    fspan = 1000;
    [istart] = findClosestIndex(faxis,fcenter-fspan);
    [istopp] = findClosestIndex(faxis,fcenter+fspan);
    residual = Lint(istart:istopp) - ydata(istart:istopp);
    % residual = Lint - ydata;
    obj = sum(abs(residual(:)).^2);  % Sum of squared residuals
end

function c_ineq = opt_constraint(x,faxis)

    spec = opt_simFID(x,faxis);
    [~,maxi] = max(abs(real(spec)));
    extrema = real(spec(maxi));

    % extrema needs to be positive -> extrema>0 -> -1*extrema < 0
    c1 = -1*extrema;
    c_ineq = [c1]; 
end

function print_x(x)
% A = x_opt(1);
% % Z = x(2);
% OS = x_opt(2);
% g = x_opt(3);
% f0 = x_opt(4);

disp([' Result: Amp = ' num2str(round(x(1),4,"significant")) ' au | Freq = ' num2str(round(x(4)/1000,4)) ' kHz | ' ... 
            ' g = '  num2str(round(x(3),4,"significant")) ' | OS = ' num2str(round(x(2),4,"significant")) ' | Z = '  num2str(round(x(5),4,"significant"))]);
end