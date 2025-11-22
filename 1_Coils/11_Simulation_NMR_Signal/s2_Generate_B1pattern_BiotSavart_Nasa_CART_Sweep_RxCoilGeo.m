%%%%%%%%%%%%%%%%%%%%
%   Estimation overall NMR Signal 
%   Step 2: Calculate B1 of the Rx Coil (in order to use reciprocity principle)
%   Solving Biot-Savart to calculate the field
%%%%%%%%%%%%%%%%%%%%

clc; close all; clear all;

% USER Settings
nLayer_sw = 1:1:20;             %   Sweep number of layers, if only one coil should be calculated -> set nLayer_sw=5 (e.g if 5 is the wanted amount)
rCu_sw = (0.1:0.1:1)/2*1e-3;    % m, Sweep radius wire, if only one coil should be calculated -> set rCu_sw=0.5 (e.g if 0.2 is the wanted size)
phi_max = 70;                   % °, limitation coil along z-axis (geometric constraint)
plot_Coil = false;              % true/false, plot coil (time consuming when sweep is on, but good for debugging)
rIn_sw =(6.6  +  0.6)*1e-3;     % m, Radius coil former (water sample + wall thickness, here 6.6mm + 0.6mm container wall). it sweep -> set to array
stepsize = 500e-6;              % m, Stepsize calcuation magnetic field (0.5 to 1mm recommended)

% Physical constants
% Wire
sigmaCu = 58e6;         %S/m, spec. conductivity copper
rhoCu = 1/sigmaCu;      %Ohm*m, spec. resistivity copper



for iRFOV = 1:length(rIn_sw)

rIn = rIn_sw(iRFOV);

dx = -1*rIn:stepsize:rIn;
dy = -1*rIn:stepsize:rIn;
dz = -1*rIn:stepsize:rIn;
[coor_dx,coor_dy,coor_dz] = meshgrid(dx,dy,dz);
mask = zeros(size(coor_dx));
mask(coor_dx.^2+coor_dy.^2+coor_dz.^2<= rIn^2) = 1;
mask(mask==0)=NaN;
coor_dx(isnan(mask))=NaN;
coor_dy(isnan(mask))=NaN;
coor_dz(isnan(mask))=NaN;


foldername = ['Sim_Bperp_diffCoil_R=' strrep(num2str(rIn*1e3),'.','p') 'mm'];
mkdir(foldername);

for ir=1:length(rCu_sw)
    disp(['==== ==== Step r = ' num2str(ir) ' of ' num2str(length(rCu_sw))]);
    for in=1:length(nLayer_sw)
        disp(['...Step n = ' num2str(in) ' of ' num2str(length(nLayer_sw))]);

        tic;

        rCu = rCu_sw(ir);
        nLayer = nLayer_sw(in);

        ACu = pi*(rCu)^2;

        [coorlist,coorlist_vec] = getLoops(rIn, phi_max,nLayer,rCu,plot_Coil);

        %% Calc L
        [M,Mtot,R,Rtot] = getEParam(coorlist_vec,rCu,ACu,rhoCu);


        %% Calc B1 Field
        [Bx,By,Bz] = getBField_CART(coorlist_vec,coor_dx,coor_dy,coor_dz);


        %% Abspeichern
        % clear i sigmaCu coorlist;

        save([foldername '/Bperp_nLAyer=' num2str(nLayer) '_Rcu=' num2str(rCu*1000) 'mm_phi=' num2str(phi_max) 'grd_step=' num2str(stepsize*1e6) 'um.mat']);
        toc;

    end
end



end




%% Functions

function[Bx,By,Bz] = getBField_CART(coorlist_vec,coor_dx,coor_dy,coor_dz)
% Calculate magnetic field using Biot Savart

Bx = zeros(size(coor_dx));
By=Bx;
Bz=Bx;

for i=1:length(coorlist_vec)
    %   alt
    %   x = coorlist_vec(i,3);
    %   y = coorlist_vec(i,4);
    %   neu: z' = x | y' = y
    zloop = coorlist_vec(i,3); % = Radius
    yloop = coorlist_vec(i,4);
    [Bx_tmp, By_tmp, Bz_tmp] = Calc_BiotSavart_Nasa_CART(coor_dx,coor_dy,coor_dz,yloop,zloop);
    Bx = Bx + Bx_tmp;
    By = By + By_tmp;
    Bz = Bz + Bz_tmp;
end

end



function[M,Mtot,R,Rtot] = getEParam(coorlist_vec,rCu,ACu,rhoCu)
% Calculate Inductivity and DC Resistance

M = zeros(length(coorlist_vec(:,1)));

for i1=1:length(coorlist_vec(:,1))

    parfor i2=1:length(coorlist_vec(:,1))

        r1 = coorlist_vec(i1,3);
        r2 = coorlist_vec(i2,3);
        h = coorlist_vec(i1,4) - coorlist_vec(i2,4);

        if i1==i2
            M(i1,i2) = getSelfInductance(r1,rCu);
        else
            M(i1,i2) = getMutInductance(r1,r2,h);
        end
    end
end
Mtot = sum(M,'all');

R = [];

for i1=1:length(coorlist_vec(:,1))
    r1 = coorlist_vec(i1,3);

    U = 2*pi*r1;

    R_temp = rhoCu*U/ACu;
    R=[R; R_temp];
end
Rtot = sum(R,'all');

end



function[coorlist,coorlist_vec] = getLoops(rIn, phi_max,nLayer,rCu,drawFig)
% Get Vector List of all Loop Positions

dCu = 2*rCu;
phi_max = deg2rad(phi_max);

phi_sum = 2*phi_max;
phi_part = phi_sum/(2*pi);

coorlist = {};
coorlist_vec = [];

for i=1:nLayer
    rRow = rIn + rCu + dCu*(i-1);

    U_temp = 2*pi*rRow;
    U_temp_part = phi_part* U_temp;

    nRow = floor(U_temp_part/dCu);

    phi_unit= dCu/U_temp*2*pi;

    if mod(nRow,2)==0 % gerade

        phi0 = -1*(nRow/2)*phi_unit;
    else
        phi0 = -1*((nRow-1)/2)*phi_unit;
    end

    phi_list = (phi0:phi_unit:abs(phi0))';

    coor = [phi_list ones(length(phi_list),1)*rRow];

    [xx,yy] = Polar2Cart(phi_list,ones(length(phi_list),1)*rRow);

    coorlist{i} = [coor xx yy];
    coorlist_vec = [coorlist_vec; coor xx yy];
end


if drawFig==true
    figure;
    hold on;
    viscircles([0,0],rIn,'Color','b');
    rline = 10e-3;

    line([0 rline*cos(phi_max)],[0 rline*sin(phi_max)],'Color','k','LineStyle','--');
    line([0 rline*cos(-1*phi_max)],[0 rline*sin(-1*phi_max)],'Color','k','LineStyle','--');
    line([0 -1*rline*cos(phi_max)],[0 rline*sin(phi_max)],'Color','k','LineStyle','--');
    line([0 -1*rline*cos(-1*phi_max)],[0 rline*sin(-1*phi_max)],'Color','k','LineStyle','--');


    for i=1:nLayer
        coor = coorlist{i};

        [x,y] = Polar2Cart(coor(:,1),coor(:,2));

        %     x = coor(:,2).*sin(coor(:,1));
        %     y = coor(:,2).*cos(coor(:,1));

        for i2=1:length(coor)
            center = [x(i2) y(i2)];
            viscircles(center,rCu);
            center = [-1*x(i2) y(i2)];
            viscircles(center,rCu);
        end
    end

    axis equal;
end

    function[xx,yy] = Polar2Cart(a,r)
        xx = r.*cos(a);
        yy = r.*sin(a);
    end

end



function[L] = getSelfInductance(r1,rCu)
% Calculate self inductance of a single loop 

% r1 = Radius loop (meter)
% rCu = Radius copper wire (meter)
% Source: book NMR Probeheads (Mispelter), equation 10.12

% Convert to mm
r1= 1000*r1;
rCu = 1000*rCu;

d1  =2*r1;
dCu = 2*rCu;

k = d1/(d1-dCu)*sqrt(1-(2*dCu)/(d1));
m = k*k;
[K,E] = ellipke(m);
L = pi/5 * d1*sqrt(1-(2*dCu)/(d1))*((2/k-k)*K-2/k*E); %in nH

L = L*1e-9; %Henry
end


function[M] = getMutInductance(r1,r2,h)
% Calculate mutual inductance between two loops (aligned z axis)

% r1 = Radius loop (meter)
% rCu = Radius copper wire (meter)
% Source: book NMR Probeheads (Mispelter), equation 10.12

 
% r1 = Radius loop 1 (meter)
% r2 = Radius loop 2 (meter)
% h = coax distance both loops (meter)
% Source: book NMR Probeheads (Mispelter), equation 10.17

% Convert to mm
r1= r1*1000;
r2= r2*1000;
h= h*1000;

d1 = 2*r1;
d2 = 2*r2;

k = 2* sqrt((d1*d2)/(4*h^2+(d1+d2)^2));
m = k*k;
[K,E] = ellipke(m);

M = 0.2*pi*sqrt(d1*d2)*((2/k-k)*K-2/k*E); %in nH

M = 1e-9*M; %Henry
end

function [Bx, By, Bz] = Calc_BiotSavart_Nasa_CART(x,y,z,ypos,R)
% CALC_BIOTSAVART_NASA: Calculation Loop in cartesian coordinates 
% x,y,z: coordinates, in Meter, may be matrix in form of a Meshgrids 
% y_pos: Position of the Loop
% R: Radius coil, in Meter

% Calculation of the magnetic field o a single loop 
% Using simpson formula: https://ntrs.nasa.gov/api/citations/20010038494/downloads/20010038494.pdf
% Calculation for 1A, linear scaling possible

% Definition of cart coordinate system:
%	coil lyies in the xz-plane, yaxis vertical on center point.
%	current flows clock wise through coil (right hand rule - thumb along y-axis)

% physical constants
mu0 = 4*pi*1e-7; %N/A², 
I = 1;  %A, Strom

% Calculate correct position of the coil: coordinate transformation with linear shift along y-axis
y_loop = y-ypos;

% Convention in the original paper:
C = mu0*I/pi;
a = R;
rho = sqrt(x.^2+z.^2);
r = sqrt(x.^2+y_loop.^2+z.^2);
alpha = sqrt(a.^2+r.^2-2*a*rho);
beta =  sqrt(a.^2+r.^2+2*a*rho);
k = sqrt(1-(alpha.^2)./(beta.^2));
m = k.^2;
%m=k;
[K,E] = ellipke(m);

Faktor_By = C./(2 * alpha.^2 .* beta);
Faktor_Bz = (C .* y_loop .* z) ./ (2 * alpha.^2 .* beta .* rho.^2);
Faktor_Bx = (C .* y_loop .* x) ./ (2 * alpha.^2 .* beta .* rho.^2);


try
    sz = size(x);
    midy = ceil(sz(2)/2); 
    midz = ceil(sz(3)/2); 
    Faktor_Bz(:,midy,midz) = zeros(size(Faktor_Bz(:,midy,midz)));	
    Faktor_Bx(:,midy,midz) = zeros(size(Faktor_Bx(:,midy,midz)));	

catch
end

% Calculate overall magentic field
By = Faktor_By .* ( (a^2 - r.^2) .* E + alpha.^2 .* K);
Bz = Faktor_Bz .* ( (a^2 + r.^2) .* E - alpha.^2 .* K);
Bx = Faktor_Bx .* ( (a^2 + r.^2) .* E - alpha.^2 .* K);

end