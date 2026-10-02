function[fom,optphase] = calcFOM_Integral(phase,fft_phase,FFT_freq,freq_chosen,showplot)
% ideal Phase:
% Integral real part maximal, integral imaginary close to 0
% -> FOM = integ(Real)/integ(Imag)

f_center = mean(freq_chosen);
freq_chosen_2 = f_center+range(freq_chosen)*[-1 1]*0.1;

[i1] = findClosestIndex(FFT_freq,freq_chosen_2(1));
[i2] = findClosestIndex(FFT_freq,freq_chosen_2(2));

realstuff0 = real(fft_phase(i1:i2,:));
imagstuff0 = imag(fft_phase(i1:i2,:));

realstuff0 = movmean(realstuff0,20);
imagstuff0 = movmean(imagstuff0,20);

realstuff1 = getArea(FFT_freq(i1:i2),realstuff0);
imagstuff1 = getArea(FFT_freq(i1:i2),imagstuff0);

phase_interp = min(phase)  : deg2rad(1) : max(phase);

realstuff2 = interp1(phase,realstuff1,phase_interp,'spline');
imagstuff2 = interp1(phase,imagstuff1,phase_interp,'spline');

realstuff21 = abs(realstuff2);
imagstuff21 = abs(imagstuff2);

realstuff3 = realstuff21/max(realstuff21);
imagstuff3 = imagstuff21/max(imagstuff21);

fom = abs(realstuff3./imagstuff3);

fom_mapped = zeros(size(fom))*NaN;
for i=1:length(fom_mapped)
    if realstuff2(i)>0
        fom_mapped(i)=fom(i);
    end
end
fom = fom/max(fom);
fom_mapped = fom_mapped/max(fom_mapped);

% Ideal Phase
[~,optIX] = max(fom_mapped,[],'omitnan');
optphase = rad2deg(phase_interp(optIX));

if showplot==true

    figure;
    yyaxis left;
    hold on;
    plot(rad2deg(phase_interp),realstuff3,'-x');
    plot(rad2deg(phase_interp),imagstuff3,'--o','Color','k');
    yyaxis right;
    hold on;
    plot(rad2deg(phase_interp),fom,'-x','LineWidth',0.5);
    plot(rad2deg(phase_interp),fom_mapped,'-o','Color','k','LineWidth',2);
    legend('real','imag','fom','fom with real>0');
    title('FOM Integral');

end

end



function[area] = getArea(f,FF)
    
    area=[];
    for i1=1:length(FF(1,:))
        temp=0;
        for i2=2:length(f)
            df = f(i2)-f(i2-1);
            dFF = FF(i2,i1);
            temp = temp + df*dFF;
        end
        area = [area temp];
    end
end
