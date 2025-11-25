close all; clear; clc;

%load
%insert in bande_picchi the two limit frequnecy of the band where the peak
%is
bande_picchi = [50 92; 93 156;156 164; 204 212; 221 229; 250 259; 260 270; 310 337; 338 351; 370 399; 399 413; 413 418; 498 507; 507 512; 512 533;533 539; 541 549; 549 556; 560 565; 596 614; 631 686; 686 688; 758 778; 796 808; 808 840; 841 857; 1057 1078; 1078 1080; 1080 1088; 1090 1121; 1121 1126; 1131 1151; 1151 1243; 1243 1247; 1297 1333; 1383 1474];


Npicchi = size(bande_picchi,1);
omega = 2*pi*freq;
f0 = zeros(Npicchi,1);
zeta0 = zeros(Npicchi,1);
A0 = zeros(Npicchi,1);
f_opt = zeros(Npicchi,1);
zeta_opt = zeros(Npicchi,1);
A_opt = zeros(Npicchi,1);
Rh_opt = 0;
Rl_opt = 0;

for i = 1:Npicchi
    idx_band = freq >= bande_picchi(i,1) & freq <= bande_picchi(i,2);
    freq_band = freq(idx_band);
    omega_band = 2*pi*freq_band;
    FRF_band = FRF(idx_band);
    
    [~, idx_max] = max(abs(FRF_band));
    f0(i) = freq_band(idx_max);
    omega0 = 2*pi*f0(i);


    mag_3dB = max(abs(FRF_band))/sqrt(2);
    idx_3dB = find(abs(FRF_band) >= mag_3dB);
    if numel(idx_3dB)>=2
        f1 = freq_band(idx_3dB(1));
        f2 = freq_band(idx_3dB(end));
        zeta0(i) = (f2 - f1)/(2*f0(i));
    else
        [~, idx_peak] = max(FRF_band);
        G_jk = FRF_band(idx_max);
        phase_rad = unwrap(angle(G_jk)); 
        dphi_domega = gradient(phase_rad, omega0); 
        zeta0(i) = -1/(omega0 * dphi_domega) ;
    end

    FRFmax = FRF_band(idx_max);
  
    H = -omega_band.^2 ./ (omega0^2 - omega_band.^2 + 2i*zeta0(i)*omega0.*omega_band);
    A0(i) = (H'*H)\(H'*FRF_band(:));

    x0 = [f0(i); zeta0(i); A0(i)];
         options = optimoptions('lsqnonlin','MaxFunEvals',1e7,'MaxIter',1e7,'TolFun',1e-9,...
        'TolX',1e-10,'StepTolerance',1e-12,'Display','iter');
    fun = @(x)computeResidualFRF(x, omega_band,FRF_band);
    [x_opt, resnorm] = lsqnonlin(fun, x0,[] ,[] , options);
    f_opt(i) = x_opt(1);
    zeta_opt(i) = x_opt(2);
     A_opt(i) = x_opt(3);
   
end


FRF_opt = zeros(size(FRF));
for i = 1:Npicchi
        omega_n_i = 2*pi*f_opt(i);
        FRF_opt = FRF_opt - omega.^2* A_opt(i) ./ (omega_n_i^2 - omega.^2 + 2*1i*zeta_opt(i)*omega_n_i.*omega);   
end

x0 = [Rh; Rl];
fun = @(x)universalresiudal(x,FRF_opt, omega,FRF);
x_opt = lsqnonlin(fun, x0);
FRF_opt = FRF_opt + x_opt(1) + x_opt(2)./omega.^2;


figure;
semilogy(freq, abs(FRF), 'k', 'LineWidth', 1.2); hold on;
semilogy(freq, abs(FRF_opt), 'g-', 'LineWidth', 1.2);
xlabel('Frequenza [Hz]');
xlim([10 1500])





function e = computeResidualFRF(x, omega, FRF)
    
    f = x(1);
    zeta = x(2);
    A = x(3);  
 
    omega_n = 2 * pi * f;          
    denom = omega_n^2 - omega.^2 + 2i*zeta*omega_n.*omega;
    
    
    FRF_model = -(omega.^2) .* (A ./ denom);
  
    res_real = real(FRF - FRF_model);
    res_imag = imag(FRF - FRF_model);
    
    avg_mag = mean(abs(FRF));
    if avg_mag > 0
        res_real = res_real / avg_mag;
        res_imag = res_imag / avg_mag;
    end
    
    e = [res_real, res_imag];
end



function e = universalresiudal(x,FRF_opt, omega, FRF)
    
    Rh = x(1);
    Rl = x(2);
    
    FRF_opt = FRF_opt + Rh + Rl ./omega.^2;
    res_real = real(FRF- FRF_opt);
    res_imag = imag(FRF - FRF_opt);
    
    avg_mag = mean(abs(FRF));
    if avg_mag > 0
        res_real = res_real / avg_mag;
        res_imag = res_imag / avg_mag;
    end
    
    e = [res_real, res_imag];
end
