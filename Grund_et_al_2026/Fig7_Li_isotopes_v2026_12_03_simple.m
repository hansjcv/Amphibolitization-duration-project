clear,fig1 = figure(1);clf
muf  = 1e-4;
Lc   = 0.32;
DLi  = 2.68e-8;
t_c  = Lc^2/DLi;    
Pfluid = linspace(0.001,10,200)*1e6;
leg_name = {};
for i_run = 1:3
    if i_run == 1
        load('run_2026_11_30_nx200_nt1e5_Pe1_4_n2_eps1e_6');
    elseif i_run == 2
        load('run_2026_12_02_nx200_nt1e5_Pe10_n2_eps1e_6_b_001_x_scr_88_200');
    elseif i_run == 3
        load('run_2026_12_01_nx200_nt5e5_Pe70_n2_eps1e_6_b_001_x_scr_05_500');
    elseif i_run == 4
        load('run_2026_12_02_nx200_nt1e6_Pe1e2_n2_eps1e_6_b_001_x_scr_04_50');
    end   
    R2_fit   = sum((interp1(x,Amph_evol',sample)-Amp').^2)/numel(sample);
    [R2_min,it_min] = min(R2_fit); 
    t      = t_dl_evol(it_min)*t_c;    
    k0     = Pe*muf*DLi./Pfluid;
    loglog(k0*phi(1)^n,Pfluid/Lc/1e6,'LineWidth',2),hold on
    leg_name = [leg_name,['Pe = ' num2str(Pe), ', t ~ ' num2str(t/3600/24,'%2.0f') ,' days']];
end
legend(leg_name)
ylabel('\Delta P_f / L_c (MPa/m)'),xlabel('permeability (m^2)')
axis tight
grid minor
set(fig1, 'PaperUnits', 'centimeters');
% A4 page size
set(fig1, 'PaperSize', [21, 29.7]);
% Place figure centered with custom size
Fig2Width    = 10; % cm
Fig2Height   = 12; % cm
leftMargin   = (21 - Fig2Width) / 2;
bottomMargin = (29.7 - Fig2Height) / 2;
set(fig1, 'PaperPosition', [leftMargin, bottomMargin, Fig2Width, Fig2Height]);
print('-f1','Fig_7','-depsc','-r600')
print('-f1','Fig_7','-dtiff','-r600')
print('-f1','Fig_7','-dpdf','-r600')