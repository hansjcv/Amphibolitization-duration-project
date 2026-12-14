clear,fig1 = figure(1);clf
muf  = 1e-4;
Lc   = 0.32;
DLi  = 2.68e-8;
t_c  = Lc^2/DLi;    
Pfluid = logspace(3,7,200);
leg_name = {};
for i_run = 1:3
    if i_run == 1
        load('run_261207_Pe1_n2_nx200_nt2800');
    elseif i_run == 2
        load('run_2026_12_02_nx200_nt1e5_Pe10_n2_eps1e_6_b_001_x_scr_88_200');
    elseif i_run == 3
        % load('run_2026_12_01_nx200_nt5e5_Pe70_n2_eps1e_6_b_001_x_scr_05_500');
        load('run_2026_12_04_nx200_nt1e5_Pe30_n2_eps1e_6');
    elseif i_run == 4
        % load('run_2026_12_02_nx200_nt1e6_Pe1e2_n2_eps1e_6_b_001_x_scr_04_50');
        % load('run_2026_12_02_nx200_nt1e6_Pe1e2_n2_eps1e_6_b_001_x_scr_04_50');
        load('run_261210_Pe10000_n2_nx200_nt20000000');
    end   
    R2_fit   = sum((interp1(x,Amph_evol',sample)-Amp').^2)/numel(sample);
    [R2_min,it_min] = min(R2_fit); 
    t      = t_dl_evol(it_min)*t_c;    
    k0     = Pe*muf*DLi./Pfluid;
    t_dl_all(i_run) = t_dl_evol(it_min);
    Pe_all(i_run) = Pe;
    % loglog(k0*phi(1)^n,Pfluid,'LineWidth',2),hold on    
    % yyaxis left , 
    loglog(k0*phi(1)^n,(Pfluid/1e6)/(Lc/1e3),'-','LineWidth',2),hold on
    % loglog(k0*phi(1)^n,(Pfluid/1e6)/(Lc))
    % loglog(k0*(2.14e-3)^n,Pfluid/Lc/1e6,'LineWidth',1,'LineStyle','-'),hold on
    leg_name = [leg_name,['Pe = ' num2str(Pe), ', t ~ ' num2str(t/3600/24,'%2.0f') ,' days']];
end
% yyaxis right,set(gca,"YScale","log"),cla
% legend(leg_name)
axis tight
% fill([1e-18,1e-16,1e-16,1e-18],[1e3,1e3,1e8,1e8],[0.5,0.5,0.5],'LineStyle','--','FaceAlpha',0.1),hold on
% yyaxis left,
fill([1e-18,1e-16,1e-16,1e-18],[1e1,1e1,3e1,3e1],[0.5,0.5,0.5],'LineStyle','-','FaceAlpha',0.1),hold on
fill([1e-21,1e-15,1e-15,1e-21],[19,19,1000,1000],[0,0,0.5],'LineStyle','-','FaceAlpha',0.1),hold on
% yyaxis left,
plot([1e-20,1e-20],[3 3e4],'--k')
% yyaxis left,
plot([1e-19,1e-19],[3 3e4],':k')
% ylabel('Pf (Pa)'),xlabel('log permeability (m^2)')
% axis([1e-23 1e-15 3e-3 3e2])
% yyaxis left,
ylabel('\Delta P_f / L_c (MPa/km)'),xlabel('transient amphibolite permeability (m^2)')
grid minor
legend([leg_name ,'Ingebritsen & Manning (2010)','Schmalholz et al (2024) (min-max dP/dL)', 'Gilbert & Bona (2016)', 'Matsumoto & Shigematsu (2018)'],'FontSize',8)
figure(2)
Pe_vec = linspace(-3,4,200);
t_dl_interp = interp1(log10(Pe_all),log10(t_dl_all),Pe_vec,'linear','extrap');
[Pf_2d,t2d] = ndgrid(Pfluid,10.^(t_dl_interp));
[~,Pe2d] = ndgrid(Pfluid,10.^(Pe_vec));
dPdL = Pf_2d/Lc/1e6;
k0   = Pe2d.*muf*DLi./Pf_2d;
k    = k0*phi(1)^n;
t    = t_c*t2d;
Vf_m_s = Lc./t;
Vf_cm_y = 100*Lc./(t/24/3600/365.25);
t_sec = t;
% contourf(dPdL,Vf_cm_y,log10(k)),set(gca,'XScale','log','YScale','log'),colorbar
% contourf(dPdL,Vf_cm_y,log10(k)),set(gca,'XScale','log','YScale','log'),colorbar
[c,h] = contour(dPdL,Vf_cm_y,log10(k),-23:1:-15,'k');set(gca,'XScale','log','YScale','log')%,colorbar
clabel(c,h);
% loglog(dPdL,Vf_m_s,'-'),

% xlabel('log dP/dL (MPa/m)'),ylabel('log Vfront (cm/y)')
% loglog(dPdL,t_sec,'-')
% xlabel('log dP/dL (MPa/m)'),ylabel('log t (sec)'),legend(num2str(k'))
axis tight
axis([5e-3 5e1 5e-2 1e3])

set(fig1, 'PaperUnits', 'centimeters');
% A4 page size
set(fig1, 'PaperSize', [21, 29.7]);
% Place figure centered with custom size
Fig2Width    = 14; % cm
Fig2Height   = 18; % cm
leftMargin   = (21 - Fig2Width) / 2;
bottomMargin = (29.7 - Fig2Height) / 2;
set(fig1, 'PaperPosition', [leftMargin, bottomMargin, Fig2Width, Fig2Height]);
print('-f1','Fig_7','-depsc','-r600')
print('-f1','Fig_7','-dtiff','-r600')
print('-f1','Fig_7','-dpdf','-r600')