clear,fig1 = figure(1);clf
muf      = 1e-4;
DLi      = 2.68e-8;
Pfluid   = [1e4,1e5,1e6,1e7];
t        = 21*3600*24;
leg_name = {};
for i_run = 1:11
    if i_run == 1
        load('run_261207_Pe1_n2_nx200_nt2800');
    elseif i_run == 2
        load('run_2026_12_04_nx200_nt1e5_Pe2_n2_eps1e_6');
    elseif i_run == 3
        load('run_2026_12_04_nx200_nt1e5_Pe3_n2_eps1e_6');
    elseif i_run == 4
        load('run_2026_12_04_nx200_nt1e5_Pe5_n2_eps1e_6');
    elseif i_run == 5
        load('run_2026_12_02_nx200_nt1e5_Pe10_n2_eps1e_6_b_001_x_scr_88_200');
    elseif i_run == 6
        load('run_2026_12_04_nx200_nt1e5_Pe20_n2_eps1e_6');
    elseif i_run == 7
        load('run_2026_12_04_nx200_nt1e5_Pe30_n2_eps1e_6');
    elseif i_run == 8
        load('run_2026_12_01_nx200_nt1e5_Pe50_n2_eps1e_6_b_001');
    elseif i_run == 9
        load('run_2026_12_01_nx200_nt5e5_Pe70_n2_eps1e_6_b_001_x_scr_05_500');
    elseif i_run == 10
        load('run_2026_12_01_nx200_nt5e5_Pe80_n2_eps1e_6_b_001_x_scr_05_500');
    elseif i_run == 11
        load('run_2026_12_02_nx200_nt1e6_Pe1e2_n2_eps1e_6_b_001_x_scr_04_50');
    elseif i_run == 12
        load('run_2026_12_01_nx200_nt1e7_Pe1e3_n2_eps1e_6_b_001');
    end
    R2_fit   = sum((interp1(x,Amph_evol',sample)-Amp').^2)/numel(sample);
    [R2_min,it_min] = min(R2_fit);
    t_c(i_run)       = t/t_dl_evol(it_min);
    Pe_all(i_run)    = Pe;
end
Lc = sqrt(t_c*DLi);
Lc_data = [0.1,0.15,0.2,0.25,0.32,0.35,0.4,0.45];
for i_P = 1:numel(Pfluid)
    k0 = Pe_all*muf*DLi./Pfluid(i_P);
    k0_interp = interp1(Lc,k0,Lc_data);
    if i_P == 1
        semilogy(Lc_data,k0_interp*phi(1)^n,'o-','MarkerSize',4,'MarkerFaceColor',[0 127 1]/255,'Color',[0 127 1]/255);hold on
    elseif i_P == 2
        semilogy(Lc_data,k0_interp*phi(1)^n,'o-','MarkerSize',4,'MarkerFaceColor',[127 0 1]/255,'Color',[127 0 1]/255);hold on
    elseif i_P == 3
        semilogy(Lc_data,k0_interp*phi(1)^n,'o-','MarkerSize',4,'MarkerFaceColor',[1  0  127 ]/255,'Color',[1  0  127 ]/255);hold on
    elseif i_P == 4
        semilogy(Lc_data,k0_interp*phi(1)^n,'o-','MarkerSize',4,'MarkerFaceColor',[0  0  0 ]/255,'Color',[0  0  0 ]/255);hold on
    end
    leg_name = [leg_name,['\Delta P_f = ' num2str(Pfluid(i_P)/1e6) ' MPa']];
end
legend(leg_name,'Location','southeast','FontSize',6)
xlabel('Reaction zone width (m)'),ylabel('permeability (m^2)')
set(gca,'Xlim',[0 0.5])
grid minor
text(gca, 0.02, 0.9, ['t = ' num2str(t/24/3600,'%2.1f') ' days'], ...
    'Units', 'normalized', ...   % Coordinates relative to axes
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 7, ...
    'BackgroundColor', [1 1 1], ...
    'EdgeColor', 'k','Interpreter','latex');
set(fig1, 'PaperUnits', 'centimeters');
% A4 page size
set(fig1, 'PaperSize', [21, 29.7]);
% Place figure centered with custom size
Fig2Width    = 10; % cm
Fig2Height   = 8; % cm
leftMargin   = (21 - Fig2Width) / 2;
bottomMargin = (29.7 - Fig2Height) / 2;
set(fig1, 'PaperPosition', [leftMargin, bottomMargin, Fig2Width, Fig2Height]);
print('-f1','Fig_7b','-depsc','-r600')
print('-f1','Fig_7b','-dtiff','-r600')
print('-f1','Fig_7b','-dpdf','-r600')