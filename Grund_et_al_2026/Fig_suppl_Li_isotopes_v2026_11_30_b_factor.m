clear,clf
fig1 = figure(1);
set(fig1, 'PaperUnits', 'centimeters');

% A4 page size
set(fig1, 'PaperSize', [21, 29.7]);

% Place figure centered with custom size
Fig2Width  = 18; % cm
Fig2Height = 22; % cm
leftMargin    = (21 - Fig2Width) / 2;
bottomMargin  = (29.7 - Fig2Height) / 2;

set(fig1, 'PaperPosition', [leftMargin, bottomMargin, Fig2Width, Fig2Height]);
tiledlayout(3,1,"Padding","tight","TileSpacing","none")
leg_name = {};
for i_run = 1:6
    if i_run == 1
        load('run_2026_12_01_nx200_nt1e6_Pe1e2_n2_eps1e_6_b_001');
        ax1 = nexttile;
        errorbar(sample,Amp,err_ts,'horizontal','ok','LineWidth',1),hold on
        ax2 = nexttile;
        errorbar(sample,cLi_sample,err_cLi,err_cLi,err_ts,err_ts,'ok','LineWidth',1),hold on,
        ax3 = nexttile;
        errorbar(sample,dLi_sample,err_dLi,err_dLi,err_ts,err_ts,'ok','LineWidth',1),hold on,
        line_color = 'k';
        line_style = '-';
        line_width = 1;
    elseif i_run == 2
        load('run_2026_12_01_nx200_nt1e6_Pe1e2_n2_eps1e_6_b_01');
        line_color = [0.5, 0.5, 0.5];
        line_style = ':';
        line_width = 1;
    elseif i_run == 3
        load('run_2026_12_01_nx200_nt1e6_Pe1e2_n2_eps1e_6_b_1');
        line_color = [0.5, 0.5, 0.5];
        line_style = '-.';
        line_width = 1;
    elseif i_run == 4
        load('run_2026_12_01_nx200_nt1e7_Pe1e3_n2_eps1e_6_b_001');
        line_color = 'k';
        line_style = '-';
        line_width = 1;
    elseif i_run == 5
        % load('run_2026_11_24_nx100_nt1e5_Pe1e3_n2_eps1e_6')
        load('run_2026_12_01_nx200_nt1e7_Pe1e3_n2_eps1e_6_b_01');
        % load('run_2026_12_01_nx200_nt1e7_Pe1e3_n2_eps1e_6_b_05');
        line_color = 'k';
        line_style = ':';
        line_width = 1;
    elseif i_run == 6
        % load('run_2026_11_30_nx200_nt1e8_Pe1e5_n4_eps1e_3');
        load('run_2026_12_01_nx200_nt1e7_Pe1e3_n2_eps1e_6_b_05');
        line_color = 'k';
        line_style = '-.';
        line_width = 1;
    end
    R2_fit = 1*sum((interp1(x,Amph_evol',sample)-Amp').^2)/numel(sample) ...
        + 0*sum((interp1(x,Cs6_evol'+Cs7_evol',sample)-cLi_sample').^2)/numel(sample) ...
        + 0*sum((interp1(x,dLi7_evol',sample)-dLi_sample').^2)/numel(sample);
    [min_fit,it_best] = min(R2_fit);
    leg_name = [leg_name, ['Pe = ' num2str(Pe) ', t* = ' num2str(t_dl_evol(it_best),'%2.2f') ', b = ' num2str(b)]];
    plot(ax1,x,Amph_evol(it_best,:),'Color',line_color,'LineStyle',line_style,'LineWidth',line_width),axis(ax1,[0 1.5 0 0.5]),ax1.XTickLabel = [];ax1.YTickLabel{1} = [];    set(ax1,'FontSize',12)
    ylabel(ax1,'Amphibole volume fraction')
    plot(ax2,x,Cs6_evol(it_best,:)+Cs7_evol(it_best,:),'Color',line_color,'LineStyle',line_style,'LineWidth',line_width),
    ylabel(ax2,'whole rock Li [\mug/g]'),axis(ax2,[0 1.5 3 10]),set(ax2,'FontSize',12),ax2.XTickLabel = [];ax2.YTickLabel{1} = [];
    plot(ax3,x,dLi7_evol(it_best,:),'Color',line_color,'LineStyle',line_style,'LineWidth',line_width),axis(ax3,[0 1.5 4 10]),ax3.YTickLabel{end} = [];set(ax3,'FontSize',12)
    ylabel(ax3,'\delta ^{7}Li [‰]')
    drawnow
end
legend(ax2,['data',leg_name],'Location','northeast','FontSize',12)
text(ax1, 0.01, 0.02, {'n = 2','b = 0.001'}, ...
    'Units', 'normalized', ...   % Coordinates relative to axes
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 12, ...
    'BackgroundColor', [1 1 1], ...
    'EdgeColor', 'k');
print('-f1','Fig_b_fact','-depsc','-r600')
print('-f1','Fig_b_fact','-dpdf','-r600')
print('-f1','Fig_b_fact','-dtiff','-r600')