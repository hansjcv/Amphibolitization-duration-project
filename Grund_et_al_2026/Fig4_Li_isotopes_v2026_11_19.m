clear,fig1 = figure(1);clf
%% Paper setup
paperwidth  = 21;
paperheight = 29.7;
Fig2Width   = 20; % cm
Fig2Height  = 16; % cm
tiledlayout(2,1,"Padding","tight","TileSpacing","none")
area_names    = {'Clino-amphibole','Ortho-amphibole','Biotite','Feldspar(C1)','Orthopyroxene','Clinopyroxene','Olivine','Garnet','Ilmenite'};
mineral_names = {'Cam','Oam','Bt','Fsp','Opx','Cpx','Ol','Grt','Ilm'};
area_color = [0  ,56,193,178,153,172,128,255,255;
              127,112,255,178,50,0,64,127,191;
              1  ,255,192,178,204,1,0,0,107]/255;
phs_id_order = [1,2,3,4,6,7,8,9,5];
%% Top figure
ax1 = nexttile(1);colormap jet   
load('run_2026_11_30_nx200_nt1e5_Pe1_4_n2_eps1e_6');
ar_plot = area(ax1,x,modes_evol{it_best}(:,phs_id_order),'FaceColor','flat','LineWidth',2);axis tight,hold on
cmap = colormap;
errorbar(ax1,sample,Amp,err_ts,'Horizontal','wd','MarkerSize',4,'LineWidth',1),hold on;axis(ax1,[0 1.5 0 1])
for i = 1:length(area_names)
    ip = find(strcmp(solids_all(phs_id_order),area_names(i)));
    ar_plot(ip).FaceColor = area_color(:,i);
end
plot(ax1,x,Pf_evol(it_best,:),'w','LineWidth',2),xlabel('x'),ylabel('$\tilde{P_f}$,volume fraction,$\phi$','Interpreter','latex'),
plot(x,phi,'w--','LineWidth',2)
legend([mineral_names,{'data'},{'$\tilde{P_f}$'},{'\phi'}],'Color','k','TextColor','w','Interpreter','latex')
%% Bottom figure
ax2 = nexttile(2);
leg_name = {'data'};
for i_run = 1:3
    if i_run == 1
        load('run_2026_11_30_nx200_nt1e5_Pe1_4_n2_eps1e_6');
        plot(ax2,sample,Amp,'hexagram','MarkerSize',15,'MarkerFaceColor',[217,83,25]/255,'MarkerEdgeColor',[217,83,25]/255),hold on
        line_color = area_color(:,1);
        line_style = '-';
        leg_name = [leg_name, ['n = ' num2str(n) ', $\tilde{t} = ' num2str(t_dl_evol(it_best),'%2.0f') ,'$']];
    elseif i_run == 2
        load('run_2026_11_24_nx100_nt1e4_Pe1_4_n3_eps1e_4');
        line_color = [117,117,117]/255;
        line_style = ':';
        leg_name = [leg_name, ['n = ' num2str(n) ', $\tilde{t} = ' num2str(t_dl_evol(it_best),'%2.0f') ,'$']];
    elseif i_run == 3
        load('run_2026_11_24_nx100_nt1e4_Pe1_4_n4_eps1e_4');
        line_color = [119,0,0]/255;
        line_style = '--';
        leg_name = [leg_name, ['n = ' num2str(n) ', $\tilde{t} = ' num2str(t_dl_evol(it_best),'%2.0f') ,'$']];
    end
    R2_fit = 1*sum((interp1(x,Amph_evol',sample)-Amp').^2)/numel(sample);
    [min_fit,it_best] = min(R2_fit);
    plot(ax2,x,Amph_evol(it_best,:),'Color',line_color,'LineWidth',2,'LineStyle',line_style);axis(ax2,[0 1.5 0 0.5])
end
ax1.XTickLabel = [];
% ax1.YTickLabel{1} = [];
% ax2.YTickLabel{end} = [];
% ax2.YTickLabel{end-1} = [];
xlabel(ax2,'$\tilde{x}$','Interpreter','latex'),ylabel('Amphibole volume fraction')
leg = legend(leg_name,'Interpreter','latex');
leg_pos = get(leg,'Position');
t = text(ax2, 0.01, 0.02, {'Pe = 1.4'}, ...
    'Units', 'normalized', ...   % Coordinates relative to axes
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 12, ...
    'BackgroundColor', [1 1 1], ...
    'EdgeColor', 'k');
set(ax1,'FontSize',12);
set(ax2,'FontSize',12);
leftMargin    = (paperwidth - Fig2Width) / 2;
bottomMargin  = (paperheight- Fig2Height) / 2;
set(fig1, 'PaperUnits', 'centimeters','PaperSize', [paperwidth,paperheight], 'PaperPosition', [leftMargin, bottomMargin, Fig2Width, Fig2Height]);
print('-f1','Fig_4','-depsc','-r600')
print('-f1','Fig_4','-dtiff','-r600')
print('-f1','Fig_4','-dpdf','-r600')