clear,clf
fig1 = figure(1);
set(fig1, 'PaperUnits', 'centimeters');
% A4 page size
set(fig1, 'PaperSize', [21, 29.7]);

% Place figure centered with custom size
Fig2Width  = 20; % cm
Fig2Height = 10; % cm
leftMargin    = (21 - Fig2Width) / 2;
bottomMargin  = (29.7 - Fig2Height) / 2;

set(fig1, 'PaperPosition', [leftMargin, bottomMargin, Fig2Width, Fig2Height]);
load(['run_i_Pe_' num2str(1)]);
for i_Pe = 1:numel(Pe)
    load(['run_i_Pe_' num2str(i_Pe)]);
    disp(Pe(i_Pe))
    %% Plotting
    figure(1),colormap jet    
    R2_fit(:,i_Pe)    = sum((interp1(x,Amph_evol',sample)-Amp').^2)/numel(sample);
    t_dl_all(:,i_Pe) = t_dl_evol;
end
ax1 = subplot(2,2,[2,4]);colormap jet,contourf(ax1,repmat(Pe',[1,size(t_dl_all,1)]),t_dl_all',log10(R2_fit')),xlabel('Pe'),ylabel('t_dl'),cb = colorbar;
set(ax1,'Xscale','log','Yscale','log');
grid minor
hold on
Pe_id   = 2;
load(['run_i_Pe_' num2str(Pe_id)]);
misfit = sum((interp1(x,Amph_evol',sample)-Amp').^2)/numel(sample);
[min_misfit,it_best] = min(misfit);
ax2       = subplot(2,2,1);
leg_name  = {'data'};
t_dl_plot = linspace(0.01,3,5);
for i_t = 1:numel(t_dl_plot)
    plot_it(i_t) = find(t_dl_evol>t_dl_plot(i_t),1,'first');
end
plot_it = sort([it_best,plot_it]);
errorbar(sample,Amp,err_ts,'Horizontal','ko','MarkerSize',4,'LineWidth',0.5),hold on
for i_t = 1:numel(plot_it)
plot(ax2,x,Amph_evol(plot_it(i_t),:)),axis tight
leg_name = [leg_name,['$\tilde{t}$ = ', num2str(t_dl_evol(plot_it(i_t)))]];
plot(ax1,Pe(Pe_id),t_dl_evol(plot_it(i_t)),'hexagram','MarkerSize',4,'Color','w','MarkerFaceColor','w')
end
axis(ax2,[0 1.5 0.05 0.5])
leg1 = legend(leg_name,'FontSize',6,'Interpreter','latex');
leg_name2  = {'data'};
Pe_id_plot = [1,2,3,4,5,6];
ax3 = subplot(2,2,3);
errorbar(sample,Amp,err_ts,'Horizontal','ko','MarkerSize',4,'LineWidth',0.5),hold on
for i_Pe_plot = 1:numel(Pe_id_plot)    
    load(['run_i_Pe_' num2str(Pe_id_plot(i_Pe_plot))]);    
    plot_it = [find(t_dl_evol>1,1,'first')];
    plot(ax3,x,Amph_evol(plot_it,:)),axis tight
    hold on   
    plot(ax1,Pe(Pe_id_plot(i_Pe_plot)),t_dl_evol(plot_it),'hexagram','MarkerSize',4,'Color','w','MarkerFaceColor','w')
    leg_name2 = [leg_name2,['Pe = ', num2str(Pe(Pe_id_plot(i_Pe_plot)),'%2.1f')]];
end
leg2 = legend(leg_name2,'FontSize',6,'Interpreter','latex');
axis(ax3,[0 1.5 0.05 0.5])
ax2.XTickLabel = [];ax2.YTickLabel{1} = [];
ax3.YTickLabel{end} = [];
xlabel(ax3,'$\tilde{x}$','Interpreter','latex'),ylabel(ax3,'Amphibole volume fraction')
ylabel(ax2,'Amphibole volume fraction')
ylabel(ax1,'$log_{10}(\tilde{t})$','Interpreter','latex')
xlabel(ax1,'$log_{10}(Pe)$','Interpreter','latex')
title(ax1,'log_{10} misfit')
pos1 = get(ax1, 'Position');
pos2 = get(ax2, 'Position');
pos3 = get(ax3, 'Position');
gap2_3 = pos1(4)-pos2(4)-pos3(4);
pos2(4) = pos1(4)/2;
pos3(4) = pos1(4)/2;
pos2(2) = pos2(2) - gap2_3/2;
pos1(3) = pos1(3) + 0.05;
pos2(3) = pos2(3) + 0.05;
pos3(3) = pos3(3) + 0.05;
pos1(1) = pos1(1) - 0.05;
pos2(1) = pos2(1) - 0.05;
pos3(1) = pos3(1) - 0.05;
set(ax1, 'Position', pos1);
set(ax2, 'Position', pos2);
set(ax3, 'Position', pos3);
text(ax2, 0.02, 0.02, {'n = 2','Pe = 10'}, ...
    'Units', 'normalized', ...   % Coordinates relative to axes
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 6, ...
    'BackgroundColor', [1 1 1], ...
    'EdgeColor', 'k','Interpreter','latex');
text(ax3, 0.02, 0.02, {'n = 2','$\tilde{t}$ = 1'}, ...
    'Units', 'normalized', ...   % Coordinates relative to axes
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 6, ...
    'BackgroundColor', [1 1 1], ...
    'EdgeColor', 'k','Interpreter','latex');
text(ax1, 0.85, 0.9, {'n = 2'}, ...
    'Units', 'normalized', ...   % Coordinates relative to axes
    'HorizontalAlignment', 'left', ...
    'VerticalAlignment', 'bottom', ...
    'FontSize', 6, ...
    'BackgroundColor', [1 1 1], ...
    'EdgeColor', 'k','Interpreter','latex');
set(ax1,'FontSize',8)
set(ax2,'FontSize',8)
set(ax3,'FontSize',8)
leg1.ItemTokenSize = [10, 5];
leg2.ItemTokenSize = [10, 5];
% Get current position [x, y, width, height]
pos_cb = cb.Position;

% Make colorbar thinner
pos_cb(3) = 0.01;  % Width in normalized units (default ~0.04)
cb.Position = pos_cb;
print('-f1','Fig_5','-dpdf','-r600')
print('-f1','Fig_5','-depsc','-r600')
print('-f1','Fig_5','-dtiff','-r600')