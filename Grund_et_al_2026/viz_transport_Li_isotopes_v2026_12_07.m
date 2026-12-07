clear,f1 = figure(1);clf,colormap jet
load run_261207_Pe70_n2_nx200_nt140000;
%% Plotting
gif_name = 'run_movie.gif';
v = VideoWriter("run_movie.avi");
open(v)
for it = 1:size(Pf_evol,1)
    if mod(it,5) == 0
        subplot(211),
        area(x,modes_evol{it},'FaceColor','flat'),axis tight,hold on,errorbar(sample,Amp,err_ts,'horizontal','wd','LineWidth',2)
        plot(x,Pf_evol(it,:),'w','LineWidth',2),xlabel('$\tilde{x}$','Interpreter','latex'),ylabel('$\tilde{P_f}$','Interpreter','latex'),plot(x,phi_evol(it,:),'w--','LineWidth',2),title([it,iter,maxerr,t_dl]),axis([0 Lx 0 1])
        legend([solids_all,'Clino-Amph data','$\tilde{P_f}$','$\phi$'],'Color','k','TextColor','w','Interpreter','latex')
        subplot(212)
        yyaxis left,hold off,errorbar(sample,cLi_sample,err_cLi,err_cLi,err_ts,err_ts,'ok','LineWidth',2),hold on,errorbar(sample,dLi_sample,err_dLi,err_dLi,err_ts,err_ts,'db','LineWidth',2),hold on,plot(x,Cs6_evol(it,:)+Cs7_evol(it,:),'k',x,dLi7_evol(it,:),'b','LineWidth',2),
        xlabel('$\tilde{x}$','Interpreter','latex'),ylabel('Li[ppm]/ \delta^{7}Li[‰]'),axis([0 Lx 3 10]),ax_left = gca; ax_left.YColor = 'b';
        yyaxis right,hold off,plot(x,Kd_evol(it,:),'-.k'),ylabel('Kd'),title('Lithium'),set(gca,'FontSize',12),legend('Li(ppm)','\delta7 Li','Li(ppm) model','\delta7-model','Kd-model'),ax_right = gca; ax_right.YColor = 'k';
        drawnow
        frame = getframe(gcf);
        writeVideo(v,frame)
        exportgraphics(f1,gif_name,'Append',true)
    end
end
close(v);