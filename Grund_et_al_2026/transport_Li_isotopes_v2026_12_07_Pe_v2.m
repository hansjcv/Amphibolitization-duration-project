clear,figure(1),clf
load 'lookup_gabbro_2026_10_14_frac'
run_name = 'run_261207';
%% Physics
Lx    = 2;   % measured in reaction front widths
n     = 2;   % porosity-permeability exponent
tt    = 100; % total time
phi0  = 0;   % background porosity
Pe    = 70;   % Peclet number
b     = 0.001;
dLi_dt_src = -500;
xr_src     = 0.55;
d7Li_ini   = 9.36;
d7Li_bkg   = 8.74 + 0.6;
x_r_final  = 1;
%% Data
m6                  = 6.0151214;                                                      % mass 6Li [amu]
m7                  = 7.016003;                                                        % mass 7Li [amu]
DLi7                = (m6/m7)^b; % (m7/m6)^b
lsvec               = 12.0392;
sample              = linspace(0,1,8);%0:(0.32/7):0.32;
Amp                 = [0.4327 0.4492 0.4169 0.3738 0.3712 0.3062 0.2047 0.0854];% sample locations profile
cLi_sample          = [5.9940  7.0015 7.2945  7.6200 8.6380 7.2400  5.5740 3.2430];% corrected for biotite
cLi_sample([1,4,6]) = [7.8700    7.6200    6.8900];
dLi_sample          = [5.33 5.62 5.75 6.39 6.72 7.25 8.03 8.74];                 % [‰], δ7Li values from vein to host
err_cLi             = [0.202 0.173 0.188 0.194 0.140 0.190 0.073 0.060];                % error Li conc from vein to host
err_dLi             = [0.16 0.15 0.12 0.02 0.05 0.10 0.02 0.27];                        % error d7Li from vein to host
err_ts              = ones(1,8)*0.02/0.32;                                                   % error thin section width [m]
% Lithium measurements
d7Li_v  = d7Li_ini;                                                           % d7Li of vein [‰]
d7Li_wr = d7Li_bkg;                                                     % d7Li of wall rock [‰] + ~ 10 % removed amphibolite phases
cLi_v   = cLi_sample(1);                                                % Li conc. in vein [µg/g] of K2O corrected data
cLi_wr  = cLi_sample(end);                                                  % Li conc. in wall rock [µg/g] of K2O corrected data
dli76_v  = ((d7Li_v  / 1000) + 1) *lsvec;                                   % 7Li/6Li vein contact
dli76_wr = ((d7Li_wr / 1000) + 1) *lsvec;                                   % 7Li/6Li wall rock
%% Numerics
nx       = 200;
nt       = 10*nx*Pe;
nout     = 10;
niter    = 1e6;
eps_iter = 1e-6;
CFL      = 0.01;
%% Preprocess
dx = Lx/(nx-1);
x  = 0:dx:Lx;
dt = tt/nt;
%% Initialize
Pf       = zeros(nx,1);
Pf(1)    = 1;
Cs6      = ones(nx,1)*cLi_wr/(1+dli76_wr);                                   % 6Li concentration in wall rock
Cs6(1)   = cLi_v/(1+dli76_v);                                                % 6Li concentration at vein contact
Cs7      = ones(nx,1)*cLi_wr*dli76_wr/(1+dli76_wr);                          % 7Li concentration in wall rock
Cs7(1)   = cLi_v*dli76_v/(1+dli76_v);                                        % 7Li concentration at vein contact
Csrc_tot = Cs6(1)+Cs7(1);
dLi_src  = d7Li_v;
t_dl     = 0;
%% Process
for it = 1:nt    
    for iter = 1:niter
        %% Thermodynamics
        [rhos,Xh,Kd,rhof] = thermodynamic_fun(Pf);
        rhon       = rhos.*(1-Xh); 
        Cf6        = Cs6./Kd;
        Cf7        = Cs7./Kd;
        if it == 1,rhon0 = rhon(end);end
        %% Transport
        phi          = (1 - ((1-phi0)*rhon0)./rhon);                              % Porosity calculation
        rhotot       = rhos.*(1-phi) + rhof.*phi;
        C6rhotot     = Cs6.*rhos.*(1-phi) + Cf6.*rhof.*phi;
        C7rhotot     = Cs7.*rhos.*(1-phi) + Cf7.*rhof.*phi;
        if iter == 1,rhotot0 = rhotot;C6rhotot0 = C6rhotot;C7rhotot0 = C7rhotot;end
        err          = [Pf;Cs6;Cs7];        
        perm         = phi.^n;
        %% Fluxes
        qD           = - av_x(perm).*diff(Pf)/dx;
        qC6          = -      av_x(phi.*rhof).*diff(Cf6)/dx;
        qC7          = - DLi7*av_x(phi.*rhof).*diff(Cf7)/dx;
        %% Balances
        rhores       = -diff(      Pe*av_x(     rhof).*qD)/dx -   (rhotot(2:end-1) -   rhotot0(2:end-1))/dt;                     % Total mass conservation
        C6rhores     = -diff(qC6 + Pe*av_x(Cf6.*rhof).*qD)/dx - (C6rhotot(2:end-1) - C6rhotot0(2:end-1))/dt;                     % Total Li mass conservation
        C7rhores     = -diff(qC7 + Pe*av_x(Cf7.*rhof).*qD)/dx - (C7rhotot(2:end-1) - C7rhotot0(2:end-1))/dt;                     % Total Li mass conservation
        %% Time steps
        dt_iter_Pf   = 1 / (2.1*max(av_x(rhof).*qD)*Pe/dx + 1/dt)*CFL;           % Iterative time steps
        dt_iter_li   = 1 / (2.1*max(av_x(phi.*rhof))/dx^2 + 2.1*max(DLi7*av_x(phi.*rhof))/dx^2 + 2.1*max(av_x(max(Cf6,Cf7).*rhof).*qD)*Pe./dx + max([Cs6;Cs7])/dt)*CFL;  % Iterative time steps for Li diffusion
        %% Updates
        Pf(2:end-1)  = Pf(2:end-1)  + dt_iter_Pf *rhores;           % Update fluid pressure
        Cs6(2:end-1) = Cs6(2:end-1) + dt_iter_li*C6rhores;          % Update 6Li concentration
        Cs7(2:end-1) = Cs7(2:end-1) + dt_iter_li*C7rhores;          % Update 7Li concentration
        x_r  = x(find(Pf>0,1,'last'));
        dLi7 = ((Cs7./Cs6)/lsvec-1)*1000;
        %% Boundary condition
        if x_r > xr_src && dLi7(1) > dLi_sample(1)
            dLi_src = dLi_src + dLi_dt_src*dt;       
        end    
        R_src  = ((dLi_src/1000) + 1) * lsvec;
        Cs6(1) = Csrc_tot / (1 + R_src);
        Cs7(1) = Csrc_tot * R_src / (1 + R_src);        
        err          = err - [Pf;Cs6;Cs7];                             % total error
        maxerr       = max(abs(err(:)));                          % maximum error
        if maxerr < eps_iter                                     % stop if maximum error < convergence limit
            break
        end
    end
    t_dl = t_dl + dt;    
    %% Store evolution
    t_dl_evol(it)   = t_dl;
    x_r_evol(it)    = x_r;
    Pf_evol(it,:)   = Pf;
    Cf6_evol(it,:)  = Cf6;
    Cf7_evol(it,:)  = Cf7;
    Cs6_evol(it,:)  = Cs6;
    Cs7_evol(it,:)  = Cs7;
    Kd_evol(it,:)   = Kd;
    Amph_evol(it,:) = interp1(Pf_tab,phs_modes_all(:,1),Pf);
    modes_evol{it}  = interp1(Pf_tab,phs_modes_all,Pf);
    dLi7_evol(it,:) = dLi7;
    phi_evol(it,:)  = phi;
    %% Plotting
    if mod(it,nout) == 0 || x_r>x_r_final
        phs_modes = interp1(Pf_tab,phs_modes_all,Pf);
        figure(1),colormap jet
        subplot(211),
        area(x,phs_modes,'FaceColor','flat'),axis tight,hold on,errorbar(sample,Amp,err_ts,'horizontal','wd','LineWidth',2)
        plot(x,Pf,'w','LineWidth',2),xlabel('$\tilde{x}$','Interpreter','latex'),ylabel('$\tilde{P_f}$','Interpreter','latex'),plot(x,phi,'w--','LineWidth',2),title([it,iter,maxerr,t_dl]),axis([0 Lx 0 1])
        legend([solids_all,'Clino-Amph data','$\tilde{P_f}$','$\phi$'],'Color','k','TextColor','w','Interpreter','latex')
        subplot(212)
        yyaxis left,hold off,errorbar(sample,cLi_sample,err_cLi,err_cLi,err_ts,err_ts,'ok','LineWidth',2),hold on,errorbar(sample,dLi_sample,err_dLi,err_dLi,err_ts,err_ts,'db','LineWidth',2),hold on,plot(x,Cs6+Cs7,'k',x,dLi7,'b','LineWidth',2),
        xlabel('$\tilde{x}$','Interpreter','latex'),ylabel('Li[ppm]/ \delta^{7}Li[‰]'),axis([0 Lx 3 10]),ax_left = gca; ax_left.YColor = 'b';
        yyaxis right,hold off,plot(x,Kd,'-.k'),ylabel('Kd'),title('Lithium'),set(gca,'FontSize',12),legend('Li(ppm)','\delta7 Li','Li(ppm) model','\delta7-model','Kd-model'),ax_right = gca; ax_right.YColor = 'k';
        drawnow
    end
    if(x_r>x_r_final),break,end
end
save([run_name '_Pe' num2str(fix(Pe)), '_n' num2str(n) '_nx' num2str(nx), '_nt' num2str(fix(nt))]);
%% Functions
function [rhos,Xh,Kd,rhof] = thermodynamic_fun(Pf)
rhos = 3.3705939958 + 0.242255869289489*Pf -0.030163572892695*Pf.^2;
Xh   = -0.000262421214907*Pf.^2  + 0.001749684845853*Pf +  0.001189268659831;
Kd   = 0.003447770891408 + Pf*(0.002228963761333) + -0.000283225440900*Pf.^2;
rhof = 0.998872738643828 + Pf*0.000416105993803 +-0.000000294466186*Pf.^2;
end
function Y = av_x(X)
Y = (X(1:end-1) + X(2:end))/2;
end