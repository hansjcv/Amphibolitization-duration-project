clear,addpath ../ ../Utilities/ ../Solutions/
runname  = 'gabbro_2026_10_14_frac';       % gabbro_2023_effective_sat
load(['linprog_run_' runname]);                                          % load linprog run data
molm         = molmass_fun(Cname);
phs_modes    = zeros(length(T2d(:)),length(phs_name));
phs_comp_sfu = zeros(length(T2d(:)),length(Cname),length(phs_name));
phs_comp_wt  = zeros(length(T2d(:)),length(Cname),length(phs_name));
Cwt_oxy_amph = zeros(length(T2d(:)),length(Cname)-1);
for iPT = 1:length(T2d(:))    
    if chk_dg_ref(iPT) < 1e4 && chk_Nsys_ref(iPT) < 1e-6 && sum(alph_fsolve{iPT}<0)==0 && isreal(alph_fsolve{iPT})
        Stablephases    = phs_name(pc_id_fsolve{iPT})';
        td_stable       = td(pc_id_fsolve{iPT});
        [pc_id,phi,Cwt,Npc,rho,mu,p_out,phiw,g,alph] = postprocess_fun(T2d(iPT),P2d(iPT),td_stable,alph_fsolve{iPT},Npc_fsolve{iPT},molm,p_fsolve{iPT},1:numel(pc_id_fsolve{iPT}),Stablephases,options.solv_tol);
        phs_modes(iPT,pc_id_fsolve{iPT}) = phi;
        phs_comp_sfu(iPT,:,pc_id_fsolve{iPT}) = Npc;
        phs_comp_wt(iPT,:,pc_id_fsolve{iPT}) = Cwt;
        fsolve_flag(iPT) = 1;
        asm_id(iPT,1:length(pc_id_fsolve{iPT})) = pc_id_fsolve{iPT};
        fluid_id =  strcmp(phs_name(pc_id_fsolve{iPT}),fluid);
        solid_id = ~strcmp(phs_name(pc_id_fsolve{iPT}),fluid);
        p_amph(:,iPT) = p_out{pc_id_fsolve{iPT}==find(strcmp(phs_name,'Clino-amphibole'))};
        Cwt_oxy_amph(iPT,:) = Elementalweight2Oxideweight(Cname,Cwt(:,pc_id_fsolve{iPT}==find(strcmp(phs_name,'Clino-amphibole')))');
    else
        [pc_id,phi,Cwt,Npc,rho,mu,p_out,phiw,g,alph]  = postprocess_fun(T2d(iPT),P2d(iPT),td,alph_all{iPT},Npc_all{iPT},molm,p_all{iPT},pc_id_all{iPT},phs_name,options.solv_tol,'CORK','S14');
        Stablephases = phs_name(pc_id)';
        phs_modes(iPT,pc_id) = phi;
        phs_comp_sfu(iPT,:,pc_id) = Npc;
        phs_comp_wt(iPT,:,pc_id) = Cwt;
        asm_id(iPT,1:length(pc_id)) = pc_id;
        fsolve_flag(iPT) = 0;
        fluid_id =  strcmp(phs_name(pc_id),fluid);
        solid_id = ~strcmp(phs_name(pc_id),fluid);
        p_amph(:,iPT) = p_out{pc_id_fsolve{iPT}==find(strcmp(phs_name,'Clino-amphibole'))};
        Cwt_oxy_amph(iPT,:) = Elementalweight2Oxideweight(Cname,Cwt(:,pc_id_fsolve{iPT}==find(strcmp(phs_name,'Clino-amphibole')))');
    end
    cwt_solid(:,iPT)     = Cwt(:,solid_id)*phiw(solid_id)/sum(Cwt(:,solid_id)*phiw(solid_id));
    cwt_fluid(:,iPT)     = Cwt(:,fluid_id)*phiw(fluid_id)/sum(Cwt(:,fluid_id)*phiw(fluid_id));      
    rhos_tab(iPT)        = rho(solid_id)'*phi(solid_id)/sum(phi(solid_id));
    rhof_tab(iPT)        = rho(fluid_id)'*phi(fluid_id)/sum(phi(fluid_id));      
    cwt_ox_solid(:,iPT)     = Elementalweight2Oxideweight(Cname,cwt_solid(:,iPT));
    [cwt_ox_fluid(:,iPT),Cname_oxide]     = Elementalweight2Oxideweight(Cname,cwt_fluid(:,iPT));  
end
phi0        = 0;
Xh_tab      = cwt_ox_solid(strcmp(Cname_oxide,'H2O'),:);
rhon_tab    = rhos_tab.*(1-Xh_tab);   % density of non-volatile components; Cs = Xh = weight fraction of fluid stored in solid rock
rhon0       = rhon_tab(end);
phif        = 1-(1-phi0)*rhon0./rhon_tab;   % porosity
free_fluid  = phs_modes(:,strcmp(phs_name,fluid));
rhof_tab(free_fluid==0) = rhof_tab(end);
rhotot_tab      = rhof_tab.*phif + rhos_tab.*(1-phif);
solid_names = phs_name(~strcmp(phs_name,fluid));
solid_modes = phs_modes(:,~strcmp(phs_name,fluid))./sum(phs_modes(:,~strcmp(phs_name,fluid)),2);
solid_modes = reshape(solid_modes,length(Cvar1),length(solid_names));
solid_names = solid_names(  sum(solid_modes)>0);
solid_modes = solid_modes(:,sum(solid_modes)>0);

Kd_cam = 0.0064;
Kd_oam = 0.0064;
Kd_bt  = 0.053;
Kd_cpx = 0.16;                                                              % Brenan et al. (1998)
Kd_grt = 4.80e-3;
Kd_ilm = 1.46e-4;
Kd_ol  = 0.21;                                                              % Fabbrizio et al. (2013)
Kd_opx = 0.11;
Kd_plg = 2.88e-5;
Kd_qtz = 1.76e-4;

Kd_all          = [Kd_cam Kd_oam Kd_bt Kd_plg Kd_opx Kd_cpx Kd_ol Kd_grt Kd_ilm];
Kd_all_reactive = [Kd_cam Kd_oam Kd_bt Kd_plg Kd_ilm];
Kd_min_f        = (sum(solid_modes.*Kd_all_reactive,2));
rho_tab_scale = rhof_tab(1);
rhos_tab = rhos_tab/rho_tab_scale;

rhof_tab = rhof_tab/rho_tab_scale;

Pf_tab_scale = P(find(Cvar1<0.65,1,"last"));
Pf_tab = (P-min(P))./(Pf_tab_scale-min(P));

idx = 1:length(Cvar1);

p_Xh    = polyfit(Pf_tab(idx),Xh_tab(idx),2);
p_rhos  = polyfit(Pf_tab(idx),rhos_tab(idx),2);
p_rhof  = polyfit(Pf_tab(idx),rhof_tab(idx),2);
p_Kd_R  = polyfit(Pf_tab(idx),Kd_min_f(idx),2);
p_Kd_R_dry  = polyfit(Pf_tab,Kd_min_f,2);

Xh   = polyval(p_Xh,Pf_tab);
rhos = polyval(p_rhos,Pf_tab);
rhof = polyval(p_rhof,Pf_tab);
Kd_R = polyval(p_Kd_R,Pf_tab);
Kd_R_dry = polyval(p_Kd_R_dry,Pf_tab);


% Fractionation
nonreacted_rock = Cvar1';%interp1(P,Cvar1/max(Cvar1),Pf*Pf_s);          % Interpolate Cvar1 values
reacted_rock    = 1 - nonreacted_rock;                          % Calculate unreacted parts

frac_phases     = {'Clinopyroxene'  , 'Olivine' };             % phases which are fractionated during reaction
frac_vol        = [11.51   12.34  ]/100;                        % fractionated minerals in vol%

frac_vol_non    = frac_vol.*nonreacted_rock;                    % fractionated volume of each mineral in nonreacted parts
frac_vol_r      = frac_vol.*reacted_rock;                       % fractionated volume of each mineral in reacted parts
sum_vol_non     = sum(frac_vol_non,2);                          % total reacted vol%
sum_vol_r       = 1-sum_vol_non;

% Porosity correction
phi_new    = phif.*(1-sum_vol_non);

% % Create matrix for the (un)reacted mineral phases
Lx_data   = 0.32;
x_sample    = linspace(0,1,8);
x_data  = linspace(0,1,length(Cvar1));
grt_data  = ones (size(Cvar1))*0.0342;                        % grt does not change along the profile
ilm_data  = ones (size(Cvar1))*0.0170;                        % ilm does not change along the profile
opx_data  = interp1(x_sample,[0 0 0 0 0 0 0.0300 0.0608],Cvar1);
cpx_data  = interp1(x_sample,[0 0 0 0 0 0 0.0269 0.1151],Cvar1);
ol_data   = interp1(x_sample,[0 0 0 0 0 0 0.0128 0.1234],Cvar1);
cam_data  = interp1(x_sample,[0.4327 0.4492 0.4169 0.3738 0.3712 0.3062 0.2047 0.0854],Cvar1);
oam_data  = interp1(x_sample,[0.1285 0.1419 0.1408 0.1335 0.1401 0.1404 0.1067 0.0000],Cvar1);
bt_data   = interp1(x_sample,[0.1269 0.0631 0.0913 0.0887 0.0932 0.0946 0.0663 0.0387],Cvar1);
fsp_data  = interp1(x_sample,[0.2437 0.2874 0.2688 0.3208 0.3152 0.3275 0.3822 0.4824],Cvar1);

figure(100),plot(x_data*Lx_data,cam_data,'-*',x_sample*Lx_data,[0.4327 0.4492 0.4169 0.3738 0.3712 0.3062 0.2047 0.0854],'o'),axis([0 1 0 1])

% Back calculations
solids_all    = [solid_names,'Orthopyroxene','Clinopyroxene','Olivine','Garnet'];  % add missing minerals to mineral assemblage
phs_modes_all = zeros(length(Cvar1),size(solids_all,2));
phs_modes_all(:,1:length(solid_names)) = solid_modes;
phs_modes_all(:,strcmp(solids_all,'Orthopyroxene')) = phs_modes_all(:,strcmp(solids_all,'Orthopyroxene')) + opx_data';
phs_modes_all(:,strcmp(solids_all,'Clinopyroxene')) = phs_modes_all(:,strcmp(solids_all,'Clinopyroxene')) + cpx_data';
phs_modes_all(:,strcmp(solids_all,'Olivine')) = phs_modes_all(:,strcmp(solids_all,'Olivine')) + ol_data';
phs_modes_all(:,strcmp(solids_all,'Garnet')) = phs_modes_all(:,strcmp(solids_all,'Garnet')) + grt_data';
phs_modes_all(:,strcmp(solids_all,'Ilmenite')) = phs_modes_all(:,strcmp(solids_all,'Ilmenite')) + ilm_data';


phs_modes_all          = phs_modes_all./(sum(phs_modes_all,2)); % scale to 100 %

[rhos_fit,Xh_fit,Kd_fit,rhof_fit] = thermodynamic_fun(Pf_tab);

figure(10),clf,colormap jet
subplot(321),area(Cvar1,solid_modes,'FaceColor','flat'),legend(solid_names),axis tight,title('mineralogy')
subplot(322),plot(Cvar1,rhos_tab,Cvar1,rhotot_tab),axis tight,legend({'\rho_s','\rho_{tot}'})
subplot(323),plot(Cvar1,Xh_tab      ),axis tight,title('X_h')
subplot(324),plot(Cvar1,phif    ),axis tight,title('\phi')
subplot(325),plot(Cvar1,free_fluid,'o-'),axis tight,title('free fluid')
subplot(326),plot(Cvar1,rhon_tab    ),axis tight,title('\rho_n')
figure(11),clf
subplot(321),plot(Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Mg'),strcmp(phs_name,'Ortho-amphibole'      ))),'o-', Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Fe'),strcmp(phs_name,'Ortho-amphibole'      ))),'o-'),title('Orthoamphibole'      ),legend(Cname(strcmp(Cname,'Mg')))
subplot(322),plot(Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Ca'),strcmp(phs_name,'Feldspar(C1)'))),'o-',Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Na'),strcmp(phs_name,'Feldspar(C1)'))),'o-'),title('Feldspar(C1)'),legend([Cname(strcmp(Cname,'Ca')),Cname(strcmp(Cname,'Na'))])
subplot(323),plot(Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Na'),strcmp(phs_name,'Clino-amphibole'))),'o-',Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Fe'),strcmp(phs_name,'Clino-amphibole'))),'o-',Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Ca'),strcmp(phs_name,'Clino-amphibole'))),'o-'),title('Amphibole'),legend({'Na','Fe','Ca'})
subplot(324),plot(Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Ti'),strcmp(phs_name,'Ilmenite'))),'o-'),title('Clinopyroxene'),legend(Cname(strcmp(Cname,'Ti')))
subplot(325),plot(Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Mg'),strcmp(phs_name,'Biotite'))),'o-',Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Ti'),strcmp(phs_name,'Biotite'))),'o-',Cvar1,squeeze(phs_comp_sfu(:,strcmp(Cname,'Fe'),strcmp(phs_name,'Biotite'))),'o-'),title('Biotite'),legend(Cname(strcmp(Cname,'Mg')))
figure(12),clf
subplot(221),plot(rhotot_tab,rhos_tab),axis tight,legend({'\rho_s'})
subplot(222),plot(rhotot_tab,Xh_tab      ),axis tight,title('X_h')
subplot(223),plot(rhotot_tab,phif    ),axis tight,title('\phi')
subplot(224),plot(rhotot_tab,rhon_tab    ),axis tight,title('\rho_n')

figure(13),clf,colormap jet
subplot(321),plot(Pf_tab,Xh_tab),hold on,plot(Pf_tab,Xh,'o-',Pf_tab,Xh_fit,'d-'),xlabel('$$\tilde{P}$$','Interpreter','latex'),ylabel('$$\tilde{X_h}$$','Interpreter','latex'),xlim([0 1 ])
subplot(322),plot(Pf_tab,rhos_tab),hold on,plot(Pf_tab,rhos,'o-',Pf_tab,rhos_fit,'d-'),xlabel('$$\tilde{P}$$','Interpreter','latex'),ylabel('$$\tilde{\rho_s}$$','Interpreter','latex'),xlim([0 1 ])
subplot(323),plot(Pf_tab,rhof_tab),hold on,plot(Pf_tab,rhof,'o-',Pf_tab,rhof_fit,'d-'),xlabel('$$\tilde{P}$$','Interpreter','latex'),ylabel('$$\tilde{\rho_f}$$','Interpreter','latex'),xlim([0 1 ])
subplot(324),area(Pf_tab,solid_modes(:,sum(solid_modes>0)>0),'FaceColor','flat'),xlabel('$$\tilde{P}$$','Interpreter','latex'),axis tight,legend(solid_names(sum(solid_modes>0)>0)),xlim([0 1 ])
subplot(325),area(Pf_tab,phs_modes_all,'FaceColor','flat'),xlabel('$$\tilde{P}$$','Interpreter','latex'),axis tight,legend(solids_all),xlim([0 1 ])
subplot(326),plot(Pf_tab,Kd_min_f),hold on,plot(Pf_tab,Kd_R,'o-',Pf_tab,Kd_fit,'-d'),title('Kd_R'),xlim([0 1 ])

save(['lookup_' run_name],'P','Cvar1','rhos_tab','rhof_tab','Xh_tab','solid_modes','solid_names','sum_vol_non','rhon_tab','rhotot_tab','p_Xh','p_rhos','p_rhof','p_Kd_R','p_Kd_R_dry','Pf_tab','Pf_tab_scale','rho_tab_scale','phs_modes_all','solids_all','Kd_all')

function [rhos,Xh,Kd,rhof] = thermodynamic_fun(Pf)
rhos = 3.3705939958 + 0.242255869289489*Pf -0.030163572892695*Pf.^2;
Xh   = -0.000262421214907*Pf.^2  + 0.001749684845853*Pf +  0.001189268659831;
Kd   = 0.003447770891408 + Pf*(0.002228963761333) + -0.000283225440900*Pf.^2;
rhof = 0.998872738643828 + Pf*0.000416105993803 +-0.000000294466186*Pf.^2;
end

