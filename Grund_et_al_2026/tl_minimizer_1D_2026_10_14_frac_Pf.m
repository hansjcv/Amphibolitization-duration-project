clear,addpath ../ ../EOS ../Utilities/ ../Solutions/
run_name = 'gabbro_2026_10_14_frac';
load Nsys_data.mat
T        = 650 + 273.15;
P        = linspace(5.8215e8,5.80e8,numel(Cvar1));
incMn    = 0;
if incMn == 0,Nsys0(strcmp(Cname,'Mn')) = [];Nsys_all(:,strcmp(Cname,'Mn'))=[];N_w(:,strcmp(Cname,'Mn'))=[];Cname(strcmp(Cname,'Mn'))=[];end
fluid    = 'H2O,tc-ds55';
phs_name = {'Clino-amphibole','Ortho-amphibole','Clinopyroxene','Chlorite','Cordierite','Biotite','Muscovite','Garnet','Olivine','Orthopyroxene','Feldspar(C1)','Epidote','Spinel','Ilmenite',fluid,'q,tc-ds55','ky,tc-ds55','per,tc-ds55','lime,tc-ds55','cor,tc-ds55','ru,tc-ds55','mt,tc-ds55','hem,tc-ds55'};
td       = init_thermo(phs_name,Cname,'Metabasite_HP98');
for iz = 1:length(td)
    td(iz).nc = ones(size(td(iz).nc))*4; % 6 % 8
end
P2d           = P;
X2d           = Cvar1;
T2d           = T*ones(size(P));
p             = props_generate(td);     % generate endmember proportions
options.disp_ref   = 0;
options.TPDmin     = 1;
options.eps_dg     = 1e-5;
options.x0_old     = 1;
options.fsolve     = 1;
options.show_react = 0;
options.use_pgrid  = 1;
options.solv_tol   = 0.1;
[rho_w,eps_di]   = water_props(T,P,phs_name,'CORK','S14');
tic
% Minimization refinement
for iPT = 1:length(T2d(:))
    Nsys = Nsys_all(iPT,:);    
    Nsys(strcmp(Cname,'O')) = Nsys(strcmp(Cname,'O')) +  0.00001;
    [alph_all{iPT},Npc_all{iPT},pc_id_all{iPT},p_all{iPT},g_ref{iPT},alph_fsolve{iPT},Npc_fsolve{iPT},pc_id_fsolve{iPT},p_fsolve{iPT},chk_dg_ref(iPT),chk_Nsys_ref(iPT)] = tl_minimizer(T2d(iPT),P2d(iPT),Nsys,phs_name,p,td,options,rho_w,eps_di);
    disp(iPT/length(T2d(:)))  
    disp(chk_dg_ref(iPT))
    disp(phs_name(pc_id_fsolve{iPT}))
end
cpu = toc
save(['linprog_run_' run_name]);