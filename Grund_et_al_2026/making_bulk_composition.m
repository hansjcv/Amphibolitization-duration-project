clear,clf,addpath ../ ../Utilities/ ../EOS/ ../Solutions/
T        = 650 + 273.15;
P        = 5.8e8;
Cname_Oxide = {'SiO2','TiO2','Al2O3','CaO', 'FeO', 'MnO','MgO','Na2O','K2O','H2O'};
n_oxy       = [2       2      3/2      1       1      1    1     1/2    1/2        1/2];
XRF_Oxide   = [45.86, 1.75  , 16.15, 8.98, 12.01, 0.17, 8.79, 2.56, 0.70, 0.86*0];
[Nsys_XRF,Cname_XRF]    = Oxideweight2Elementalmol(Cname_Oxide,XRF_Oxide);
Nsys_XRF_non_vol = Nsys_XRF(1:end-2)/sum(Nsys_XRF(1:end-2));
phs_names_obs   = {'Biotite','Clinopyroxene','Garnet','Ilmenite','Olivine','Orthopyroxene','Clino-amphibole','Feldspar(C1)','q,tc-ds55','H2O,tc-ds55'};
phs_modes   = [3.87       11.51           3.42*0     1.7*0        12.34     3.42          8.54             48.24           0          0]/100;
frac_vol    = [0          11.51           0          0            12.34      0             0                  0              0          0]/100; % 2.9 opx = epidote
wtOx        = [ 37.24  4.13   15.16   0      13.90  0     15.80 0.39   9.72    4 ;  % Biotite in gabbro
                49.89  1.68   4.55    19.30  10.32  0.24  13.34 0.67   0       0 ;  % Cpx in gabbro
                38.76  0.03   20.72   8.66   24.14  1     6.4   0.0    0.31    0 ;  % Grt core in gabbro
                0      52.51  0       0      47.49  0     0     0      0       0 ;  % Ilmenite in gabbro
                35.01  0      0       0      37.88  0     26.64 0      0       0 ;  % Olivine in gabbro
                54.02  0.03   0.35    0.23   21.76  0.33  23.18 0.05   0       0 ;  % Opx in gabbro
                40.24  0.27   17.71   11.67  13.41  0.11  11.10 2.26   1.4     2 ;  % Amphibole in gabbro
                50.94  0.00   31.10   13.78  0.00   0     0     3.77   0.06    0 ; % Plagioclase in gabbro
                100    0      0       0      0      0     0     0      0       0 ; % Qtz
                0      0      0       0      0      0     0     0      0       100]; % Water
for ip = 1:size(wtOx,1)
    [N_ip(ip,:),Cname] = Oxideweight2Elementalmol(Cname_Oxide,wtOx(ip,:));   
end
N_w = N_ip(contains(phs_names_obs,'H2O'),:);
td = init_thermo(phs_names_obs,Cname,'Metabasite_HP98');for ip = 1:length(phs_names_obs),td(ip).nc(:) = 30;end
td(2).nc(:) = 8;
td(7).nc(:) = 8;
molm = molmass_fun(Cname);
p  = props_generate(td);
for ip = 1:length(phs_names_obs)
    Npc_ip           = p{ip}*td(ip).n_em;
    [val(ip),id(ip)] = min(sum(abs(Npc_ip./sum(Npc_ip,2)-N_ip(ip,:)),2));
    molfrac{ip}      = p{ip}(id(ip),:);
    chk(ip,:)        = abs(Npc_ip(id(ip),:)./sum(Npc_ip(id(ip),:),2)-N_ip(ip,:));
    Mmol_phase(ip)   = Npc_ip(id(ip),:)*molm;
    Vmol_phase(ip)   = molar_volume(T,P,molfrac{ip},td(ip).p_name);
    rho_phase(ip)    = Mmol_phase(ip)/Vmol_phase(ip)*1e6;
end
[g,Npc] = tl_gibbs_energy(T,P,phs_names_obs,td,molfrac);
nO      = Npc(strcmp(Cname,'O'),:)';
chk2    = abs(Npc'-N_ip./N_ip(:,strcmp(Cname,'O')).*nO);
Cvar1     = linspace(0,1,20);
% System composition
kg_phases = phs_modes.*rho_phase;
mol_phases = kg_phases./Mmol_phase;%phs_modes./Vmol_phase;
Nsys0      = mol_phases*N_ip;
% Maximum Fractionated phases
kg_fractionated = frac_vol.*rho_phase;
mol_fractionated = kg_fractionated./Mmol_phase;
% Do fractionation example
[T2d,P2d,X2d]    = ndgrid(T,P,Cvar1);
for iPT = 1:length(Cvar1)
    Nsys_frac       = X2d(iPT)*mol_fractionated*N_ip;
    Nsys_all(iPT,:) = Nsys0 - Nsys_frac + 1000*N_w;     
end
chk_bulk = max(abs(Nsys_XRF-Nsys0/sum(Nsys0)))
% Checking old Nsys0
Nsys0_old      = [0.763  0.0219   0.158*2   0.160  0.167  0.000 0.218  2*0.0413    2*0.0074   0.02*0        0]';
Nsys_old_non_vol = Nsys0_old(1:end-2)/sum(Nsys0_old(1:end-2));
Nsys0_old(end) = n_oxy*Nsys0_old(1:end-1) + 0.0001;
chk_old_Nsys0   = max(abs(Nsys0_old/sum(Nsys0_old) - Nsys0'/sum(Nsys0))) % check new Nsys from XRF versus new Nsys0 from modes and compositions
chk_old_Nsys0_2 = max(abs(Nsys0_old/sum(Nsys0_old) - Nsys_XRF'))         % check old Nsys0 from XRF versus new Nsys0 from modes and compositions
Nsys0_compare = Nsys0/sum(Nsys0);
save Nsys_data Nsys_all Cname Cvar1 N_w Nsys0 rho_phase phs_names_obs
%% Functions
function Vmol_phase = molar_volume(T,P,molfrac_phase,endmember_names)
dP         = 1e5;
g          = tl_gibbs_energy(T,P   ,endmember_names);
g_plus_dP  = tl_gibbs_energy(T,P+dP,endmember_names);
Vmol       = (g_plus_dP - g)/dP;
Vmol_phase = molfrac_phase*Vmol*1e5*10;
end