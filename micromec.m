function [G,D,gamma,F] = micromec(emin,emax,Dr,n,Rg,Gg,v,rho,sigma3,sigma_rms,mu_micro,phi_macro,Hmic)
% MICROMEC  Micromechanical model for shear modulus and damping
%   [G,D,gamma] = MICROMEC(emin,emax,Dr,n,Rg,Gg,v,rho,sigma3,sigma_rms,...
%                          mu_micro,phi_macro,Hmic)
%
%   Implements the micromechanical model based on Caicedo et al. (2024).
%   The model estimates:
%       G     - shear modulus as a function of shear strain
%       D     - damping ratio as a function of shear strain
%       gamma - shear strain vector
%
%   INPUTS
%     emin, emax   : minimum and maximum void ratio
%     Dr           : relative density
%     n            : coordination number
%     Rg           : mean grain radius [m]
%     Gg           : grain shear modulus [Pa]
%     v            : grain Poisson ratio
%     rho          : grain density [kg/m^3] (not used directly here)
%     sigma3       : confining pressure [Pa]
%     sigma_rms    : rms roughness of grains [m]
%     mu_micro     : microscopic friction coefficient
%     phi_macro    : macroscopic friction angle [deg]
%     Hmic         : micromechanical hardening parameter (reserved)
%
%   The function requires the following external data files:
%     'Kc_Kh_05.txt'   : table of Kc/Kh vs sigma3 and roughness
%     'ft_Fn_initial.txt' : initial Ft/Fn vs confining pressure
%     'd_initial.txt'  : reference damping vs confining pressure

%% 1. Void ratio, porosity and grain elastic properties

e   = emin + (1 - Dr) * (emax - emin);
fi  = 1 - (1 / (1 + e));          % porosity

% macroscopic friction angle (in radians)
mu_macro = deg2rad(phi_macro);

% grain Young modulus and bulk modulus
Egrain = 2 * Gg * (1 + v);
Kgrain = Egrain / (3 * (1 - 2*v)); %#ok<NASGU> % not used explicitly later

%% 2. Mean normal force at contacts (Hertz Mindlin framework)

F = (4 * pi() * Rg^2 * sigma3) / (n * (1 - fi));   % compressive force at each contact

%% 3. Contact stiffness including roughness (Kc/Kh table)

Mkc  = load('Kc_Kh_05.txt');     % table Kc/Kh (rows: sigma3, columns: roughness)
col  = Mkc(:,1);                 % first column: sigma3 in kPa
filas = Mkc(1,:);                % first row: roughness in micrometers

% row index corresponding to sigma3 (in kPa)
[~, fila] = min(abs(col - sigma3/1000));

% column index corresponding to sigma_rms (in micrometers)
[~, columna] = min(abs(filas - sigma_rms*1e6));

Kc_kH = Mkc(fila, columna);      % Kc/Kh ratio

% ratio between contact and grain radii, and contact radius
Rc_Rg = Kc_kH.^3;
Rc    = Rc_Rg .* Rg;

%% 4. Roughness dependent contact stiffness

% radius of the contact area (Hertz)
a  = ((3 .* F .* Rc .* (1 - v)) ./ (8 .* Gg)).^(1/3);

% normal and shear contact stiffness
Sn = (4 .* a .* Gg) ./ (1 - v);      % normal stiffness
St = (8 .* a .* Gg) ./ (2 - v);      % shear stiffness

%% 5. Sliding and non sliding contacts

Npts  = 100;                         % number of points in tau/sigma3
delta = mu_macro / Npts;            % step in shear stress ratio

tau_sigma_macro = zeros(1, Npts);
for i = 2:Npts
    tau_sigma_macro(i) = tau_sigma_macro(i-1) + delta;
end

tau_macro = tau_sigma_macro * sigma3;    % shear stress vector

% read initial Ft/Fn as a function of sigma3
data        = readmatrix('ft_Fn_initial.txt');
s3_vals     = data(:,1);                 % sigma3 in kPa (first column)
ft_fn_vals  = data;                      % full table

s3_query     = sigma3 / 1000;            % sigma3 in kPa
ft_fn_interp = interp1(s3_vals, ft_fn_vals, s3_query, 'linear');

Ft_Fn_initial = ft_fn_interp(:,2) * mu_micro;  % initial Ft/Fn at given sigma3

Ft_Fn_micro = zeros(1, Npts);
Ft_Fn_micro(1) = Ft_Fn_initial;

for i = 2:Npts
    val = Ft_Fn_initial + tau_sigma_macro(i);
    if val < mu_micro
        Ft_Fn_micro(i) = val;
    else
        Ft_Fn_micro(i) = mu_micro;
    end
end

% ratio Ft/Fn normalized by microscopic friction coefficient
ratio = Ft_Fn_micro ./ mu_micro;
ratio(ratio > 1) = 1;

% reduction factor for sliding contacts
f_nu = (1 - ratio).^(1/3);

% shear stiffness for sliding contacts
St_slip = St .* f_nu;

% fraction of non sliding contacts
Non_slipping = 1 - (tau_sigma_macro / mu_macro).^(1/3);

% vector of normal contact stiffness
Sn_vector = Sn * ones(1, Npts);

%% 6. Bulk and shear modulus of the granular assembly (Hertz Mindlin)

KHM     = (n * (1 - fi) * Sn_vector) / (12 * pi() * Rg);                % bulk modulus
GHM     = n * (1 - fi) / (20 * pi() * Rg) .* (Sn_vector + 1.5 * St_slip); % shear modulus
GHM_Loc = n * (1 - fi) / (20 * pi() * Rg) .* (1.5 * St_slip);            % local shear modulus

%% 7. Shear modulus including roughness and non sliding fraction

N = GHM;           % base shear modulus
Fns = Non_slipping;
E  = Sn_vector;
O  = GHM_Loc;
M  = KHM;

den1 = 1 ./ (O - N);
den2 = (2 .* Fns .* (E + 2 .* N)) ./ (5 .* N .* (M + (4/3) .* N));

G = N + (1 - Fns) ./ (den1 + den2);   % final shear modulus vector

%% 8. Shear strain

gamma = tau_macro ./ G;               % shear strain vector

%% 9. Damping ratio

% read reference damping for each sigma3
M2   = readmatrix('d_initial.txt');
col2 = M2(:,1);                       % sigma3 in kPa
fila2 = find(col2 == sigma3/1000);    % locate current sigma3 row
si_loc = M2(fila2,2);                 % reference damping for this sigma3

s_mic = 0.01;                         % minimum microscopic damping

mu   = mu_micro;
FtFn = Ft_Fn_initial;
Smic = 0.06; %            
si   = si_loc;
G1   = G(1);                          % small strain shear modulus

% normalized modulus reduction (between 0 and 1)
r = (G1 - G) ./ G1;
r = max(0, min(1, r));

% exponent depending on the input value of confining pressure (in kPa)
exps=0.5;
D=Smic*Ft_Fn_initial/mu+(si_loc-Smic*Ft_Fn_initial/mu).*(((-G+G1)./G1).^(1/exps));

end
