clc; clear; close all;

%% ====================== Parámetros generales ============================
emin = 0.63; 
emax = 1.01; 
Dr   = 0.20;

% Porosidad y coordinación
e    = emin + (1 - Dr) * (emax - emin);
fi   = 1 - (1/(1+e));
esph = 0.63;
n    = 1/2 * ((2.86/fi) + (1.88*esph) + (18.05*((pi*(0.21^2))/4) + 2.64));

% Propiedades del grano
Rg   = 210e-6/2;
Gg   = 30e9;
v    = 0.12;
rho  = 1338;

mu_micro  = 0.23;
phi_macro = 30;
Hmic      = 12e9;

%% ====================== Confinamientos y rugosidades ====================
sigmas = [5e3 20e3];     % Pa
sigma_rms_vec = [0.6, 0.7]*1e-6;     % en metros

Nsig = numel(sigmas);
Nr   = numel(sigma_rms_vec);

%% ====================== Llamado base para dimensiones ===================
[G0,D0,gamma0] = micromec(emin,emax,Dr,n,Rg,Gg,v,rho, ...
                          sigmas(1), sigma_rms_vec(1), ...
                          mu_micro,phi_macro,Hmic);

% eliminar gamma = 0
G0(1)=[]; D0(1)=[]; gamma0(1)=[];

np = numel(G0);

G_all     = zeros(Nsig,np,Nr);
D_all     = zeros(Nsig,np,Nr);
gamma_all = zeros(Nsig,np,Nr);

%% ====================== Bucle principal ================================
for j = 1:Nr
    for i = 1:Nsig

        [G, D, gamma] = micromec(emin,emax,Dr,n,Rg,Gg,v,rho, ...
                                 sigmas(i), sigma_rms_vec(j), ...
                                 mu_micro, phi_macro, Hmic);

        % quitar gamma=0
        G(1)=[]; D(1)=[]; gamma(1)=[];

        G_all(i,:,j)     = G;
        D_all(i,:,j)     = D;
        gamma_all(i,:,j) = gamma;
    end
end

%% ====================== Gráfica: Módulo G vs γ ==========================
figure;
tiledlayout(1, Nsig, 'TileSpacing','compact','Padding','compact');

colors = lines(Nr);   % esquema de colores para rugosidades

for i = 1:Nsig
    nexttile; hold on; % grid on; box on;

    for j = 1:Nr
        loglog(gamma_all(i,:,j), G_all(i,:,j)/1e6, ...
               'LineWidth', 1.8, 'Color', colors(j,:));
    end

    set(gca,'XScale','log');

    xlabel('\gamma');
    if i == 1
        ylabel('Shear modulus, G (MPa)');
    end

    title(sprintf('\\sigma_3 = %.0f kPa', sigmas(i)/1000));

    % Leyenda solo con rugosidades
    leg_rug = cell(1,Nr);
    for j = 1:Nr
        leg_rug{j} = sprintf('\\sigma_{rms} = %.1f µm', sigma_rms_vec(j)*1e6);
    end
    legend(leg_rug, 'Location','southwest','FontSize',8, 'box','off');
end

sgtitle('Micromechanical Model: G vs \gamma');


%% ====================== Gráfica: Damping D vs γ =========================
figure;
tiledlayout(1, Nsig, 'TileSpacing','compact','Padding','compact');

for i = 1:Nsig
    nexttile; hold on; %grid on; box on;

    for j = 1:Nr
        semilogx(gamma_all(i,:,j), D_all(i,:,j), ...
                 'LineWidth', 1.8, 'Color', colors(j,:));
    end

    set(gca,'XScale','log');

    xlabel('\gamma');
    if i == 1
        ylabel('Damping ratio, D');
    end

    title(sprintf('\\sigma_3 = %.0f kPa', sigmas(i)/1000));

    leg_rug = cell(1,Nr);
    for j = 1:Nr
        leg_rug{j} = sprintf('\\sigma_{rms} = %.1f µm', sigma_rms_vec(j)*1e6);
    end
    legend(leg_rug, 'Location','southwest','FontSize',8, 'box','off');
end

sgtitle('Micromechanical Model: D vs \gamma');
