physicalconstants
E=((hbar^2*1e20)/(2*elm))/qel; %ev

recipunit = 1.0E+10;
ekinscale = ((hbar*recipunit)^2/(2*elm))/qel; % eV

%% Incident energy
E_0 = 1;
k_0 = sqrt(E_0/ekinscale);

lambda = 2*pi/k_0;

%% Spatial grid
xp_min = 0;
xp_max = 80;
n = 160;

step = (xp_max-xp_min)/n;

xp = zeros(n,1);

for i = 1:n
    xp(i) = xp_min + step/2 + (i-1)*step;
end

U = zeros(n,1);

for i = 1:n
    U(i) = 2;
end

%% Potential: two rectangular barriers

U = zeros(n,1);

for i = 1:n
    if (xp(i) >= 0 && xp(i) <= 15)
        U(i) = 0.2;
    elseif (xp(i) >= 65 && xp(i) <= 80)
        U(i) = 0.2;
    end
end

V = U/ekinscale;

%% Grid limitations

fprintf('GRID CRITICAL WAVELENGTHS\n');
fprintf('Limitations of discretization grid:\n');

fprintf('Min. resolvable wavelength = %#12.4G [Angstrom]\n',2*step);
fprintf('Max. resolvable wavelength = %#12.4G [Angstrom]\n',step*n);

k_grid_low = 2*pi/(step*n);
E_grid_low = k_grid_low^2*ekinscale;

k_grid_max = 2*pi/(2*step);
E_grid_max = k_grid_max^2*ekinscale;

fprintf('Energy interval not impacted by limitations of the grid:\n');
fprintf('[%#12.4G,%#12.4G] [eV]\n',E_grid_low,E_grid_max);

%% Energy range and lifetime

E_min = 0;
E_max = 0.3;
dE = 0.0005;

E_range = E_min:dE:E_max;
nE = length(E_range);

tau = 1e-9;              % Lifetime [s]
hbar_eVs = 6.582119569e-16; % Reduced Planck constant [eV.s]

Gamma = hbar_eVs/tau;    % Broadening [eV]

%% Initialize arrays

R = zeros(nE,1);
T = zeros(nE,1);
A = zeros(nE,1);

%% Scattering calculation

for ie = 1:nE

    E_0 = E_range(ie);

    k_0 = sqrt((E_0 + 1i*Gamma)/ekinscale);

    %% Incident wave

    Phi0p = exp(1i*k_0*xp);

    %% Green's function

    G0 = zeros(n,n);

    for j = 1:n
        for i = 1:n
            G0(i,j) = exp(1i*k_0*abs(xp(i)-xp(j))) ...
                /(2*1i*k_0);
        end
    end

    %% Scattering matrix

    Tmat = eye(n)-step*G0*diag(V);

    %% Wavefunction inside the perturbation

    Phip = Tmat\Phi0p;

    %% Continue with wavefunction outside
    % We will calculate reflection and transmission
    % using the exterior wavefunction.
end

Tmat = eye(n)-step*G0*diag(V);

det_phase = zeros(nE,1);
rho_change = zeros(nE,1);

det_phase(ie) = angle(det(Tmat));

%% Density of states

det_phase = unwrap(det_phase);

rho_change = -(1/pi)*gradient(det_phase,dE);

figure;
plot(E_range,rho_change,'LineWidth',1.5);
xlabel('E_0 [eV]');
ylabel('\Delta\rho(E_0)');
title('Change in density of states');
grid on;

%% Modified potential: two barriers with different heights

U = zeros(n,1);

for i = 1:n
    if (xp(i) >= 0 && xp(i) <= 15)
        U(i) = 0.2;
    elseif (xp(i) >= 65 && xp(i) <= 80)
        U(i) = 0.1;
    end
end

V = U/ekinscale;

%% Modified barrier calculation

R_modified = zeros(nE,1);
T_modified = zeros(nE,1);
A_modified = zeros(nE,1);

R_modified(ie) = Ref;
T_modified(ie) = Tra;
A_modified(ie) = 1 - Ref - Tra;

%% Comparison of scattering coefficients

figure;

plot(E_range,R,'b','LineWidth',1.5);
hold on;
plot(E_range,T,'r','LineWidth',1.5);
plot(E_range,A,'g','LineWidth',1.5);

plot(E_range,R_modified,'b--','LineWidth',1.5);
plot(E_range,T_modified,'r--','LineWidth',1.5);
plot(E_range,A_modified,'g--','LineWidth',1.5);

xlabel('E_0 [eV]');
ylabel('Scattering coefficients');

legend('R equal barriers','T equal barriers','A equal barriers',...
    'R modified barriers','T modified barriers','A modified barriers');

grid on;

%% Modified density of states

det_phase_modified = zeros(nE,1);
rho_modified = zeros(nE,1);

det_phase_modified(ie) = imag(log(det(Tmat)));

%% Density of states

det_phase_modified = unwrap(det_phase_modified);

rho_modified = -(1/pi)*gradient(det_phase_modified,dE);

figure;

plot(E_range,rho_modified,'LineWidth',1.5);

xlabel('E_0 [eV]');
ylabel('\Delta\rho(E_0)');

title('Density of states - modified double barrier');

grid on;

figure;

plot(E_range,rho_change,'b','LineWidth',1.5);
hold on;
plot(E_range,rho_modified,'r--','LineWidth',1.5);

xlabel('E_0 [eV]');
ylabel('\Delta\rho(E_0)');

legend('Equal barriers','Modified barriers');

grid on;