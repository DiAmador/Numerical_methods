clc; close all; clear all; 
physicalconstants;

E = ((hbar^2*1e20)/(2*elm))/qel; % eV

recipunit = 1.0E+10;
ekinscale = ((hbar*recipunit)^2/(2*elm))/qel; % eV

% Energy range

E_min = 0;
E_max = 0.3;
E_step = 0.0005;

E_0 = E_min:E_step:E_max;

E0 = 0.01;                 % Fermi energy [eV]

% Lifetime effect

tau = 1e-3;                 % Lifetime [s]
Gamma = hbar/(2*tau)/qel;   % Gamma [eV]

% Spatial grid

xp_min = -20;
xp_max = 100;

xmin = 0;
xmax = 80;

n = 1200;
step = (xp_max-xp_min)/n;

xp = zeros(n,1);

for i = 1:n
    xp(i) = xp_min + step/2 + (i-1)*step;
end

%% 6 Double barrier potential

U = zeros(size(xp));

U((xp >= 0) & (xp <= 15)) = 0.2;
U((xp >= 65) & (xp <= 80)) = 0.2;

% Bias values

U1_values = [-0.2, 0.2];

% Calculate and plot potential profiles

figure('NumberTitle','off', ...
    'Name','Potential profiles for different biases');
for j = 1:length(U1_values)
    U1 = U1_values(j);
    % Electric field
    Efield = -U1/(xmax-xmin);
    % Final potential
    W = zeros(size(xp));
    % Left region
    W(xp < xmin) = 0;
    % Heterostructure
    inside = (xp >= xmin) & (xp <= xmax);
    W(inside) = U(inside) - Efield*xp(inside);
    % Right region
    W(xp > xmax) = U1;
    % Plot
    subplot(1,2,j);
    plot(xp,W,'LineWidth',1.8);
    xlabel('x [Angstrom]');
    ylabel('U(x) [eV]');
    xlim([xp_min xp_max]);
    ylim([-0.3 0.4]);
    title(sprintf('U_1 = %.1f eV',U1));
    grid on;
    hold on;
    yline(0,'k--','LineWidth',0.8);
end
sgtitle('Potential profiles for different applied biases');

%% 7 Reflection, transmission and absorption versus applied bias
% Applied bias range
U1_min = -0.2;
U1_max = 0.2;
U1_step = 0.0005;

U1_range = U1_min:U1_step:U1_max;

% Grid inside the heterostructure
inside = (xp >= xmin) & (xp <= xmax);

xsc = xp(inside);
m = length(xsc);

% Initialize coefficients
Ref = zeros(size(U1_range));
Tra = zeros(size(U1_range));
Abs = zeros(size(U1_range));
RpT = zeros(size(U1_range));

% Incident wavevector (constant energy)
K0 = sqrt((E0+1i*Gamma)/ekinscale);

% Calculation of R, T and A

for k_index = 1:length(U1_range)

    U1 = U1_range(k_index);

    % Electric field
    Efield = -U1/(xmax-xmin);

    % Potential inside the heterostructure
    W = U(inside) - Efield*xsc;

    % Perturbation relative to the reference step
    V = (W - U1)/ekinscale;

    % Wavevector in the right reference region
    K1 = sqrt((E0-U1+1i*Gamma)/ekinscale);

    % Reference reflection and transmission amplitudes
    rb = (K0-K1)/(K0+K1);
    tb = 2*K0/(K0+K1);

    % Reflection coefficient from the right
    rR = (K1-K0)/(K1+K0);

    % Incident wave in the heterostructure
    Phi0p = tb*exp(1i*K1*xsc);

    % Green's function G(+,+)
    G1 = zeros(m,m);

    for j = 1:m
        for i = 1:m

            G1(i,j) = step * ( ...
                exp(1i*K1*abs(xsc(i)-xsc(j))) + ...
                rR*exp(1i*K1*(xsc(i)+xsc(j))) ) ...
                /(2*1i*K1);

        end
    end

    % Solve the integral equation
    Tmatrix = eye(m,m)-G1*diag(V);

    recip_condition = rcond(Tmatrix);

    Phip = Tmatrix\Phi0p;

    % Reflection amplitude: G(-,+)
    reflected_scattering = 0;

    for j = 1:m

        Gminus = exp(1i*K1*xsc(j))/(1i*(K0+K1));

        reflected_scattering = reflected_scattering + ...
            step*Gminus*V(j)*Phip(j);

    end

    % Total reflection amplitude
    r = rb + reflected_scattering;

    % Transmission amplitude: G(+,+), x > xp
    transmitted_scattering = 0;

    for j = 1:m

        Gplus = (exp(-1i*K1*xsc(j)) + ...
            rR*exp(1i*K1*xsc(j)))/(2*1i*K1);

        transmitted_scattering = transmitted_scattering + ...
            step*Gplus*V(j)*Phip(j);

    end

    % Total transmission amplitude
    t = tb + transmitted_scattering;

    % Reflection coefficient
    Ref(k_index) = abs(r)^2;

    % Transmission coefficient (flux ratio)
    Tra(k_index) = real(K1)/real(K0)*abs(t)^2;

    % Absorption coefficient
    Abs(k_index) = 1-Ref(k_index)-Tra(k_index);

    RpT(k_index) = Ref(k_index)+Tra(k_index);

end

%% Check probability balance

fprintf('R + T + A = %.12f\n', ...
    Ref(end)+Tra(end)+Abs(end));

fprintf('R + T = %.12f\n', RpT(end));

%% Plot R, T and A

figure('NumberTitle','off', ...
    'Name','Double Barrier: R, T and A versus U1');

plot(U1_range,Ref,'LineWidth',1.5);
hold on;

plot(U1_range,Tra,'LineWidth',1.5);

plot(U1_range,Abs,'LineWidth',1.5);

xlabel('Applied bias U_1 [eV]');
ylabel('Probability coefficient');

xlim([U1_min U1_max]);

legend('R(U_1)','T(U_1)','A(U_1)', ...
    'Location','eastoutside');

title('Double Barrier Resonant Tunneling');

grid on;