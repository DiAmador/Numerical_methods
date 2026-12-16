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

% Lifetime effect

tau = 1e-9;                 % Lifetime [s]
Gamma = hbar/(2*tau)/qel;   % Gamma [eV]

% Spatial grid

xp_min = -20;
xp_max = 100;

n = 1200;
step = (xp_max-xp_min)/n;

xp = zeros(n,1);

for i = 1:n
    xp(i) = xp_min + step/2 + (i-1)*step;
end

%% 1 Double barrier potential

U = zeros(n,1);

for i = 1:n
    if (xp(i)>=0 && xp(i)<=15)
        U(i) = 0.2;

    elseif (xp(i)>=65 && xp(i)<=80)
        U(i) = 0.2;
    end
end

% Electric field contribution

U1 = -0.1;                  % Background potential [eV]
Efield = -U1/(80-0);         % Electric field [eV/Angstrom]
W = U;

for i = 1:n
    if (xp(i)>0 && xp(i)<80)
        W(i) = U(i) - Efield*xp(i);
    end
end

% Background potential outside heterostructure

for i = 1:n
    if (xp(i)>=80)
        W(i) = U1;
    end
end

V = W/ekinscale;

% Plot final potential

figure('NumberTitle','off', ...
    'Name','Final Double Barrier Potential');
stairs(xp,W,'LineWidth',1.5);
xlabel('x [Angstrom]');
ylabel('U(x) [eV]');
xlim([xp_min xp_max]);
ylim([-0.15 0.25]);
title('Final Potential with Electric Field');
grid on;

%% 3 Transmission, reflection and absorption
% Grid outside the perturbation

x = zeros(2,1);
x(1) = xp_min-1;
x(2) = xp_max+1;

% Initialize coefficients

Ref = zeros(size(E_0));
Tra = zeros(size(E_0));
Abs = zeros(size(E_0));
RpT = zeros(size(E_0));

% Calculation of R, T and A

for k_index = 1:length(E_0)
    % Wavevectors in the reference system
    K0 = sqrt((E_0(k_index)+1i*Gamma)/ekinscale);
    K1 = sqrt((E_0(k_index)-U1+1i*Gamma)/ekinscale);
    % Reference reflection and transmission amplitudes
    rb = (K0-K1)/(K0+K1);
    tb = 2*K0/(K0+K1);
    % Reflection coefficient from the right
    rR = (K1-K0)/(K1+K0);
    % Incident wave in the heterostructure
    Phi0p = tb*exp(1i*K1*xp);
    % Green's function G_{+,+}
    G1 = zeros(n,n);
    for j = 1:n
        for i = 1:n
            G1(i,j) = step * ( ...
                exp(1i*K1*abs(xp(i)-xp(j))) + ...
                rR*exp(1i*K1*(xp(i)+xp(j))) ) ...
                /(2*1i*K1);
        end
    end
    % Solve the integral equation
    Tmatrix = eye(n,n)-G1*diag(V);
    recip_condition = rcond(Tmatrix);
    Phip = Tmatrix\Phi0p;
    % Reflection amplitude: G_{-,+}
    reflected_scattering = 0;
    for j = 1:n
        Gminus = exp(1i*K1*xp(j))/(1i*(K0+K1));
        reflected_scattering = reflected_scattering + ...
            step*Gminus*V(j)*Phip(j);
    end
    % Total reflection amplitude
    r = rb + reflected_scattering;
    % Transmission amplitude: G_{+,+}, x > xp
    transmitted_scattering = 0;
    for j = 1:n
        Gplus = (exp(-1i*K1*xp(j)) + ...
            rR*exp(1i*K1*xp(j)))/(2*1i*K1);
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

% Check probability balance

fprintf('R + T + A = %.12f\n', ...
    Ref(end)+Tra(end)+Abs(end));
fprintf('R + T = %.12f\n', RpT(end));

% Plot R, T and A

figure('NumberTitle','off', ...
    'Name','Double Barrier: R, T and A');
plot(E_0,Ref,'LineWidth',1.5);
hold on;
plot(E_0,Tra,'LineWidth',1.5);
plot(E_0,Abs,'LineWidth',1.5);
xlabel('Incident energy E_0 [eV]');
ylabel('Probability coefficient');
xlim([E_min E_max]);
legend('R(E_0)','T(E_0)','A(E_0)', ...
    'Location','eastoutside');
title('Double Barrier Resonant Tunneling');
grid on;

%% 4 Density of states
% Density of states (dos)

dos_ref = zeros(size(E_0));
dos_change = zeros(size(E_0));
dos = zeros(size(E_0));

logdet = zeros(size(E_0));
Umat = diag(V);

for k_index = 1:length(E_0)

    % Complex wavevector
    k_0 = sqrt((E_0(k_index)+1i*Gamma)/ekinscale);
    % Green's function
    G0 = zeros(n,n);

    for j = 1:n
        for i = 1:n
            G0(i,j) = step*exp(1i*k_0*abs(xp(i)-xp(j))) ...
                /(2*1i*k_0);
        end
    end
    % Reference density of states
    dos_ref(k_index) = -imag(trace(G0))/pi*(xp_max-xp_min); 
    % Scattering matrix
    Tmatrix = eye(n,n)-G0*Umat;
    % Determinant
    detT = det(Tmatrix);
    detG0 = det(G0);
    % Complex logarithm
    logdet(k_index) = imag(log(detT));
    logdetG(k_index) = imag(log(detG0));
end

% Unwrap the phase of the complex logarithm
logdet = unwrap(logdet);
logdetG = unwrap(logdetG);
% Change in density of states
dos_change = -gradient(logdet,E_step)/(pi*(xp_max-xp_min));
dos_ref = gradient(logdetG,E_step)/(pi*(xp_max-xp_min));
% Total density of states
dos = dos_ref + dos_change;

% Plot density of states
figure('NumberTitle','off', ...
    'Name','Density of States');
plot(E_0,dos,'LineWidth',1.5);
xlabel('Energy E_0 [eV]');
ylabel('Density of states [Angstrom]');
xlim([E_min E_max]);
title('Density of States - Double Barrier');
grid on;