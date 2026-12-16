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

xp_min = 0;
xp_max = 80;

n = 160;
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

V = U/ekinscale;

% Plot potential

figure('NumberTitle','off', ...
    'Name','Double Barrier Potential');
stairs(xp,U,'LineWidth',1.5);
xlabel('x [Angstrom]');
ylabel('U(x) [eV]');
xlim([xp_min xp_max]);
ylim([-0.02 0.25]);
title('Double Barrier Potential');
grid on;

%% 2 Transmission, reflection and absorbtion 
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

    % Complex wavevector
    k_0 = sqrt((E_0(k_index)+1i*Gamma)/ekinscale);

    % Incident wave
    Phi0p = exp(1i*k_0*xp);

    % Green's function
    G0 = zeros(n,n);
    for j = 1:n
        for i = 1:n
            G0(i,j) = step*exp(1i*k_0*abs(xp(i)-xp(j))) ...
                      /(2*1i*k_0);
        end
    end

    % Solve the linear system
    Tmatrix = eye(n,n)-G0*diag(V);
    recip_condition = rcond(Tmatrix);
    Phip = Tmatrix\Phi0p;

    % Scattered wave at the left boundary
    Phis_left = 0;
    for j = 1:n
        Phis_left = Phis_left + ...
            step*exp(1i*k_0*abs(x(1)-xp(j))) ...
            /(2*1i*k_0)*V(j)*Phip(j);
    end

    % Total wave at the right boundary
    Phis_right = 0;
    for j = 1:n
        Phis_right = Phis_right + ...
            step*exp(1i*k_0*abs(x(2)-xp(j))) ...
            /(2*1i*k_0)*V(j)*Phip(j);
    end
    Phi_right = exp(1i*k_0*x(2))+Phis_right;

    % Scattering amplitudes
    r = Phis_left/exp(-1i*k_0*x(1));
    t = Phi_right/exp(1i*k_0*x(2));

    % Reflection and transmission coefficients
    Ref(k_index) = abs(r)^2;
    Tra(k_index) = abs(t)^2;

    % Absorption coefficient
    Abs(k_index) = 1-Ref(k_index)-Tra(k_index);
    RpT(k_index) = Ref(k_index)+Tra(k_index);

end

fprintf('R + T + A = %.12f\n', ...
    Ref(k_index)+Tra(k_index)+Abs(k_index));
fprintf('R + T = %.12f\n', ...
    RpT(k_index));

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

dos_ref = zeros(size(E_0));
dos_change = zeros(size(E_0));
dos = zeros(size(E_0));

% Density of states (dos)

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
    dos_ref(k_index) = -imag(trace(G0))/pi;

    % Scattering matrix
    Tmatrix = eye(n,n)-G0*Umat;

    % Determinant
    detT = det(Tmatrix);

    % Complex logarithm
    logdet(k_index) = log(abs(detT)) ...
        + 1i*angle(detT);

end

% Unwrap the phase of the complex logarithm
logdet = real(logdet) + 1i*unwrap(imag(logdet));

% Change in density of states
dos_change = -imag(gradient(logdet,E_0))/pi*(xp_max-xp_min);

% Total density of states
dos = dos_ref + dos_change;

dos_ref(k_index) = -imag(trace(G0))/pi;
Tmatrix = eye(n,n)-G0*Umat;
detT = det(Tmatrix);
logdet = real(logdet) + 1i*unwrap(imag(logdet));
dos_change = -imag(gradient(logdet,E_0))/pi*(xp_max-xp_min);
dos = dos_ref + dos_change;

% Plot density of states
figure('NumberTitle','off', ...
    'Name','Density of States');
plot(E_0,dos,'LineWidth',1.5);
xlabel('Energy E_0 [eV]');
ylabel('Density of states');
xlim([E_min E_max]);
title('Density of States - Double Barrier');
grid on;

% Compare DOS and reflection

figure;
plot(E_0,dos/max(dos),'LineWidth',1.5);
hold on;
plot(E_0,Ref,'LineWidth',1.5);
xlabel('Energy E_0 [eV]');
ylabel('Normalized values');
legend('Normalized DOS','Reflection');
title('DOS and Reflection Comparison');
grid on;

% Compare DOS and transmission

figure;
plot(E_0,dos/max(dos),'LineWidth',1.5);
hold on;
plot(E_0,Tra,'LineWidth',1.5);
xlabel('Energy E_0 [eV]');
ylabel('Normalized values');
legend('Normalized DOS','Transmission');
title('DOS and Transmission Comparison');
grid on;
