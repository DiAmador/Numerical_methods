close all; clear all; clc;
%% Given Data
L = 0.328; % String length [m]
m = 0.660E-3; % String mass per unit length [kg/m]
ML = m*L; % Mass of the string [kg]
F = 55.0; % Tension force applied to the string [N]
c = sqrt(F/m); % velocity [m/s]
pinch = 2; % 
nmax = 10; % 
npt = 201; % 
nst = 13; % 
frames = 1500; %
movie = true; % 

%% Defining the array and discretized value of x  
xmin = 0;
xmax = L;
x = linspace(xmin,xmax,npt);

%% Pinches
f = zeros(1,npt);
g = zeros(1,npt);

pinch_defined=false;
if (pinch==1);
    z=1;
    p=L/2;
    for i=1:npt
        if (x(i)<=p);
            f(i)=z*x(i)/p;
        else
            f(i)=z*(x(i)-L)/(p-L);
        end
    end
    for i=1:npt
        g(i)=0
    end
pinch_defined=true;
end

if (pinch==2);
    z1=1;
    z2=-z1;
    p1=L/4;
    p2=3*L/4;
    for i=1:npt
        if (x(i)<=p1);
            f(i)=z1*x(i)/p1;
        elseif (p1<x(i)&& x(i)<=p2);
            f(i)=((z1-z2)/(p1-p2))*(x(i)-p1)+z1;
        end
    end
    for i=1:npt
        g(i)=0
    end
    z=max(abs(z1),abs(z2))
    pinch_defined=true;
end

if (pinch==3);
    m=3;
    for i=1:npt
        f(i)=sqrt(2/L)*sin(m*pi*x(i)/L);
    end
    for i=1:npt
        g(i)=0
    end
    z=sqrt(2/L)
    pinch_defined=true;
end

if ~pinch_defined
    error('Pinch not defined');
end

%% Plot initial conditions
figure;
plot(x,f,'b-','LineWidth',1.5);
hold on;
plot(x,g,'r--','LineWidth',1.5);
xlabel('Position x [m]');
ylabel('Amplitude');
legend('f(x): displacement','g(x): velocity');
title(sprintf('Initial conditions: pinch type %d',pinch));
grid on;
hold off;

Phi = zeros(nmax,npt);

for n = 1:nmax
    Phi(n,:) = sqrt(2/L)*sin(n*pi*x/L);
end

%% Plot eigenfunctions for different n
figure;
hold on;

for n = 1:5
    plot(x,Phi(n,:),'DisplayName',sprintf('n = %d',n));
end

xlabel('Position x [m]');
ylabel('\Phi_n(x) [m^{-1/2}]');
title('Eigenfunctions of the vibrating string');
legend('Location','best');
grid on;
hold off;

%% Frequencies
n = (1:nmax)';

omega = n*pi*c/L;   % Angular frequency [rad/s]
nu = omega/(2*pi);  % Frequency [Hz]

T = 1./nu;          % Period [s]

%% Display table
Results = table(n, omega, nu, T, ...
    'VariableNames', {'n','Omega_rad_s','Frequency_Hz','Period_s'});

disp(Results);

fprintf(' n     omega [rad/s]    nu [Hz]    T [ms]\n');

for k = 1:nmax
    fprintf('%2d     %10.3g      %7.3g    %7.3g\n', ...
        n(k), omega(k), nu(k), 1000*T(k));
end
    
%% 6. Numerical orthonormality test

Overlap = zeros(nmax,nmax);

for n = 1:nmax
    for m = 1:nmax
        Overlap(n,m) = trapz(x, Phi(n,:).*Phi(m,:));
    end
end

fprintf('\nOrthonormality matrix <Phi_n|Phi_m>:\n');
disp(Overlap);

% Compare with the identity matrix
Identity = eye(nmax);
ErrorOrtho = abs(Overlap - Identity);

fprintf('Maximum absolute error = %.3e\n', max(ErrorOrtho(:)));

%% 7. Overlap integrals

a = zeros(nmax,1);
b = zeros(nmax,1);

for n = 1:nmax
    a(n) = trapz(x, Phi(n,:).*f);
    b(n) = trapz(x, Phi(n,:).*g);
end

ResultsOverlap = table((1:nmax)', a, b, ...
    'VariableNames', {'n','Overlap_f','Overlap_g'});

fprintf('\nOverlap integrals for pinch type %d:\n', pinch);
disp(ResultsOverlap);

%% 8. Reconstruction using nmax eigenfunctions

fapprox = a.' * Phi;
gapprox = b.' * Phi;

% Plot initial displacement
figure;
plot(x, f, 'k-', 'LineWidth', 1.8);
hold on;
plot(x, fapprox, 'r--', 'LineWidth', 1.5);
xlabel('Position x [m]');
ylabel('Displacement');
legend('f(x)', 'f_{approx}(x)', 'Location', 'best');
title(sprintf('Displacement reconstruction: pinch %d', pinch));
grid on;
hold off;

% Plot initial velocity
figure;
plot(x, g, 'k-', 'LineWidth', 1.8);
hold on;
plot(x, gapprox, 'b--', 'LineWidth', 1.5);
xlabel('Position x [m]');
ylabel('Velocity');
legend('g(x)', 'g_{approx}(x)', 'Location', 'best');
title(sprintf('Velocity reconstruction: pinch %d', pinch));
grid on;
hold off;

% Quantitative goodness-of-fit measures
RMSE = sqrt(mean((f - fapprox).^2));
SSE = sum((f - fapprox).^2);
SST = sum((f - mean(f)).^2);
R2 = 1 - SSE/SST;

fprintf('\nGoodness of fit for pinch type %d:\n', pinch);
fprintf('RMSE = %.4e\n', RMSE);
fprintf('R^2  = %.6f\n', R2);

stats=gof(fapprox,f)

%% 9. Time evolution of the string

% Angular frequencies
n = (1:nmax)';
omega = n*pi*c/L;

% Fundamental period: longest period in the spectrum
T1 = 2*pi/omega(1);

% Sample nst times over one fundamental period
t = linspace(0, T1, nst);

% Calculate Psi(x,t)
Psi = zeros(nst, npt);

for j = 1:nst
    for k = 1:nmax
        Psi(j,:) = Psi(j,:) + ...
            (a(k)*cos(omega(k)*t(j)) + ...
            b(k)/omega(k)*sin(omega(k)*t(j))) * Phi(k,:);
    end
end

% Plot all amplitude patterns on the same graph
figure;
hold on;

for j = 1:nst
    plot(x, Psi(j,:), ...
        'DisplayName', sprintf('t = %.3g s', t(j)));
end

xlabel('Position x [m]');
ylabel('\Psi(x,t)');
title(sprintf('String evolution: pinch type %d', pinch));
legend('Location', 'eastoutside');
grid on;
hold off;

%% 10 Movie
if movie

    normx = x/L;

    % Longest period of the spectrum
    Longest_period = 2*pi/omega(1);

    tmin = 0;
    tmax = 2*Longest_period;

    timestep = (tmax-tmin)/(frames-1);

    % Initial displacement at t = 0
    psi = zeros(1,npt);

    for i = 1:npt
        for n = 1:nmax
            psi(i) = psi(i) + Phi(n,i)*a(n);
        end
    end

    % Initialize movie
    fig5 = figure('NumberTitle','off', ...
        'Name','Time evolution');

    plotHandle = plot(normx,psi,'b-','LineWidth',1.5);

    xlim([xmin/L,xmax/L]);

    % Set amplitude limits
    zplot = max(abs(psi));
    if zplot == 0
        zplot = 1;
    end
    ylim([-1.1*zplot,1.1*zplot]);

    xlabel('x/L');
    ylabel('Amplitude');
    title('Time evolution of the vibrating string');
    grid on;
    hold on;
    yline(0,'Color','k');
    hold off;

    % Loop over frames
    for K = 1:frames

        currentTime = tmin + (K-1)*timestep;

        psi = zeros(1,npt);

        for mode = 1:nmax
            psi = psi + ...
                (a(mode)*cos(omega(mode)*currentTime) + ...
                b(mode)/omega(mode)*sin(omega(mode)*currentTime)) ...
                * Phi(mode,:);
        end

        set(plotHandle,'YData',psi);

        title(sprintf('Time evolution: t = %.5f s',currentTime));

        drawnow;
    end

end