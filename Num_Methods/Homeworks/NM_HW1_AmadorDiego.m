close all; clear all; clc;
%% Given Data

L = 0.328; % String length [m]
m = 0.660E-3; % String mass per unit length [kg/m]
ML = m*L; % Mass of the string [kg]
F = 55.0; % Tension force applied to the string [N]
c = sqrt(F/m); % velocity [m/s]
pinch = 3; % 
nmax = 10; % 
npt = 201; % 
nst = 13; % 
frames = 1500; %
movie = true; %
gamma = 100;     % Damping coefficient [1/s] 

%% Time needed for amplitude to decay by a factor of 10^-2

tmax = log(100)/gamma;

fprintf('Damping coefficient gamma = %.2f 1/s\n',gamma);
fprintf('Time for amplitude to decay to 1%% = %.5f s\n',tmax);

% Fundamental angular frequency
omega1 = pi*c/L;

fprintf('Fundamental angular frequency = %.2f rad/s\n',omega1);

%% 2. Defining the array and discretized value of x 

xmin = 0;
xmax = L;
x = linspace(xmin,xmax,npt);

%% 3. Pinches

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
        elseif (p1<x(i)&&x(i)<=p2);
            f(i)=((z1-z2)/(p1-p2))*(x(i)-p1)+z1;
        else
            f(i)=z2*(x(i)-L)/(p2-L);
        end
    end
    for i=1:npt
        g(i)=0;
    end
    z=max(abs(z1),abs(z2));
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

% Plot initial conditions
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

%% 4. Plot eigenfunctions for different n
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

%% 5. Damped frequencies and periods

n = 1:nmax;

k = n*pi/L; % Wave numbers [1/m]
omega = c*k; % Undamped angular frequencies [rad/s]
Omega = sqrt(omega.^2-gamma^2); % Damped angular frequencies [rad/s]

nu = Omega/(2*pi); % Damped frequencies [Hz]
T = 1./nu; % Damped periods [s]

header{1}='n';
header{2}='vk(n)[1/m]';
header{3}='omega(n)[Hz]';
header{4}='nu(n) [Hz]';
header{5}='T(n)[s]';
printtable([(1:nmax)' k' omega' (omega/(2*pi))' (2*pi./omega)'], ...
    'precision',3, ...
    'integer',1, ...
    'Title','Eigenvalues', ...
    'ColName',header)

Longest_period=(2*pi)/(min(Omega));
Shortest_period=(2*pi)/(max(Omega));

%What differences should you observe?
%1) Low modes are affected more strongly. The relative difference between 
% \(\Omega_n\) and \(\omega_n\) is largest for \(n=1\).
%2) The difference decreases with increasing \(n\). Higher modes have larger undamped frequencies, 
% so the same damping coefficient has a smaller relative effect.
%3) Increasing \(\gamma\) increases the difference. As \(\gamma\) approaches \(\omega_1/2\), 
% the effect becomes more noticeable, particularly for the fundamental mode.
    
%% 6. Numerical orthonormality test

for n=1:nmax
    for i=1:npt
        term(i)=Phi(n,i)*Phi(n,i);
    end
    phi2(n)=trapz(x,term);
end

header{1}='n';
header{2}='<Phi(n)|Phi(n)>';
printtable([(1:nmax)' phi2'], ...
            'precision',6, ...
            'integer',1, ...
            'Title','Orthonormalisation', ...
            'ColName',header)

%% 7. Overlap integrals

phidotf = zeros(1,nmax);
phidotg = zeros(1,nmax);

for n = 1:nmax
    phidotf(n) = trapz(x,Phi(n,:).*f);
    phidotg(n) = trapz(x,Phi(n,:).*g);
end

header{1}='n';
header{2}='<Phi(n)|f>';
header{3}='<Phi(n)|g>';
printtable([(1:nmax)' phidotf' phidotg'], ...
            'precision',6, ...
            'integer',1, ...
            'Title','Overlap Integrals', ...
            'ColName',header)

%% 8. Reconstruction using nmax eigenfunctions

fapprox = phidotf*Phi;
gapprox = phidotg*Phi;

% Compare initial displacement and its approximation
figure;
plot(x,f,'b-','LineWidth',1.5);
hold on;
plot(x,fapprox,'r--','LineWidth',1.5);
xlabel('Position x [m]');
ylabel('Displacement');
title('Initial displacement: exact and approximate');
legend('f(x)','f_{approx}(x)');
grid on;
hold off;

% Compare initial velocity and its approximation
figure;
plot(x,g,'b-','LineWidth',1.5);
hold on;
plot(x,gapprox,'r--','LineWidth',1.5);
xlabel('Position x [m]');
ylabel('Velocity');
title('Initial velocity: exact and approximate');
legend('g(x)','g_{approx}(x)');
grid on;
hold off;

% Quantitative goodness of fit
stats = gof(fapprox,f)

%% 9. Time evolution of the string

t = linspace(0,tmax,nst);
Psi = zeros(nst,npt);

for j = 1:nst
    for n = 1:nmax
        an = phidotf(n);
        bn = (phidotg(n)+gamma*phidotf(n))/Omega(n);

        Psi(j,:) = Psi(j,:) + exp(-gamma*t(j)) * ...
            (an*cos(Omega(n)*t(j)) + ...
            bn*sin(Omega(n)*t(j))) * Phi(n,:);
    end
end

% Plot the successive amplitude patterns
figure;
hold on;

for j = 1:nst
    plot(x,Psi(j,:),'LineWidth',1.2);
end

xlabel('Position x [m]');
ylabel('\Psi(x,t)');
title('Damped vibration of the string');
legend('t_1','t_2','t_3','t_4','t_5','t_6','t_7', ...
       't_8','t_9','t_{10}','t_{11}','t_{12}','t_{13}');
grid on;
hold off;

%% 10 Movie

tmovie = linspace(0,tmax,frames);
PsiMovie = zeros(frames,npt);

% Calculate the displacement at each movie frame
for j = 1:frames
    for n = 1:nmax
        an = phidotf(n);
        bn = (phidotg(n)+gamma*phidotf(n))/Omega(n);

        PsiMovie(j,:) = PsiMovie(j,:) + exp(-gamma*tmovie(j)) * ...
            (an*cos(Omega(n)*tmovie(j)) + ...
            bn*sin(Omega(n)*tmovie(j))) * Phi(n,:);
    end
end

% Initialize the movie
figure;
h = plot(x,PsiMovie(1,:),'b-','LineWidth',2);
xlabel('Position x [m]');
ylabel('\Psi(x,t)');
title('Damped vibrating string');
grid on;
xlim([0 L]);
ylim(1.1*[-max(abs(f)) max(abs(f))]);

% Animate the string
for j = 1:frames
    if isgraphics(h)
        set(h,'YData',PsiMovie(j,:));
    else
        break;
    end
    set(h,'YData',PsiMovie(j,:));
    title(sprintf('Damped vibrating string: t = %.5f s',tmovie(j)));
    drawnow;
    pause(0.01);
end