
close all; clear all; clc;

%% Given Data
L = 0.328; % String length [m]
m = 0.660E-3; % String mass per unit length [kg/m]
ML = m*L; % Mass of the string [kg]
F = 55.0; % Tension force applied to the string [N]
c = sqrt(F/m); % velocity [m/s]
pinch = 1; %
nmax = 10; %
npt = 201; %
nst = 13; %
frames = 200; %

%% Graph Commands
graph_eigenfunctions=true;
graph_pinch=true;
graph_approx=true;
graph_sample_times=true;
movie=false;

%% Defining the array and discretized value of x
xmin = 0;
xmax = L;
x = linspace(xmin,xmax,npt);
%step = (xmax-xmin)/(npt-1);
%for i=1:npt
%    x(i) = xmin + (i-1)*step;
%end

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
        g(i)=0;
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
    mode=3;
    for i=1:npt
        f(i)=sqrt(2/L)*sin(mode*pi*x(i)/L);
    end
    for i=1:npt
        g(i)=0;
    end
    z=sqrt(2/L);
    pinch_defined=true;
end

if ~pinch_defined
    error('Pinch not defined');
end

%% Graph of initial conditions
if graph_pinch
    fig0=figure('NumberTitle','off', ...
                'name','Initial conditions');
    plot(x,f,'b-','LineWidth',1.5);
    hold on;
    plot(x,g,'r--','LineWidth',1.5);
    xlabel('Position x [m]');
    ylabel('Amplitude');
    legend('f(x): displacement','g(x): velocity');
    title('Initial conditions: Plucked string');
    grid on;
end

%% Eigenfunctions
phi=zeros(nmax,npt);

for n=1:nmax
    for i=1:npt
        phi(n,i)=sqrt(2/L)*sin(n*pi*x(i)/L);
    end
end

%% Eigenvalues
for n=1:nmax
    vk(n)=n*pi/L;
end

omega=vk*c;

header{1}='n';
header{2}='vk(n) [1/m]';
header{3}='omega(n) [rad/s]';
header{4}='nu(n) [Hz]';
header{5}='T(n) [s]';

printtable([(1:nmax)' vk' omega' (omega/(2*pi))' (2*pi./omega)'], ...
            'precision',3, ...
            'integer',1, ...
            'Title','Eigenvalues', ...
            'ColName',header);

Longest_period=(2*pi)/(min(omega));
Shortest_period=(2*pi)/(max(omega));

%% Orthonormalisation
for n=1:nmax
    for i=1:npt
        term(i)=phi(n,i)*phi(n,i);
    end
    phi2(n)=trapz(x,term);
end

header{1}='n';
header{2}='<phi(n)|phi(n)>';

printtable([(1:nmax)' phi2'], ...
            'precision',6, ...
            'integer',1, ...
            'Title','Orthonormalisation', ...
            'ColName',header);

%% Overlap Integrals
for n=1:nmax
    for i=1:npt
        term(i)=phi(n,i)*f(i);
    end
    phidotf(n)=trapz(x,term);

    for i=1:npt
        term(i)=phi(n,i)*g(i);
    end
    phidotg(n)=trapz(x,term);
end

header{1}='n';
header{2}='<phi(n)|f>';
header{3}='<phi(n)|g>';

printtable([(1:nmax)' phidotf' phidotg'], ...
            'precision',6, ...
            'integer',1, ...
            'Title','Overlap Integrals', ...
            'ColName',header);

%% Reconstruction using nmax eigenfunctions
for i=1:npt
    fapprox(i)=0;
    gapprox(i)=0;
    for n=1:nmax
        fapprox(i)=fapprox(i)+phidotf(n)*phi(n,i);
        gapprox(i)=gapprox(i)+phidotg(n)*phi(n,i);
    end
end

if exist('gof','file')
    stats=gof(fapprox,f);
else
    RMSE=sqrt(mean((f-fapprox).^2));
    SSE=sum((f-fapprox).^2);
    SST=sum((f-mean(f)).^2);
    R2=1-SSE/SST;
    fprintf('\nRMSE = %.4e\n',RMSE);
    fprintf('R^2 = %.6f\n',R2);
end

%% Graph of approximation
if graph_approx
    fig3=figure('NumberTitle','off', ...
                'name','Approximation');

    plot(x,f,'b-','LineWidth',1.5);
    hold on;
    plot(x,fapprox,'r--','LineWidth',1.5);
    xlabel('x [m]');
    ylabel('Amplitude');
    legend('f(x)','fapprox(x)','Location','best');
    title('Initial displacement and its approximation');
    grid on;
    hold off;
end

%% Solution at simple times within a period
tmin=0;
tmax=Longest_period/2;
timestep=(tmax-tmin)/(nst-1);

for k=1:nst
    t=tmin+(k-1)*timestep;
    for i=1:npt
        Psi(k,i)=0;
        for n=1:nmax
            buf=phidotf(n)*cos(omega(n)*t) ...
                +phidotg(n)*sin(omega(n)*t)/omega(n);
            Psi(k,i)=Psi(k,i)+phi(n,i)*buf;
        end
    end
end

%% Graph of eigenfunctions
if graph_eigenfunctions
    fig1=figure('NumberTitle','off', ...
                'name','Eigenfunctions');
    plot(x/L,phi(1:min(nmax,6),:));
    xlim([xmin/L,xmax/L]);
    ylim([-sqrt(2/L),sqrt(2/L)]);
    xlabel('x/L');
    ylabel('Amplitude');
    title('Eigenfunctions');
    grid on;
end

%% Graph of complete solution at some sample times within a period
if graph_sample_times
    fig4=figure('NumberTitle','off', ...
                'name','Solution at sample times');
    for k=1:nst
        plot(x,Psi(k,:));
        ts{k}=sprintf('t =%#10.2E s',tmin+(k-1)*timestep);
        hold on;
    end
    lgd=legend(ts,'Location','eastoutside');
    xlim([xmin,xmax]);
    ylim([-z,z]);
    xlabel('x [m]');
    ylabel('Amplitude');
    yline(0,'Color','k');
    movegui(fig4,'west');
    title('Complete solution at sample times');
    grid on;
end
