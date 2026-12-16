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
%for i=npt:1
%    x(i) = xmin + (i-1)*step;
%end

%% Pinches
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

figure;
plot(x,f,'b-','LineWidth',1.5);
hold on;
plot(x,g,'r--','LineWidth',1.5);
xlabel('Position x [m]');
ylabel('Amplitude');
legend('f(x): displacement','g(x): velocity');
title('Initial conditions: Plucked string');
grid on;

Phi = zeros(nmax,npt);


%% Eigenfunctions
for n=1:nmax
    for i=1:npt
        phi(n,i)=sqrt(2/L)*sin(n*pi*x(i)/L)
    end
end
%% Eigenvalues
for n=1:nmax
    vk(n)=n*pi/L;
end
omega=vk*c;

header{1}='n';
header{2}='vk(n)[1/m]';
header{3}='omegq(n)[Hz]';
header{4}='nu(n) [Hz]';
header{5}='T(n)[s]';
printtable([(1:nmax)' vk' omega' (omega/(2*pi))' (2*pi./omega)'], ...
            'precision',3, ...
            'integer',1, ...
            'Title','Eigenvalues', ...
            'ColName',header)
%disp(table((1:nmax)', vk', omega', (omega/(2*pi))', (2*pi./omega)', ...
%    'VariableNames', header))

Longest_period=(2*pi)/(min(omega));
Shortest_period=(2*pi)/(max(omega));

%% Orthonormalisation
for n=1:nmax
    for i=1:npt
        term(i)=phi(n,i)*phi(n,i);
    end
    phi2(n)=trapz(x,term);
end

%header{1}='n';
%header{2}='<phi(n)|phi(n)>';
%printtable([(1:nmax)' phi2'], ...
%            'precision',6, ...
%            'integer',1, ...
%            'Title','Orthonormalisation', ...
%            'ColName',heqder)
disp(table((1:nmax)', phi2', ...
    'VariableNames', {'n','<phi(n)|phi(n)>'}))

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

%header{1}='n';
%header{2}='<phi(n)|f>';
%header{3}='<phi(n)|g>';
%printtable([(1:nmax)' phidotf' phidotg'], ...
%            'precision',6, ...
%            'integer',1, ...
%            'Title','Overlap Integrals', ...
%            'ColName',header)
disp(table((1:nmax)', phidotf', phidotg', ...
    'VariableNames', {'n','<phi(n)|f>','<phi(n)|g>'}))


%%
for i=1:npt
    fapprox(i)=0;
    gapprox(i)=0;
    for n=1;nmax
        fapprox(i)=fapprox(i)+phidotf(n)*phi(n,i);
        gapprox(i)=gapprox(i)+phidotg(n)*phi(n,i);
    end
end

stats=gof(fapprox,f)

%% Solution at simple times within a period
tmin=0;
tmax=Longest_period/2;
timestep=(tmax-tmin)/(nst-1)

for k=1:nst
    t=tmin+(k-1)*timestep;
    for i=1:npt
        Psi(k,i)=0;
        for n=1:nmax
            buf = phidotf(n)*cos(omega(n)*t) + phidotg(n)*sin(omega(n)*t)/omega(n);
            Psi(k,i)=Psi(k,i)+phi(n,i)*buf;
        end
    end
end

%% Graph of eigenfunctions
if graph_eigenfunctions
    fig1=figure('NumberTitle','off', ...
                'name','Eigenfunctions');
    plot(x/L,phi(1:min(nmax,6),:)); hold on;
    xlim([xmin/L,xmax/L]);
    ylim([-sqrt(2/L),sqrt(2/L)]);
    xlabel('x/L');
    ylabel('Amplitude');
    title('Eigenfunctions');

    plot(x/L,g,'LineStyle',':'); hold on;
    plot(x/L,gapprox,'LineStyle','-');
    grid on;
end

%% Graph of complete solution at some sample times within a period
if graph_sample_times
    fig4=figure('NumberTitle','off', ...
                'name',' solution at some sample times within a period');
    for k=1:nst
        plot(x/L,Psi(k,:));
        ts{k}=sprintf('t =%#10.2E s', tmin+(k-1)*timestep);
        hold on;
    end
    lgd=legend(ts,'Location','eastoutside');
    xlim([xmin,xmax]);
    ylim([-z,z])
    xlabel('x/L');
    ylabel('Ampliude');
    yline(0,'Color','k')
    movegui(fig4,'west')
    title('Complete solution at sample times');
    grid on;
end

%% 10. Movie: Time evolution of the vibrating string

% Normalized position
normx = x/L;

% Fundamental period (longest period of the spectrum)
T1 = 2*pi/omega(1);

% Time discretization
tmin = 0;
tmax = T1;
timestep = (tmax-tmin)/(frames-1);

% Precompute the string shape for every frame
PsiFrames = zeros(frames,npt);

for K = 1:frames
    currentTime = tmin + (K-1)*timestep;
    psi = zeros(1,npt);

    for mode = 1:nmax
        psi = psi + (phidotf(mode)*cos(omega(mode)*currentTime) + ...
            phidotg(mode)/omega(mode)*sin(omega(mode)*currentTime)) * Phi(mode,:);
    end

    PsiFrames(K,:) = psi;
end


% Set vertical limits to accommodate all frames
amplitudeLimit = 1.1*max(abs(PsiFrames(:)));
if amplitudeLimit == 0
    amplitudeLimit = 1;
end

% Initialize movie
fig5 = figure('NumberTitle','off', ...
    'Name',sprintf('Time evolution - Pinch %d',pinch));

plotHandle = plot(normx,PsiFrames(1,:), ...
    'b-','LineWidth',2);

xlim([0 1]);
ylim([-amplitudeLimit amplitudeLimit]);

xlabel('x/L');
ylabel('\Psi(x,t)');
title('Vibrating string');
grid on;
hold on;
yline(0,'Color','k');
hold off;

% Animate
for K = 1:frames
    currentTime = tmin + (K-1)*timestep;

    set(plotHandle,'YData',PsiFrames(K,:));

    title(sprintf('Vibrating string: t = %.5f s',currentTime));

    drawnow;
end

%% 10 Movie
if movie
    norm=x/L;
    tmin=0
    tmax=2 * Longest_period

    timestep=(tmqx-tmin)/(frames-1);

    for i=1:npt
        psi(i)=0
        for n=1:max
            psi(i)=psi(i)+phi(n,i) * phidotf(n);
        end
    end
end
    %Initialize movie
    fig5=figure('NunberTitle', 'off',...
        'name', 'Time evolution');
    plot(normx,psi,'XDataSource','normx','YDataSource','psi');

    xlim([xmin/L,xmqx/L]);  ylim5([-z1,z1]);
    xlabel('x/L'); ylabel('Amplitude');
    yline(0,'Color','k')

    %Loop over frames
    for K=1:frames
        pause(0);
        currentTime = tmin + (K-1)*timestep;
        psi = zeros(1,npt);
        for mode = 1:nmax
            psi = psi + (a(mode)*cos(omega(mode)*currentTime) + ...
                b(mode)/omega(mode)*sin(omega(mode)*currentTime)) * Phi(mode,:);
        end
        set(plotHandle,'YData',psi);
        drawnow;
    end