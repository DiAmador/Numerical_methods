clc; close all; clear all;
physicalconstants;
E=((hbar^2*1e20)/(2*elm))/qel; %ev

recipunit=1.0E+10;
ekinscale= ((hbar*recipunit)^2/(2*elm))/qel; %ev
E_0=1;
k_0=sqrt(E_0/ekinscale);
lambda=sqrt(2*pi/k_0);

xp_min=0;
xp_max=1;
n=100;
step=(xp_max-xp_min)/n;
xp=zeros(n,1);
for i=1:n
    xp(i)=xp_min+step/2+(i-1)*step;
end

fprintf('nGRID CRITICAL WAVELENGTHS\n');
fprintf('imitations of discretization grid:\n');
fprintf(['Min. resolvable wavelenght = %#12.4G [Angstrom]\n ',2*step]);
fprintf(['Max. resolvable wavelenght = %#12.4G [Angstrom]\n ',step*n]);
k_grid_low=(2*pi/(step*n))^2;  E_grid_low=k_grid_low*ekinscale;
k_grid_max=(2*pi/(2*step))^2;  E_grid_max=k_grid_max*ekinscale;
fprintf('Internal not impactd by limitations of the grid:');
fprintf('[%#12.4G,%#12.4G] [eV]\n',E_grid_low,E_grid_max);

%%Solving inside the perturbation
xp=zeros(n,1);
for i = 1:n
    xp(i) = xp_min + step/2 + (i-1)*step;
end

Phi0p=exp(1i*k_0*xp);

U=zeros(n,1);
for i=1:n
    U(i)=2;
end

V=U/ekinscale;

G0=zeros(n,n);
for j = 1:n
    for i = 1:n
        G0(i,j) = exp(1i*k_0*abs(xp(i)-xp(j)))/(2*1i*k_0);
    end
end

T=eye(n)-step*G0*diag(V);
recip_condition=rcond(T);
Phip= T\Phi0p;
%probabilityDensity=abs(Phi).^2;


for i=1:n
    Phip2(i)=abs(Phip(i))^2;
end

%Graph
hf(1)=figure('NumberTitle','off','Name',['Square modulus of wavefunction inside pertutbqtion']);
plot(xp,Phip2,'LineWidth',1.5);
xlim([xp_min,xp_max])
xlabel('x [Angstrom]');
movegui(hf(1),'west')

% Grid outside qs well inside perturbation
x_min=-10;
x_max=10;

l=ceil((x_min-xp(i))/step);

x=(l*step+step/2:step:x_max)';
m=numel(x)

for i=1:m
    if (x(i)>=xp(1)&&(x(i)<=xp(n)))
        match=false;
        for j=1:n
            if abs(x(i)-xp(j)) < 1e-12
                match = true;
                break;
            end
        end
        if ~match
            x(i) = NaN;
        end
    end
end

% Propagating the solution outside the perturbation
Phis=zeros(m,1); Phi=zeros(m,1); Proba=zeros(m,1);

for i=1:m
    Phis(i)=0;
    for j=1:n
       Phis(i) = Phis(i) + step * exp(1i*k_0*abs(x(i)-xp(j))) / (2*1i*k_0) * V(j) * Phip(j);
    end
    Phi(i)=exp(1i*k_0*x(i))+Phis(i);
    Proba(i)=abs(Phi(i))^2;
end
Ref=abs(Phis(1)/exp(1i*k_0*x(i)))^2
Tra=Proba(m)
RpT=Ref+Tra

% Plotting curve of potential
Ugraph=zeros(m,1);
for i=1:m
    if (x(i)>=xp(1)&&(x(i)<=xp(n)))
        for j=1:n
            if abs(x(i)-xp(j)) < 1e-12
                Ugraph(i)=U(j);
                break;
            end
        end
    end
end

hf(2)=figure('NumberTitle','off','Name',['Scattering eigenstate']);
plot(x,Proba); hold on;
plot(x,real(Phi)); hold on;
plot(x,imag(Phi)); hold on;
plot(x,Ugraph);
xlim([x_min,x_max]);
xlabel('x [Armstrong]');
legendstring{1}='\Phi(x)^2';
legendstring{2}='re(\Phi(x))';
legendstring{3}='Im(\Phi(x))';
legendstring{4}='U(x) [eV]';
lgd=legend(legendstring, 'location','eastoutside');
movegui(hf(2),'center')

%Current of probability
current=zeros(m,1); deriv=zeros(m,1);

for i=1:m-1
    deriv(i)=(Phi(i+1)-Phi(i))/step;
end
deriv(m)=deriv(m-1);

speed_factor=recipunit*hbar/elm;
speed_factor=speed_factor*1e-6;
for i=1:m
    current(i)=speed_factor*real(conj(Phi(i))*deriv(i)/1i);
end

hf(3)=figure('NumberTitle','off','Name','[Currrent of probability]');
plot(x,current);
axis([x_min,x_max,current(i)*0.9,current(i)*1.1]);
xlabel('x [Angstrom]'); ylabel('J [Mm/s]')
movegui(hf(3),'east')