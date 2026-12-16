% Spectrum
physicalconstants
E=((hbar^2*1e20)/(2*elm))/qel; %ev

recipunit=1.0E+10;
ekinscale= ((hbar*recipunit)^2/(2*elm))/qel; %ev

xp_min=0
xp_max=1

n=100
step=(xp_max-xp_min)/n

E_min=0
E_max=10
E_step=0.1

E_0=[E_min:E_step:E_max];
k_0=sqrt(E_0/ekinscale);

xp=zeros(n,1);
for i=1:n
    xp(i)=xp_min+step/2+(i-1)*step;
end

fprintf('nGRID CRITICAL WAVELENGTHS\n');
fprintf('imitations of discretization grid:\n')
fprintf(['Min. resolvable wavelenght = %#12.4G [Angstrom]\n ',2*step])
fprintf(['Max. resolvable wavelenght = %#12.4G [Angstrom]\n ',step*n])
k_grid_low=(2*pi/(step*n))^2;  E_grid_low=k_grid_low*ekinscale;
k_grid_max=(2*pi/(2*step))^2;  E_grid_max=k_grid_max*ekinscale;
fprintf('Internal not impactd by limitations of the grid:')
fprintf('[%#12.4G,%#12.4G] [eV]\n',E_grid_low,E_grid_max)

%%Solving inside the perturbation
xp=zeros(n,1);
for i = 1:n
    xp(i) = xp_min + step/2 + (i-1)*step;
end

Phi0p=exp(1i*k_0(1)*xp);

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
recip_condition=rcond(T)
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
x_min=-10
x_max=10

l=ceil((x_min-xp(i))/step)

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
m=2; x=zeros(m,1); Phis=zeros(m,1); Phi=zeros(m,1); Proba=zeros(m,1);
x(1)=xp_min-1;
x(2)=xp_max+1;

G0=zeros(n,n);

for k=1:length(E_0)
    if (E_0(k)==0)
        Ref(k)=1;
        Tra(k)=0;
        RpT(k)=1;
    else
        Phi0p=exp(1i*k_0(k)*xp);
        for j=1:n
            for i=1:n
                G0(i,j)=step*exp(1i*k_0(k)*abs(xp(i)-xp(j)))/(2*1i*k_0(k));
            end
        end
        T=eye(n,n)-G0*diag(V);
        Phip=T\Phi0p;
        
        for i=1:m
            Phis(i)=0;
            for j=1:n
                Phis(i)=Phis(i)+step*exp(1i*k_0(k)*abs(x(i)-xp(j)))/(2*1i*k_0(k))*V(j)*Phip(j);
            end
            Phi(i)=exp(1i*k_0(k)*x(i))+Phis(i);
        end
        Ref(k)=abs(Phis(1))^2;
        Tra(k)=abs(Phi(2))^2;
        RpT(k)=Ref(k)+Tra(k);
    end
end
toc

header{1}='k'; header{2}='E_0';
header{3}='R'; header{4}='T'; header{5}='R+T'
printtable([(1:k)' E_0' Ref' Tra' RpT'], ...
    'precision',6,'Integer',1,'colname',header)

%Plot
h=plot(E_0,Ref); hold on;
plot(E_0,Tra);
xlabel('E [eV]'); xlim([E_min,E_max]);
legendstring{1}='R(E)';
legendstring{2}='T(E)';
lgd=legend(legendstring,'Location','eastoutside');