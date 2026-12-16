%% Precision
tol=1e-12

%% 
physicalconstants;
lifetime=1e-9
Gamma=hbar*(2*pi/lifetime)/qel;
recipunit=1e10;
ratiomass=1;
elm=elm*ratiomass;

E_0=0.15;
U_0=0;
U_1=0;
x_min=-20;
x_max=100;

%% Incident Energy

if (~spectrum && ~tune)
    E_0=11.5;
end

if (~spectrum && tune)
    E_0=11.5;
end

if (spectrum && ~tune)
    E_min=0;
    E_max=20;
    E_step=0.001;

    E_0=[E_min:E_step:E_max];

    if (E_step>Gamma)
        warning(['E_step > Gamma can not capture possible spectral' ...
            'lines of widths Gamma < E_step'])
    end
end

if (spectrume && tune)
    error('Simultaneous spectrum and tune modes not implemented')
end

%% Potential energy profile
% Reference system
U_0=0;
U_1=0;

% Applied voltage
Bias_max=0;
Bias_min=0;
Bias_step=0.005;

Bias=[Bias_min:Bias_step:Bias_max];

%%Localized perturbation such that xp>0
xp_min=0;
xp_max=80;
n=160;

step=(xp_max-xp_min)/n;

if xp_min<0
    error('scatld_input:  xp_min must be > 0')
end

if (xp_min>xp_max)
    error('scatld_input:  xp_max must be > xp_min')
end

xp=zeros(n,1);
 


