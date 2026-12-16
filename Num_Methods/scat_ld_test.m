%% Density of states

for k=1:numel(k_0)
    dos_ref(k)=-imag(1/2*1i*k_0(k)*pi);
end

tol = 1e-12;
length(E_0)
length(k_0)
dos_ref0 = zeros(size(E_0));

for k = 1:numel(E_0)
    if abs(E_0(k)) < tol
        dos_ref0(k) = Inf;
    else
        dos_ref0(k)=-imag(1/(2*1i*k_0(k)*pi));
    end
end

%% conversion of units

dos_ref=dos_ref/ekinscale;
dos_ref0=dos_ref0/ekinscale;


%% Density of states of reference system
%% Associated with the discretization grid

ld = zeros(size(E_0));
ld0 = zeros(size(E_0));

for k = 1:numel(E_0)

    ld(k)  = log(det(M(:,:,k)));
    ld0(k) = log(det(M0(:,:,k)));

end

dos_ref_grid=gradient(lc0,E_step)/(pi*(xp_max-xp_min));

%% change of density of states

lc=unwrap(ld);

delta_dos=-gradient(lc,E_step)/(pi*(xp_max-xp_min));

%% Density of states of perturbed system

dos=dos_ref_grid+delta_dos;

header{1}='E_0';       header{2}='dos';
header{3}='delta_dos'; header{4}='dos_ref_grid';
header{5}='dos_ref';   header{6}='dos_ref0';
printtable(['E_0' 'dos' 'delta_dos' 'dos_ref_grid' 'dos_ref' 'dos_ref0'], ...
    'file',dosfile, ...
    'precision',6,'colname')

fprintf('DOS results saved in %s\n\n',dosfile);

%% Plot of density of states