%{
Submitted By,
Mayank Pandey
Indranuj Sharma
Mayank Gupta
Rahul Jiji
%}



clear all;
clc;
TOL = 1e-6;


%% Laminate configuration
n = 8;                      % Number of laminae
%theta = [0,45,45,0];      % Stacking Sequence

data = readmatrix("Lamina.xlsx", "Sheet", 'Sheet1', "Range",'B2:Q9');
M = cell(1,n);

for i=1:n
    M{i} = data(i,:);
end

h = sum(data(:,6));             % Stacking sequence (degree)

theta = zeros(1,n);
for i=1:n
    theta(i) = zeros(1,1);
end
for i=1:n
    theta(i) = data(i,7);
end



%% Reduced transformed stiffness matrix Q_bar
% Transformation matrix
T = cell(1,n);

for i=1:n
    T{i} = zeros(3,3);
end
for i=1:n
    x = theta(i);
    T{i} = [(cosd(x))^2, (sind(x))^2, 2*sind(x)*cosd(x);
     (sind(x))^2, (cosd(x))^2, -2*sind(x)*cosd(x);
     -sind(x)*cosd(x), sind(x)*cosd(x), (cosd(x))^2 - (sind(x))^2];
end
% Inverse Transformation Matrix
T_inv = cell(1,n);
for i=1:n
    T_inv{i} = zeros(3,3);
end

for i=1:n
    x = theta(i);
    T_inv{i} = inv(T{i});
end

% Reuter's matrix
R = [1,0,0;
     0,1,0;
     0,0,2];

% Stiffness Matrix Q
Q = cell(1,n);

for i=1:n
    Q{i} = zeros(3,3);
end
for i=1:n
    Q{i} = [M{i}(1)/(1-M{i}(4)*M{i}(5)), M{i}(4)*M{i}(2)/(1-M{i}(4)*M{i}(5)), 0;
            M{i}(4)*M{i}(2)/(1-M{i}(4)*M{i}(5)), M{i}(2)/(1-M{i}(4)*M{i}(5)), 0;
            0, 0, M{i}(3)];
end

% Reduced stiffness matrix 
Q_bar = cell(1,n);

for i=1:n
    Q_bar{i} = zeros(3,3);
end
for i=1:n
    Q_bar{i} = (T_inv{i}*Q{i}*R*T{i}*(inv(R)));
end


%% Values of z_k and z_k-1
t = zeros(n,1);
for i=1:n
    t(i) = data(i,6);
end
z_km1 = cell(1,n);
z_km1{1}(1,1) = -h/2;               z_km1{1}(1,2) = -h/2 + t(1);

for i=2:n
    z_km1{i}(1,1) = z_km1{i-1}(1,2);
    z_km1{i}(1,2) = z_km1{i}(1,1) + t(i);
    
end

%% ABBD Matrix
% [A] Matrix

A = zeros(3,3);
for k = 1:n
    A = A + Q_bar{k} * (z_km1{k}(1,2) - z_km1{k}(1,1));
end
A(abs(A)<TOL) = 0;

% [B] matrix
B = zeros(3,3);
for k = 1:n
    B = B + 0.5 * Q_bar{k} * ( (z_km1{k}(1,2))^2 - (z_km1{k}(1,1))^2 );
end
B(abs(B)<TOL) = 0;

% [D] matrix
D = zeros(3,3);
for k = 1:n
    D = D + (1/3) * Q_bar{k} * ( (z_km1{k}(1,2))^3 - (z_km1{k}(1,1))^3 );
end
D(abs(D)<TOL) = 0;
%D(abs(D)<TOL)=0;

% ABBD Matrix
ABBD = ([A,B;
        B,D]);

disp('ABBD matrix is: ');
disp(ABBD);
%Inverse of ABBD
ABBD_inv = inv(ABBD);

A_inv = ABBD_inv(1:3,1:3);
B_inv = ABBD_inv(1:3,4:6);
D_inv = ABBD_inv(4:6,4:6);

B_inv(abs(B_inv)<TOL)=0;


%% Effective In-Plane Properties

E_x = 1/(A_inv(1,1)*h);
E_y = 1/(A_inv(2,2)*h);
G_xy = 1/(A_inv(3,3)*h);
v_xy = -A_inv(1,2)/A_inv(1,1);
v_yx = -A_inv(1,2)/A_inv(2,2);


disp("Effective Properties");
disp("E_x ");
disp(E_x);
disp("E_y");
disp(E_y);
disp("G_xy");
disp(G_xy);
disp('v_xy');
disp(v_xy);



%% Loading and subsequent strains
% Mechanical Loading
N_mech = [100e3; 0; 0];           % Force resultants in N/m
M_mech = [0; 0; 0];               % Moment resultants

Load_Mech = [N_mech;M_mech];

% Strain and curvature due to mechanical load only
epsilon_mech = (ABBD_inv)*(Load_Mech);
epsilon_0 = epsilon_mech(1:3);
curvature_0 = epsilon_mech(4:6);

% Strain in individual plies (in global axes)
epsilon_ply = cell(1,n);
z_bar = cell(1,n);
for i=1:n
    epsilon_ply{i} = zeros(3,1);
    z_bar{i} = zeros(1,1);
end

for i=1:n
    z_bar{i} = 0.5*(z_km1{i}(1,2) + z_km1{i}(1,1));
    epsilon_ply{i} = epsilon_0 + z_bar{i}*curvature_0;
end

% Strain of individual ply in material axes
epsilon_material = cell(1,n);
for i=1:n
    epsilon_material{i} = zeros(3,1);
end

for i=1:n
    epsilon_material{i} = (R) * (T{i}) * (inv(R)) * epsilon_ply{i};
end

%%%% Stresses in material axes of each ply
sigma_ply_material = cell(1,n);
for i=1:n
    sigma_ply_material{i} = zeros(3,1);
end

for i=1:n
    sigma_ply_material{i} = Q{i}*epsilon_material{i};
end

%%%% Strength ratio
% Sigma_t, sigma_c, tau
SR = cell(1,n);
for i=1:n
    SR{i} = zeros(3,1);
end

% Declaring sigma_1t, etc
Xt = cell(1,n);
Xc = cell(1,n);
Yt = cell(1,n);
Yc = cell(1,n);
S = cell(1,n);
Strength = cell(1,n);

for k=1:n
    Xt{k} = zeros(3,1);
    Xc{k} = zeros(3,1);
    Yt{k} = zeros(3,1);
    Yc{k} = zeros(3,1);
    S{k}  = zeros(3,1);
    Strength{k} = zeros(1,5);
end

for k=1:n
    Xt{k} = M{k}(12);
    Xc{k} = M{k}(13);
    Yt{k} = M{k}(14);
    Yc{k} = M{k}(15);
    S{k}  = M{k}(16);
    Strength{k} = [Xt{k},Xc{k},Yt{k},Yc{k},S{k}]; 
end


% Finding the Strength ratio
type_load = cell(1,n);
for i=1:n                           % Ply loop
        if (sigma_ply_material{i}(1,1)>0)
            SR{i}(1,1) = sigma_ply_material{i}(1,1)/Xt{i};
            type_load{i} = 1;
        elseif (sigma_ply_material{i}(1,1)<0)
            SR{i}(1,1) = abs(sigma_ply_material{i}(1,1)/Xc{i});
            type_load{i} = 2;
        else
            SR{i}(1,1) = 0;
        end

        if (sigma_ply_material{i}(2,1)>0)
            SR{i}(2,1) = sigma_ply_material{i}(2,1)/Yt{i};
            type_load{i} = 3;
        
        elseif (sigma_ply_material{i}(2,1)<0)
            SR{i}(2,1) = abs(sigma_ply_material{i}(2,1)/Yc{i});
            type_load{i} = 4;
            
        else
            SR{i}(2,1) = 0;
        end

        if (sigma_ply_material{i}(3,1)>0)
            SR{i}(3,1) = sigma_ply_material{i}(3,1)/S{i};
            type_load{i} = 5;
        elseif (sigma_ply_material{i}(3,1)<0)
            SR{i}(3,1) = abs(sigma_ply_material{i}(3,1)/S{i});
            type_load{i} = 5;
        else 
            SR{i}(3,1) = 0;
        end
            
end 


%% Mechanical load at which a ply fail
fail_load = zeros(3,1);

failure_stress_comp = 0;
fail_SR = 0;
failure_ply = 0;

for p=1:n
    for j=1:3
        if (SR{p}(j,1)>=1 && SR{p}(j,1) == max(SR{p}(j,1)))
            failure_ply = p;
            failure_stress_comp = j;
            fail_SR = (SR{p}(j,1));
        end
    end
end
fail_load = N_mech/fail_SR;

%% Thermal properties
% Thermal Inputs
deltaT = 0;                    % Temperature change

% Thermal properties of each ply in material axes
alpha1 = cell(1,n);
alpha2 = cell(1,n);
alpha_material = cell(1,n);
for i=1:n
    alpha1{i} = zeros(1,1);
    alpha2{i} = zeros(1,1);
    alpha_material{i} = zeros(3,1);
end
for i=1:n
    alpha1{i} = data(i,8);
    alpha2{i} = data(i,9);
    alpha_material{i} = [alpha1{i};alpha2{i};0];
end

% Thermal properties of each ply in global axes
alpha_global = cell(1,n);
for i=1:n
    alpha_global{i} = zeros(3,1);
end
for i=1:n
    alpha_global{i} = (R) * (T_inv{i}) * (inv(R)) * alpha_material{i};
end

% Calculating equivalent thermal load (like ABBD)           (Pa-m)
% Thermal resultant forces
N_thermal = zeros(3,1);
M_thermal = zeros(3,1);
for k=1:n
    N_thermal = N_thermal + deltaT*(Q_bar{k})*alpha_global{k}*(z_km1{k}(1,2) - z_km1{k}(1,1));          
    M_thermal = M_thermal + 0.5*deltaT*(Q_bar{k})*alpha_global{k}*((z_km1{k}(1,2))^2 - (z_km1{k}(1,1))^2);
end

% Mid-surface strains for thermal load
F_thermal = [N_thermal;M_thermal];
epsilon_thermal = (ABBD_inv)*F_thermal;

% Strain in individual plies (in global axes)
epsilon_thermal_ply = cell(1,n);
for i=1:n
    epsilon_thermal_ply{i} = zeros(3,1);
end

for i=1:n
    epsilon_thermal_ply{i} = epsilon_thermal(1:3) + z_bar{i}*epsilon_thermal(4:6);
end

% Free thermal strains
epsilon_free_thermal = cell(1,n);
for i=1:n
    epsilon_free_thermal{i} = zeros(3,1);
end
for i=1:n
    epsilon_free_thermal{i} = deltaT*alpha_global{i};
end

% Residual thermal strains in each ply
residual_thermal = cell(1,n);
for i=1:n
    residual_thermal{i} = zeros(3,1);
end
for i=1:n
    residual_thermal{i} = epsilon_thermal_ply{i} - epsilon_free_thermal{i};
end

%%%% Residual stresses in each ply in global axes
sigma_residual_global = cell(1,n);
for i=1:n
    sigma_residual_global{i} = zeros(3,1);
end
for i=1:n
    sigma_residual_global{i} = Q_bar{i}*residual_thermal{i};
end

%%%% Residual Thermal Stresses in material axes of each ply
% Solely due to deltaT
sigma_residual_material = cell(1,n);
for i=1:n
    sigma_residual_material{i} = zeros(3,1);
end

for i=1:n
    sigma_residual_material{i} = T{i}*sigma_residual_global{i};
end


%% Hygroscopic Properties
% Hygroscopic Inputs
deltaC = 0;                    % Moisture change

% Hygroscopic properties of each ply in material axes
beta1 = cell(1,n);
beta2 = cell(1,n);
beta_material = cell(1,n);
for i=1:n
    beta1{i} = zeros(1,1);
    beta2{i} = zeros(1,1);
    beta_material{i} = zeros(3,1);
end
for i=1:n
    beta1{i} = data(i,10);
    beta2{i} = data(i,11);
    beta_material{i} = [beta1{i};beta2{i};0];
end

% Thermal properties of each ply in global axes
beta_global = cell(1,n);
for i=1:n
    beta_global{i} = zeros(3,1);
end
for i=1:n
    beta_global{i} = (R) * (T_inv{i}) * (inv(R)) *beta_material{i};
end

% Calculating equivalent thermal load (like ABBD)           (Pa-m)
% Hygroscopic resultant forces
N_hygro = zeros(3,1);
M_hygro = zeros(3,1);
for k=1:n
    N_hygro = N_hygro + deltaC*(Q_bar{k})*beta_global{k}*(z_km1{k}(1,2) - z_km1{k}(1,1));          
    M_hygro = M_hygro + 0.5*deltaC*(Q_bar{k})*beta_global{k}*((z_km1{k}(1,2))^2 - (z_km1{k}(1,1))^2);
end

% Mid-surface strains for thermal load
F_hygro = [N_hygro;M_hygro];
epsilon_hygro = (ABBD_inv)*F_hygro;

% Strain in individual plies (in global axes)
epsilon_hygro_ply = cell(1,n);
for i=1:n
    epsilon_hygro_ply{i} = zeros(3,1);
end

for i=1:n
    epsilon_hygro_ply{i} = epsilon_hygro(1:3) + z_bar{i}*epsilon_hygro(4:6);
end

% Free hygroscopic strains
epsilon_free_hygro = cell(1,n);
for i=1:n
    epsilon_free_hygro{i} = zeros(3,1);
end
for i=1:n
    epsilon_free_hygro{i} = deltaC*beta_global{i};
end

% Residual thermal strains in each ply
residual_hygro = cell(1,n);
for i=1:n
    residual_hygro{i} = zeros(3,1);
end
for i=1:n
    residual_hygro{i} = epsilon_hygro_ply{i} - epsilon_free_hygro{i};
end

%%%% Residual stresses in each ply in global axes
sigma_residual_hygro_global = cell(1,n);
for i=1:n
    sigma_residual_hygro_global{i} = zeros(3,1);
end
for i=1:n
    sigma_residual_hygro_global{i} = Q_bar{i}*residual_hygro{i};
end

%%%% Residual Hygroscopic Stresses in material axes of each ply
% Solely due to deltaC
sigma_residual_hygro_material = cell(1,n);
for i=1:n
    sigma_residual_hygro_material{i} = zeros(3,1);
end

for i=1:n
    sigma_residual_hygro_material{i} = T{i}*sigma_residual_hygro_global{i};
end

%% Total Load (Mech + Hygro + Thermal)
sigma_total_material = cell(1,n);
for i=1:n
    sigma_total_material{i} = zeros(3,3);
end

for i=1:n
    sigma_total_material{i} = sigma_residual_hygro_material{i} + sigma_residual_material{i} + sigma_ply_material{i};
end


%% Total strains at each ply
epsilon_total_material = cell(1,n);
for i=1:n
    epsilon_total_material{i} = zeros(3,3);
end

for i=1:n
    epsilon_total_material{i} = (inv(Q_bar{i}))*sigma_total_material{i};
end

%% Finding the Strength ratio

SR_Criteria = cell(1,n);
for i=1:n
    SR_Criteria{i} = zeros(3,1);
end

for i=1:n                           % Ply loop
        if (sigma_total_material{i}(1,1)>0)
            SR_Criteria{i}(1,1) = sigma_total_material{i}(1,1)/Xt{i};
        end
        if (sigma_total_material{i}(1,1)<0)
            SR_Criteria{i}(1,1) = abs(sigma_total_material{i}(1,1)/Xc{i});
        end

        if (sigma_total_material{i}(2,1)>0)
            SR_Criteria{i}(2,1) = sigma_total_material{i}(2,1)/Yt{i};
        end
        if (sigma_total_material{i}(2,1)<0)
            SR_Criteria{i}(2,1) = abs(sigma_total_material{i}(2,1)/Yc{i});
        end

        if (sigma_total_material{i}(3,1)>0)
            SR_Criteria{i}(3,1) = sigma_total_material{i}(3,1)/S{i};
        end
        if (sigma_total_material{i}(3,1)<0)
            SR_Criteria{i}(3,1) = abs(sigma_total_material{i}(3,1)/S{i});
        end
            
end 


%% Maximum Stress Criterion
fail_SR = zeros(1,n);
for i=1:n
    sigma1 = sigma_total_material{i}(1);
    sigma2 = sigma_total_material{i}(2);
    tau12  = sigma_total_material{i}(3);

    % sigma1
        if sigma1 >= 0
            fail1 = sigma1 / Xt{i};
        else
            fail1 = abs(sigma1) / Xc{i};
        end

    % sigma2
        if sigma2 >= 0
            fail2 = sigma2 / Yt{i};
        else
            fail2 = abs(sigma2) / Yc{i};
        end

    % shear
        fail3 = abs(tau12) / S{i};

    % Max stress criterion
        if (fail1 >= 1 || fail2 >= 1 || fail3 >= 1)
            fail_SR(i) = 1;
        else
            fail_SR(i) = 0;
        end
end
disp('Max Stress Failure (1 = failed):');
disp(theta);
disp(fail_SR)


%% Tsai-Hill Criterion
fail_TH = zeros(1,n);

for i = 1:n
    
    sigma1 = sigma_total_material{i}(1);
    sigma2 = sigma_total_material{i}(2);
    tau12  = sigma_total_material{i}(3);

    % Select correct strengths
    if sigma1 >= 0
        X = Xt{i};
    else
        X = Xc{i};
    end

    if sigma2 >= 0
        Y = Yt{i};
    else
        Y = Yc{i};
    end

    % Tsai-Hill criterion
    TH = (sigma1/X)^2 ...
       - (sigma1*sigma2)/(X^2) ...
       + (sigma2/Y)^2 ...
       + (tau12/S{i})^2;

    if TH >= 1
        fail_TH(i) = 1;
    end
end

disp('Tsai-Hill Failure (1 = failed):');
disp(theta);
disp(fail_TH);

%% First-Ply_Failure
% Condition for failure 
% sigma_Nx + sigma_residual_thermal + sigma_residual_hygroscopic = sigma_{ply}_max
if(failure_ply == 0 && failure_stress_comp == 0)
    disp('No fail');
else 
    for i=failure_ply
        for j=failure_stress_comp
            sigma_Nx = sigma_ply_material{i}(j);
            sigma_thermal_Nx = sigma_residual_material{i}(j);
            sigma_hygro_Nx = sigma_residual_hygro_material{i}(j);
            sigma_ply_max = Strength{i}(type_load{i});
            sigma_final = sigma_ply_max - sigma_thermal_Nx - sigma_hygro_Nx;
            
            FPF_factor = (sigma_final/sigma_Nx); 
            FPF = Load_Mech/((sigma_Nx/sigma_final));               % MPa
            %sigma_ply_max = sigma_Nx + sigma_thermal_Nx + sigma_hygro_Nx;
        end
    end
    disp('First Ply Failure Load is: ');
    disp(FPF);
end

%% Successive Ply Failure - Complete Degradation
disp('Starting successive ply failure analysis (complete degradation)...')

Qbar_current = Q_bar;   % copy initial stiffness
failed = zeros(1,n);    % track failed plies
iteration = 0;

while true
    iteration = iteration + 1;
    
    % --- Recompute ABD ---
    A = zeros(3,3); B = zeros(3,3); D = zeros(3,3);
    for k=1:n
        if failed(k)==1, continue; end
        A = A + Qbar_current{k}*(z_km1{k}(1,2)-z_km1{k}(1,1));
        B = B + 0.5*Qbar_current{k}*((z_km1{k}(1,2))^2-(z_km1{k}(1,1))^2);
        D = D + (1/3)*Qbar_current{k}*((z_km1{k}(1,2))^3-(z_km1{k}(1,1))^3);
    end
    ABBD = [A,B;B,D];
    ABBD_inv = inv(ABBD);

    % --- Midplane strains ---
    eps_kappa = ABBD_inv*Load_Mech;
    eps0 = eps_kappa(1:3);
    kappa = eps_kappa(4:6);

    % --- Ply stresses ---
    failure_found = false;
    for k=1:n
        if failed(k)==1, continue; end
        z_mid = 0.5*(z_km1{k}(1,2)+z_km1{k}(1,1));
        eps_global = eps0 + z_mid*kappa;
        eps_local = (R*T{k}*inv(R))*eps_global;
        sigma_local = Q{k}*eps_local;

        % --- Max Stress Criterion ---
        fail1 = (sigma_local(1)>=0)*sigma_local(1)/Xt{k} + ...
                (sigma_local(1)<0)*abs(sigma_local(1))/Xc{k};
        fail2 = (sigma_local(2)>=0)*sigma_local(2)/Yt{k} + ...
                (sigma_local(2)<0)*abs(sigma_local(2))/Yc{k};
        fail3 = abs(sigma_local(3))/S{k};

        if (fail1>=1 || fail2>=1 || fail3>=1)
            failure_found = true;
            failed(k)=1;
            Qbar_current{k}=zeros(3,3); % complete degradation
            fprintf('Iteration %d: Ply %d failed (complete degradation)\n',iteration,k);
        end
    end

    if ~failure_found
        disp('No more failures detected.');
        break;
    end
end

%% Successive Ply Failure - Partial Degradation
disp('Starting successive ply failure analysis (partial degradation)...')

Qbar_current = Q_bar;   
failed = zeros(1,n);    
iteration = 0;

while true
    iteration = iteration + 1;
    
    % --- Recompute ABD ---
    A = zeros(3,3); B = zeros(3,3); D = zeros(3,3);
    for k=1:n
        A = A + Qbar_current{k}*(z_km1{k}(1,2)-z_km1{k}(1,1));
        B = B + 0.5*Qbar_current{k}*((z_km1{k}(1,2))^2-(z_km1{k}(1,1))^2);
        D = D + (1/3)*Qbar_current{k}*((z_km1{k}(1,2))^3-(z_km1{k}(1,1))^3);
    end
    ABBD = [A,B;B,D];
    ABBD_inv = inv(ABBD);

    % --- Midplane strains ---
    eps_kappa = ABBD_inv*Load_Mech;
    eps0 = eps_kappa(1:3);
    kappa = eps_kappa(4:6);

    % --- Ply stresses ---
    failure_found = false;
    for k=1:n
        if failed(k)==1, continue; end
        z_mid = 0.5*(z_km1{k}(1,2)+z_km1{k}(1,1));
        eps_global = eps0 + z_mid*kappa;
        eps_local = (R*T{k}*inv(R))*eps_global;
        sigma_local = Q{k}*eps_local;

        % --- Max Stress Criterion ---
        fail1 = (sigma_local(1)>=0)*sigma_local(1)/Xt{k} + ...
                (sigma_local(1)<0)*abs(sigma_local(1))/Xc{k};
        fail2 = (sigma_local(2)>=0)*sigma_local(2)/Yt{k} + ...
                (sigma_local(2)<0)*abs(sigma_local(2))/Yc{k};
        fail3 = abs(sigma_local(3))/S{k};

        if (fail1>=1 || fail2>=1 || fail3>=1)
            failure_found = true;
            failed(k)=1;
            % partial degradation: reduce stiffness terms
            if fail1>=1
                Qbar_current{k}(1,:)=0; Qbar_current{k}(:,1)=0;
            elseif fail2>=1
                Qbar_current{k}(2,:)=0; Qbar_current{k}(:,2)=0;
            elseif fail3>=1
                Qbar_current{k}(3,:)=0; Qbar_current{k}(:,3)=0;
            end
            fprintf('Iteration %d: Ply %d failed (partial degradation)\n',iteration,k);
        end
    end

    if ~failure_found
        disp('No more failures detected.');
        break;
    end
end
%% Carpet Plot for [0/45/-45/90]s Laminate
disp('Generating carpet plot for [0/45/-45/90]s laminate...')

prop0   = 0:0.25:1;   % proportion of 0° plies
prop45  = 0:0.25:1;   % proportion of +45° plies
propM45 = 0:0.25:1;   % proportion of -45° plies

% Strength matrix (3D: prop0 vs prop45 vs propM45)
strength = zeros(length(prop0), length(prop45), length(propM45));

for i = 1:length(prop0)
    for j = 1:length(prop45)
        for k = 1:length(propM45)
            propSum = prop0(i) + prop45(j) + propM45(k);
            prop90 = 1 - propSum;
            if prop90 < 0, continue; end
            
            % Simplified strength model (replace with FPF analysis if desired)
            strength(i,j,k) = prop0(i)*Xt{1} + prop45(j)*S{1} + propM45(k)*S{1} + prop90*Yt{1};
        end
    end
end

% Example visualization: fix -45 proportion and plot surface
fixedM45 = 0.25; % choose a fixed proportion of -45 plies
kIndex = find(abs(propM45 - fixedM45) < 1e-6);

figure;
surf(prop0, prop45, squeeze(strength(:,:,kIndex))')
xlabel('Proportion of 0° plies')
ylabel('Proportion of +45° plies')
zlabel('Tensile Strength')
title(['Carpet Plot for [0/45/-45/90]s Laminate (with -45 proportion = ', num2str(fixedM45), ')'])