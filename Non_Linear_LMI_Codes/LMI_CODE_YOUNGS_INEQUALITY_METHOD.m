%% Writting down the LMI as per Young's inequality based method, to obtain control gain and observer gain to ensure robust stability for a non-linear system. 
%% This is only applicable for the system expressed as X' = (A + delta A)X + BU + phi(X, U) + D*Omega and Y = (C + delta C)X + psi(X,U) + E*Omega
A = input("Enter system Matrix : "); % User needs to enter the system matrix A.
% delta A is expressed as delta A = M1F1(t)N1, where norm(F1(t)) <= 1.
M1 = input("Enter M1 matrix (uncertainity in A) : "); % User needs to enter the M1 matrix.
N1 = input("Enter N1 matrix (uncertainity in A) : "); % User needs to enter the N1 matrix.

B = input("Enter input Matrix : "); % User needs to enter the input matrix B.

D = input("Enter state disturbance matrix : "); % User needs to input the state disturbance matrix.

C = input("Enter output Matrix : "); % User needs to enter the output matrix C.
% delta C is expressed as delta C = M2F2(t)N2, where norm(F2(t)) <= 1.
M2 = input("Enter M2 matrix (uncertainity in C) : "); % User needs to enter the M2 matrix.
N2 = input("Enter N2 Matrix (uncertainity in C) : "); % User needs to enter the N2 matrix.

E = input("Enter output disturbance matrix : "); % User needs to input the output disturbance matrix.

Gamma_phi = input("Enter the min. and max. value of phi_ij : "); % User needs to input the values in [*, *] format.
Gamma_psi = input("Enter the min. and max. value of psi_ij : "); % User needs to input the values in [*, *] format.

% The effect of disturbance on a specific performance criteria given as
% Z(t) = Hx(t)is considered to be attenuated in the H-infinity sense.
H = input("Enter H matrix : "); % User needs to input the H matrix.
epsilon_2 = input("Enter epsilon 2 : "); % User needs to input epsilon_2 > 0.
epsilon_3 = input("Enter epsilon 3 : "); % User needs to input epsilon_3 > 0.
epsilon_4 = input("Enter epsilon 4 : "); % User needs to input epsilon_4 > 0.

% Creating all possible combinations of Lambda, Gamma, Epsilon.
grids_LG = cell(1, (size(A,1) * size(A,2))); [grids{:}] = ndgrid(Gamma_phi);
Possible_combinations_LG = cell2mat(cellfun(@(x) x(:), grids_LG, 'UniformOutput', false));

grids_E = cell(1, (size(C,1) * size(C,2))); [grids{:}] = ndgrid(Gamma_psi);
Possible_combinations_E = cell2mat(cellfun(@(x) x(:), grids_E, 'UniformOutput', false));

Possible_combinations = zeros(((2 ^ (size(A,1) * size(A,2))) * (2 ^ (size(C,1) * size(C,2)))), ((size(A,1) * size(A,2)) + (size(C,1) * size(C,2))));
counter = 1;
for i = 1 : 1 : size(Possible_combinations_LG, 1)
    for j = 1 : 1 : size(Possible_combinations_E, 1)
        Possible_combinations(counter, 1 : 1 : (size(A,1) * size(A,2))) = Possible_combinations_LG(i, :);
        Possible_combinations(counter, (size(A,1) * size(A,2)) + 1 : 1 : ((size(A,1) * size(A,2)) + (size(C,1) * size(C,2)))) = Possible_combinations_E(j, :);
        counter = counter + 1;
    end
end

% creating variables for the LMI condition
Z = sdpvar(size(A,2), size(A,2)); R = sdpvar(size(A,2), size(A,2));
K_cap = sdpvar(size(B,2), size(A,2)); L_cap = sdpvar(size(A,2), size(C,1));
epsilon_1 = sdpvar(1,1); delta = sdpvar(1,1);

% Writing the LMI condition. Using sedumi solver and YALMIP sdpparser
LMI = zeros(((2 ^ (size(A,1) * size(A,2))) * (2 ^ (size(C,1) * size(C,2)))), 1);
for k = 1 : 1 : size(LMI, 1)
    LMI(k,1) = [epsilon_1 >= (10 ^ (-6)), delta >= (10 ^ (-6))];
    LMI(k,1) = [LMI(k,1), Z >= (10 ^ (-6)) * eye(size(A,2)), R >= (10 ^ (-6)) * eye(size(A,2))];

    Lambda = reshape(Possible_combinations(k, 1 : (size(A,1) * size(A,2))), size(A,1), size(A,2));
    Gamma = reshape(Possible_combinations(k, 1 : (size(A,1) * size(A,2))), size(A,1), size(A,2));
    E = reshape(Possible_combinations(k, ((size(A,1) * size(A,2)) + 1) : ((size(A,1) * size(A,2)) + (size(C,1) * size(C,2)))), size(C,1), size(C,2));

    A_Lambda = A + Lambda; A_Gamma = A + Gamma; C_E = C + E;
    K_11_11 = (A_Lambda * Z) - (B * K_cap) + (Z * A_Lambda') - (K_cap' * B') + (epsilon_1 * (M1 * M1'));
    K_11_33 = (R * A_Gamma) - (L_cap * C_E) + (A_Gamma' * R) - (C_E' * L_cap');
    K11 = [K_11_11, (Z * H'), zeros(size(A,2), size(A,2)); (H * Z), (-eye(size(A,2))), zeros(size(A,2), size(A,2));
        zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), K_11_33];
    K12 = [(B * K_cap), zeros(size(A,2), size(A,2)), (Z * N1'), zeros(size(A,2), size(A,2)), (Z * N1'), zeros(size(A,2), size(A,2)), (Z * N2'), D;
        zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
        zeros(size(A,2), size(A,2)), eye(size(A,2)), zeros(size(A,2), size(A,2)), (R * M1), zeros(size(A,2), size(A,2)), (L_cap * M2), zeros(size(A,2), size(A,2)), (R * D) - (L_cap * E)];
    
    K21 = [(K_cap' * B'), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)); zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), eye(size(A,2)); (N1 * Z), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
        zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (M1' * R); (N1 * Z), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)); zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (M2' * L_cap');
        (N2 * Z), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)); D', zeros(size(A,2), size(A,2)), (D' * R) - (E' * L_cap')];

    K22 = (-1) * [(1/epsilon_4) * Z, zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), (epsilon_4 * Z), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (epsilon_1 * eye(size(A,2))), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (epsilon_2 * eye(size(A,2))), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), ((1 / epsilon_2) * eye(size(A,2))), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (epsilon_3 * eye(size(A,2))), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), ((1 / epsilon_3) * eye(size(A,2))), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), delta * eye(size(A,2))]; 

    LMI(k,1) = [LMI(k,1), [K11, K12; K21, K22] <= (-1) * (10 ^ (-6)) * eye(11 * size(A,2))];
end
Final_LMI = LMI';
optimize(Final_LMI, delta);

K_cap_feasible = value(K_cap); Z_feasible = value(Z);
K_feasible = K_cap_feasible / Z_feasible;

R_feasible = value(R); L_cap_feasible = value(L_cap);
L_feasible = R_feasible \ L_cap_feasible;

Optimal_dist_attenuation_Level = (delta ^ 0.5);