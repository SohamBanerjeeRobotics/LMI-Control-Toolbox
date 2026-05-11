%% Writting down the LMI as per Two step method (TSM), to obtain control gain and observer gain to ensure robust stability for 
%% a linear system. This is only applicable for the system expressed as X' = (A + delta A)X + BU and Y = (C + delta C)X.
A = input("Enter system Matrix : "); % User needs to enter the system matrix A.
% delta A is expressed as delta A = M1F1(t)N1, where norm(F1(t)) <= 1.
M1 = input("Enter M1 matrix (uncertainity in A) : "); % User needs to enter the M1 matrix.
N1 = input("Enter N1 matrix (uncertainity in A) : "); % User needs to enter the N1 matrix.

B = input("Enter input Matrix : "); % User needs to enter the input matrix B.

C = input("Enter output Matrix : "); % User needs to enter the output matrix C.
% delta C is expressed as delta C = M2F2(t)N2, where norm(F2(t)) <= 1.
M2 = input("Enter M2 matrix (uncertainity in C) : "); % User needs to enter the M2 matrix.
N2 = input("Enter N2 Matrix (uncertainity in C) : "); % User needs to enter the N2 matrix.

% Doing the similarity transformations.
% Forming the transformation matrix.
[U, V] = qr(B, 0); % QR decomposition of B matrix.

U_full = orth([U, null(U')]); U1 = U_full(:, 1:m); U2 = U_full(:, m+1:end);
T = [V \ U1'; U2']; % Transformation matrix.

A = ((T * A) / T); B = T * B; C = (C / T); M1 = T * M1; N1 = (N1 / T); M2 = M2; N2 = (N2 / T); %#ok<ASGSL>

% Creating variables for the first LMI. Using sedumi sdpsolver and YALMIP sdp parser.
Z = sdpvar(size(A,2), size(A,2)); K_bar = sdpvar(size(B,2), size(A,2));
epsilon = sdpvar(1,1);

% writing the first LMI.
LMI1 = [epsilon >= 10 ^ (-6), Z >= (10 ^ (-6)) * eye(size(A,2))];
LMI1 = [LMI1, [((Z * A') + (A * Z) - (K_bar' * B') - (B * K_bar) + (epsilon * (M1 * M1'))), Z * N1'; 
    N1 * Z, (-epsilon) * eye(size(A,2))] <= (-1) * (10 ^ (-6)) * eye(2 * size(A,2))];
optimize(LMI1);

Z_feasible = value(Z); rho_feasible = inv(Z_feasible);
S_bar = rho_feasible(1,1) \ rho_feasible(1,2);


% Creating variable for the second LMI. usingh sedumi solver and YALMIP sdp Parser
P11 = sdpvar(size(B,2), size(B,2)); P22 = sdpvar((size(A,2) - size(B,2)), (size(A,2) - size(B,2)));
R = sdpvar(size(A,2), size(A,2)); K_cap = sdpvar(size(B,2), size(A,2)); L_cap = sdpvar(size(A,2), size(C,1)); 
epsilon_1 = sdpvar(1,1); epsilon_2 = sdpvar(1,1); epsilon_3 = sdpvar(1,1);

% creating all possible choices of alpha diagonal matrix.
Tune = -0.8 : 0.2 : 0.8; alpha_Values = Tune ./ (1 - (Tune .^ 2)); 
grids = cell(1, size(B,2)); [grids{:}] = ndgrid(alpha_Values);
Possible_combinations = cell2mat(cellfun(@(x) x(:), grids, 'UniformOutput', false));

LMI2 = zeros((9 ^ size(B,2)),1); counter = 1;
for i = 1 : 1 : (9 ^ size(B,2)) % Total 9^m points.
    
    alpha_Matrix = diag(Possible_combinations(i, :)); % get the value for alpha.
    S = alpha_Matrix * S_bar;

    % writing the second LMI.
    LMI2(counter, 1) = [epsilon_1 >= 10 ^ (-6), epsilon_2 >= 10 ^ (-6), epsilon_3 >= 10 ^ (-6), R >= (10 ^ (-6)) * eye(size(A,2))];
    LMI2(counter, 1) = [LMI2(counter, 1), P11 >= (10 ^ (-6)) * eye(size(B,2)), [P11, P11 * S; S' * P11, P22] >= (10 ^ (-6)) * eye(size(A,2))];

    Gamma11 = (A' * [P11, P11 * S; S' * P11, P22]) + ([P11, P11 * S; S' * P11, P22] * A) - ([K_cap', K_cap' * S]) - ([K_cap; S' * K_cap]) ...
        + ((epsilon_1 + epsilon_2) * (N1' * N1)) + (epsilon_3 * (N2' * N2));
    Gamma22 = (A' * R) + (R * A) - (L_cap * C) - (C' * L_cap');
    LMI2(counter, 1) = [LMI2(counter, 1), [Gamma11, [K_cap; S' * K_cap], [P11, P11 * S; S' * P11, P22] * M1, zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
        [K_cap', K_cap' * S], Gamma22, zeros(size(A,2), size(A,2)), R * M1, L_cap * M2;
        M1' * [P11, P11 * S; S' * P11, P22], zeros(size(A,2), size(A,2)), (-epsilon_1) * eye(size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
        zeros(size(A,2), size(A,2)), M1' * R,  zeros(size(A,2), size(A,2)), (-epsilon_2) * eye(size(A,2)), zeros(size(A,2), size(A,2));
        zeros(size(A,2), size(A,2)), M2' * L_cap', zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (-epsilon_3) * eye(size(A,2))] <= (-1) * (10 ^ (-6)) * eye(5 * size(A,2))];
    counter = counter + 1;
end
Final_LMI2 = LMI2';
optimize(Final_LMI2);

P11_feasible = value(P11); K_cap_feasible = value(K_cap);
K_feasible = P11_feasible \ K_cap_feasible;

R_feasible = value(R); L_cap_feasible = value(L_cap);
L_feasible = R_feasible \ L_cap_feasible;