%% Writting down the LMI as per Modified Young's inequality based approach, to obtain control gain and observer gain to ensure robust stability for 
%% a linear system. This is only applicable for the system expressed as X' = (A + delta A)X + BU and Y = (C + delta C)X.
A = input("Enter system Matrix : "); % User needs to enter the system matrix A.
% delta A is expressed as delta A = M1F1(t)N1, where norm(F1(t)) <= alpha_1.
M1 = input("Enter M1 matrix (uncertainity in A) : "); % User needs to enter the M1 matrix.
N1 = input("Enter N1 matrix (uncertainity in A) : "); % User needs to enter the N1 matrix.

B = input("Enter input Matrix : "); % User needs to enter the input matrix B.

C = input("Enter output Matrix : "); % User needs to enter the output matrix C.
% delta C is expressed as delta C = M2F2(t)N2, where norm(F2(t)) <= alpha_2.
M2 = input("Enter M2 matrix (uncertainity in C) : "); % User needs to enter the M2 matrix.
N2 = input("Enter N2 Matrix (uncertainity in C) : "); % User needs to enter the N2 matrix.

% In this approach to make the problem LMI epsilon 4 needs to be fixed priori.
epsilon_4 = input("Enter epsilon 4 : "); % user needs to input a positive value.

% creating variables for the LMI. Using Sedumi solver and Yalmip SDP parser.
K_cap = sdpvar(size(A,2), size(B,2)); L_cap = sdpvar(size(C,1), size(A,2));
Z = sdpvar(size(A,2), size(A,2)); R = sdpvar(size(A,2), size(A,2));
epsilon_1 = sdpvar(1,1); epsilon_2 = sdpvar(1,1); epsilon_3 = sdpvar(1,1);
gamma_1 = sdpvar(1,1); gamma_2 = sdpvar(1,1);

% since sedumi can't handle strict LMIs, a small value 10 ^ (-6) is used.
LMI = [epsilon_1 >= (10 ^ (-6)), epsilon_2 >= (10 ^ (-6)), epsilon_3 >= (10 ^ (-6)), gamma_1 >= (10 ^ (-6)), gamma_2 >= (10 ^ (-6))];

LMI = [LMI, Z >= (10 ^ (-6)) * eye(size(A,2)), R >= (10 ^ (-6)) * eye(size(A,2))];

H11 = [((Z * A') - (K_cap * B') + (A * Z) - (B * K_cap')), zeros(size(A,2), size(A,2)); 
    zeros(size(A,2), size(A,2)), ((A' * R) - (C' * L_cap) + (R * A) - (L_cap' * C))];

H12 = [(B * K_cap'), zeros(size(A,2), size(A,2)), M1, zeros(size(A,2), size(A,2)), (Z * N1'), zeros(size(A,2), size(A,2)), (Z * N2'); 
    zeros(size(A,2), size(A,2)), eye(size(A,2)), zeros(size(A,2), size(A,2)), (R * M1), zeros(size(A,2), size(A,2)), (L_cap' * M2), zeros(size(A,2), size(A,2))];

H21 = [(K_cap * B'), zeros(size(A,2), size(A,2)); zeros(size(A,2), size(A,2)), eye(size(A,2)); (N1 * Z), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), (M1' * R); (N1 * Z), zeros(size(A,2), size(A,2)); zeros(size(A,2), size(A,2)), (M2' * L_cap); 
    (N2 * Z), zeros(size(A,2), size(A,2))];  

H22 = (-1) * [(1/epsilon_4) * Z, zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), (epsilon_4 * Z), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (epsilon_1 * eye(size(A,2))), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (epsilon_2 * eye(size(A,2))), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (gamma_1 * eye(size(A,2))), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (epsilon_3 * eye(size(A,2))), zeros(size(A,2), size(A,2));
    zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (gamma_2 * eye(size(A,2)))]; 
LMI = [LMI, [H11, H12; H21, H22] <= (-1) * (10 ^ (-6)) * eye(9 * size(A,2))];
optimize(LMI, ((gamma_1 + gamma_2) + (epsilon_1 + epsilon_2 + epsilon_3)));

K_cap_feasible = value(K_cap); Z_feasible = value(Z); 
K_feasible = K_cap_feasible' / Z_feasible;

L_cap_feasible = value(L_cap); R_feasible = value(R);
L_feasible = R_feasible \ L_cap_feasible';

Max_alpha_1 = 1 / sqrt(gamma_1 * (epsilon_1 + epsilon_2)); Max_alpha_2 = 1 / sqrt(gamma_2 * epsilon_3);