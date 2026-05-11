%% Writting down the LMI as per Modified Lien's method, to obtain control gain and observer gain to ensure robust stability for 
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

% creating variables for the LMI. Using Sedumi solver and Yalmip SDP parser.
K_cap = sdpvar(size(B,2), size(A,2)); P = sdpvar(size(A,2), size(A,2)); 
L_cap = sdpvar(size(A,2), size(C,1)); R = sdpvar(size(A,2), size(A,2));
P_cap = sdpvar(size(B,2), size(B,2)); epsilon_1 = sdpvar(1,1);
epsilon_2 = sdpvar(1,1); epsilon_3 = sdpvar(1,1);

% since sedumi can't handle strict LMIs, a small value 10 ^ (-6) is used. 
LMI = [R >= (10 ^ (-6)) * eye(size(A,2)), P >= (10 ^ (-6)) * eye(size(A,2))];
LMI = [LMI, epsilon_1 >= (10 ^ (-6)), epsilon_2 >= (10 ^ (-6)), epsilon_3 >= (10 ^ (-6))];

Y11 = (A' * P) + (P * A) - (K_cap' * B') - (B * K_cap) + ((epsilon_1 + epsilon_2) * (N1' * N1)) + (epsilon_3 * (N2' * N2));
Y22 = (A' * R) + (R * A) - (L_cap * C) - (C' * L_cap');
LMI = [LMI, [Y11, (B * K_cap), (P * M1), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)); (K_cap' * B'), Y22, zeros(size(A,2), size(A,2)), (R * M1), (L_cap * M2); 
    (M1' * P), zeros(size(A,2), size(A,2)), (-epsilon_1) * eye(size(A,2)), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)); 
    zeros(size(A,2), size(A,2)), (M1' * R), zeros(size(A,2), size(A,2)), (-epsilon_2) * eye(size(A,2)), zeros(size(A,2), size(A,2)); 
    zeros(size(A,2), size(A,2)), (M2' * L_cap'), zeros(size(A,2), size(A,2)), zeros(size(A,2), size(A,2)), (-epsilon_3) * eye(size(A,2))] <= (-1) * (10 ^ (-6)) * eye(5 * size(A,2))];
LMI = [LMI, (P * B) == B * P_cap];
optimize(LMI);

K_cap_feasible = value(K_cap); P_cap_feasible = value(P_cap);
K_feasible = P_cap_feasible \ K_cap_feasible;
R_feasible = value(R); L_cap_feasible = value(L_cap);
L_feasible = R_feasible \ L_cap_feasible;