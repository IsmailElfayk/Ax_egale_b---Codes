% MAIN  Demonstration de l'algorithme d'Arnoldi (base de Krylov).
clear; clc;

A  = [4 1; 2 3];
v1 = [1; 0];
m  = 2;

[V, H] = arnoldi(A, v1, m);

disp('Base orthonormee V :');
disp(V);

disp('Matrice de Hessenberg H :');
disp(H);

% Verification : V(:,1:m)'*A*V(:,1:m) doit coincider avec H(1:m,1:m)
disp('Verification V''*A*V :');
disp(V(:,1:m)' * A * V(:,1:m));
