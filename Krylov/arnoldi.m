function [V, H] = arnoldi(A, v1, m)
% ARNOLDI   Construction d'une base orthonormee du sous-espace de Krylov
%           K_m(A, v1) = vect{v1, A*v1, ..., A^(m-1)*v1}.
% Entrees :
%   A  : matrice carree (n x n)
%   v1 : vecteur initial (n x 1), non nul
%   m  : dimension du sous-espace de Krylov
% Sorties :
%   V  : matrice (n x (m+1)) des vecteurs orthonormes
%   H  : matrice de Hessenberg superieure ((m+1) x m), V'*A*V = H

n = length(v1);
V = zeros(n, m+1);
H = zeros(m+1, m);

V(:,1) = v1 / norm(v1);

for j = 1:m
    w = A * V(:,j);

    % Orthonormalisation de Gram-Schmidt
    for i = 1:j
        H(i,j) = V(:,i)' * w;
        w = w - H(i,j) * V(:,i);
    end

    H(j+1,j) = norm(w);

    if H(j+1,j) < 1e-12
        fprintf('Sous-espace de Krylov sature a j = %d\n', j);
        V = V(:, 1:j);
        H = H(1:j, 1:j);
        return
    end

    V(:,j+1) = w / H(j+1,j);
end
end
