function [x, k, resvec] = sor_method(A, b, omega, x0, tol, max_iter)
% SOR_METHOD  Resolution de A*x = b par la methode SOR (version parametree).
%   A        : matrice carree (n x n)
%   b        : second membre (n x 1)
%   omega    : parametre de relaxation (0 < omega < 2)
%   x0       : iteree initiale (n x 1)
%   tol      : tolerance sur le residu relatif
%   max_iter : nombre maximal d'iterations
% Sorties :
%   x        : solution approchee
%   k        : nombre d'iterations effectuees
%   resvec   : historique du residu relatif ||b-A*x||/||b|| (pour l'analyse)

n  = length(b);
x  = x0;
k  = 0;
nb = norm(b);
resvec = [];

while k < max_iter
    x_old = x;
    for i = 1:n
        sigma1 = A(i,1:i-1)   * x(1:i-1);       % partie deja mise a jour
        sigma2 = A(i,i+1:n)   * x_old(i+1:n);   % partie pas encore mise a jour
        x(i) = (1 - omega)*x_old(i) + (omega/A(i,i))*(b(i) - sigma1 - sigma2);
    end

    k = k + 1;
    r = b - A*x;
    resvec(k) = norm(r)/nb;   %#ok<AGROW>
    if resvec(k) < tol
        break;
    end
end
end
