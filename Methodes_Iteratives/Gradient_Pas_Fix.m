function [U, resvec] = Gradient_Pas_Fix(A, b, X1, a)
% GRADIENT_PAS_FIX  Resolution de A*x = b par gradient a pas fixe.
%   U = Gradient_Pas_Fix(A,b,X1)      -> pas optimal a = 2/(lambda_min+lambda_max)
%   U = Gradient_Pas_Fix(A,b,X1,a)    -> pas fixe impose
%   [U,resvec] = ...                  -> + historique du residu relatif

if nargin == 3
    x = eig(A);
    a = 2/(x(1) + x(end));     % pas assurant la convergence (A symetrique definie positive)
end

tol  = 1;
iter = 0;
nb   = norm(b);
resvec = [];

while (tol > 1e-10 && iter < 10000)
    d  = b - A*X1;             % residu = -gradient
    X2 = X1 + a*d;
    tol  = norm(X2 - X1)/norm(X2);
    X1   = X2;
    iter = iter + 1;
    resvec(iter) = norm(b - A*X1)/nb;   %#ok<AGROW>
end

U = X1;
fprintf("Grad pas fixe -> iter : %4d | residu : %.2e\n", iter, resvec(end));
end
