function [U, resvec] = Gradient_Pas_Opt(A, b, X1)
% GRADIENT_PAS_OPT  Resolution de A*x = b par gradient a pas optimal.
%   U = Gradient_Pas_Opt(A,b,X1)
%   [U,resvec] = Gradient_Pas_Opt(A,b,X1)  -> + historique du residu relatif
%   (A doit etre symetrique definie positive)

r0   = b - A*X1;
tol  = 1;
iter = 0;
nb   = norm(b);
resvec = [];

while (tol > 1e-10 && iter < 10000)
    r  = b - A*X1;
    a  = (r'*r)/((A*r)'*r);     % pas qui minimise la fonctionnelle dans la direction r
    X2 = X1 + a*r;

    tol  = norm(r)/norm(r0);
    X1   = X2;
    iter = iter + 1;
    resvec(iter) = norm(b - A*X1)/nb;   %#ok<AGROW>
end

U = X1;
fprintf("Grad pas opt  -> iter : %4d | residu : %.2e\n", iter, resvec(end));
end
