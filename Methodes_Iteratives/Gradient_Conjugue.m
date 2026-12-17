function [U, resvec] = Gradient_Conjugue(A, b, X1)
% GRADIENT_CONJUGUE  Resolution de A*x = b par le gradient conjugue (CG).
%   U = Gradient_Conjugue(A,b,X1)
%   [U,resvec] = Gradient_Conjugue(A,b,X1)  -> + historique du residu relatif
%   (A doit etre symetrique definie positive)

tol  = 1;
iter = 0;
r0   = b - A*X1;
d1   = r0;
r1   = r0;
nb   = norm(b);
resvec = [];

while (tol > 1e-10 && iter < 10000)
    Ad1 = A*d1;
    a   = (r1'*r1)/(d1'*Ad1);
    X2  = X1 + a*d1;
    r2  = r1 - a*Ad1;
    B   = (r2'*r2)/(r1'*r1);
    d2  = r2 + B*d1;

    d1   = d2;
    r1   = r2;
    tol  = norm(r2)/norm(r0);
    X1   = X2;
    iter = iter + 1;
    resvec(iter) = norm(b - A*X1)/nb;   %#ok<AGROW>
end

U = X1;
fprintf("Grad conjugue -> iter : %4d | residu : %.2e\n", iter, resvec(end));
end
