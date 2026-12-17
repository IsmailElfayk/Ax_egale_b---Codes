function [U, resvec] = Gradient_Conjugue_Precond(A, b, M, X1)
% GRADIENT_CONJUGUE_PRECOND  Gradient conjugue preconditionne (PCG).
%   U = Gradient_Conjugue_Precond(A,b,M,X1)
%   [U,resvec] = ...                         -> + historique du residu relatif
%   M : preconditionneur (approximation de A, facile a inverser)
%   (A doit etre symetrique definie positive)

tol  = 1;
iter = 0;
r0   = b - A*X1;
z    = M\r0;          % resolution M*z = r0 (plus stable que inv(M)*r0)
d1   = z;
r1   = r0;
nb   = norm(b);
resvec = [];

while (tol > 1e-10 && iter < 10000)
    Ad1 = A*d1;
    a   = (r1'*z)/(d1'*Ad1);
    X2  = X1 + a*d1;
    r2  = r1 - a*Ad1;
    z1  = M\r2;
    B   = (z1'*r2)/(z'*r1);
    d2  = z1 + B*d1;

    d1   = d2;
    z    = z1;
    r1   = r2;
    tol  = norm(r2)/norm(r0);
    X1   = X2;
    iter = iter + 1;
    resvec(iter) = norm(b - A*X1)/nb;   %#ok<AGROW>
end

U = X1;
fprintf("PCG           -> iter : %4d | residu : %.2e\n", iter, resvec(end));
end
