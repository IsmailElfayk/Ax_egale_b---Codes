function [U, resvec] = CGNR(A, b, X0)
% CGNR   Gradient conjugue sur les equations normales (residu minimal).
%        Resout A*x = b en appliquant le CG a  A'A x = A'b.
%        Convient aux matrices generales (non symetriques / non definies).
%   U = CGNR(A,b,X0)
%   [U,resvec] = CGNR(A,b,X0)  -> + historique du residu relatif ||b-A*x||/||b||

r   = b - A*X0;
z   = A'*r;
p   = z;
tol = 1;
iter = 1;
X1  = X0;
nb  = norm(b);
resvec = norm(r)/nb;

while (tol > 1e-10 && iter < 10000)
    w  = A*p;
    a  = (z'*z)/(w'*w);
    X2 = X1 + a*p;
    r1 = r - a*w;
    z1 = A'*r1;
    B  = (z1'*z1)/(z'*z);
    p1 = z1 + B*p;

    tol  = norm(X2 - X1)/norm(X2);
    iter = iter + 1;
    p  = p1;
    z  = z1;
    r  = r1;
    X1 = X2;
    resvec(iter) = norm(r)/nb;   %#ok<AGROW>
end

fprintf("CGNR          -> iter : %4d | residu : %.2e\n", iter, resvec(end));
U = X1;
end
