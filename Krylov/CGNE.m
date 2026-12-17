function [U, resvec] = CGNE(A, b, X0)
% CGNE   Gradient conjugue sur les equations normales (erreur minimale).
%        Resout A*x = b via  A A' y = b,  x = A'y  (methode de Craig).
%        Convient aux matrices generales (non symetriques / non definies).
%   U = CGNE(A,b,X0)
%   [U,resvec] = CGNE(A,b,X0)  -> + historique du residu relatif ||b-A*x||/||b||

r   = b - A*X0;
p   = A'*r;
tol = 1;
iter = 1;
X1  = X0;
nb  = norm(b);
resvec = norm(r)/nb;

while (tol > 1e-10 && iter < 10000)
    a  = (r'*r)/(p'*p);
    X2 = X1 + a*p;
    r1 = r - a*A*p;
    B  = (r1'*r1)/(r'*r);
    p1 = A'*r1 + B*p;

    tol  = norm(X2 - X1)/norm(X2);
    iter = iter + 1;
    p  = p1;
    r  = r1;
    X1 = X2;
    resvec(iter) = norm(r)/nb;   %#ok<AGROW>
end

fprintf("CGNE          -> iter : %4d | residu : %.2e\n", iter, resvec(end));
U = X1;
end
