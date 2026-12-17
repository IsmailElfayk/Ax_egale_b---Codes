function [U, resvec] = Jacobi_Meth(A, b, X1)
% JACOBI_METH  Resolution de A*x = b par la methode de Jacobi.
%   U = Jacobi_Meth(A,b,X1)            -> solution approchee
%   [U,resvec] = Jacobi_Meth(A,b,X1)   -> + historique du residu relatif
%
%   resvec(k) = ||b - A*x_k|| / ||b||  a l'iteration k (pour l'analyse d'erreur)

n   = length(b);
X2  = zeros(n, 1);
tol = 1;
iter = 0;
nb  = norm(b);
resvec = [];

while (tol > 1e-5 && iter < 1000)
    for i = 1:n
        X2(i) = b(i);
        for j = 1:n
            if j ~= i
                X2(i) = X2(i) - A(i,j)*X1(j);
            end
        end
        X2(i) = X2(i)/A(i,i);
    end

    tol  = norm(X2 - X1);
    X1   = X2;
    iter = iter + 1;
    resvec(iter) = norm(b - A*X2)/nb;   %#ok<AGROW>
end

U = X2;
fprintf("Jacobi        -> iter : %4d | residu : %.2e\n", iter, resvec(end));
end
