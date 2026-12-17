function [U, resvec] = Gauss_Siedel_Recto_Meth(A, b, X1)
% GAUSS_SIEDEL_RECTO_METH  Gauss-Seidel balayage arriere (retrograde).
%   U = Gauss_Siedel_Recto_Meth(A,b,X1)
%   [U,resvec] = Gauss_Siedel_Recto_Meth(A,b,X1)  -> + historique residu relatif

n   = length(b);
X2  = zeros(n, 1);
tol = 1;
iter = 0;
nb  = norm(b);
resvec = [];

while (tol > 1e-8 && iter < 1000)
    for i = 1:n
        X2(i) = b(i);
        for j = 1:i-1
            X2(i) = X2(i) - A(i,j)*X2(j);
        end
        for j = i+1:n
            X2(i) = X2(i) - A(i,j)*X1(j);
        end
        X2(i) = X2(i)/A(i,i);
    end

    tol  = norm(X2 - X1);
    X1   = X2;
    iter = iter + 1;
    resvec(iter) = norm(b - A*X2)/nb;   %#ok<AGROW>
end

U = X2;
fprintf("GS retrograde -> iter : %4d | residu : %.2e\n", iter, resvec(end));
end
