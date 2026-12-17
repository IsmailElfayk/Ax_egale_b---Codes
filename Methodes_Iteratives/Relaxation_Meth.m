function [U, resvec] = Relaxation_Meth(A, b, X1, w)
% RELAXATION_METH  Resolution de A*x = b par sur-relaxation (SOR), facteur w.
%   U = Relaxation_Meth(A,b,X1,w)
%   [U,resvec] = Relaxation_Meth(A,b,X1,w)  -> + historique du residu relatif
%   0 < w < 2  (w = 1 redonne Gauss-Seidel)

n   = length(b);
X2  = zeros(n, 1);
tol = 1;
iter = 0;
nb  = norm(b);
resvec = [];

while (tol > 1e-6 && iter < 1000)
    for i = 1:n
        s = b(i);
        for j = 1:i-1
            s = s - A(i,j)*X2(j);
        end
        for j = i+1:n
            s = s - A(i,j)*X1(j);
        end
        X2(i) = (1-w)*X1(i) + w*s/A(i,i);
    end

    tol  = norm(X2 - X1);
    X1   = X2;
    iter = iter + 1;
    resvec(iter) = norm(b - A*X2)/nb;   %#ok<AGROW>
end

U = X2;
fprintf("SOR (w=%.2f)   -> iter : %4d | residu : %.2e\n", w, iter, resvec(end));
end
