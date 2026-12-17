% =========================================================================
%  analyse_erreurs.m
%  Analyse de la convergence (erreurs) des methodes de resolution de A*x = b.
%
%  Pour chaque methode on recupere l'historique du residu relatif
%        res(k) = || b - A*x_k || / || b ||
%  et on trace les courbes de convergence en echelle semi-logarithmique.
%
%  Compatible MATLAB et GNU Octave.
% =========================================================================

clear; close all; clc;

% --- Acces aux dossiers des methodes ------------------------------------
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'Methodes_Iteratives'));
addpath(fullfile(here, 'Krylov'));

% =========================================================================
%  1) Systeme test : A symetrique definie positive (Laplacien 1D)
% =========================================================================
n = 30;
A = 2*eye(n) - diag(ones(n-1,1),1) - diag(ones(n-1,1),-1);  % tridiag(-1,2,-1)

x_exact = ones(n,1);        % solution de reference
b       = A*x_exact;        % second membre
x0      = zeros(n,1);       % iteree initiale

fprintf('Systeme test : Laplacien 1D, n = %d\n', n);
fprintf('Conditionnement cond(A) = %.2e\n\n', cond(A));

% =========================================================================
%  2) Execution des methodes + collecte des historiques de residu
% =========================================================================
hist = {};   % { nom, resvec, style }

[~, r] = Jacobi_Meth(A, b, x0);                  hist(end+1,:) = {'Jacobi',           r, '-'};
[~, r] = Gauss_Siedel_Meth(A, b, x0);            hist(end+1,:) = {'Gauss-Seidel',     r, '-'};
[~, r] = Gauss_Siedel_Recto_Meth(A, b, x0);      hist(end+1,:) = {'GS retrograde',    r, '--'};
[~, r] = Relaxation_Meth(A, b, x0, 1.5);         hist(end+1,:) = {'SOR (w=1.5)',      r, '-'};
[~, r] = Gradient_Pas_Fix(A, b, x0);             hist(end+1,:) = {'Gradient pas fixe',r, '-'};
[~, r] = Gradient_Pas_Opt(A, b, x0);             hist(end+1,:) = {'Gradient pas opt', r, '-'};
[~, r] = Gradient_Conjugue(A, b, x0);            hist(end+1,:) = {'Gradient conjugue',r, '-'};

M = diag(diag(A));                               % preconditionneur de Jacobi
[~, r] = Gradient_Conjugue_Precond(A, b, M, x0); hist(end+1,:) = {'CG preconditionne',r, '-'};

% =========================================================================
%  3) Graphe de convergence : methodes iteratives classiques + gradient
% =========================================================================
figure('Name','Convergence des methodes','Position',[100 100 900 600]);
hold on; grid on;
colors = lines(size(hist,1));
for k = 1:size(hist,1)
    rv = hist{k,2};
    semilogy(1:numel(rv), rv, hist{k,3}, 'LineWidth', 1.8, 'Color', colors(k,:));
end
set(gca,'YScale','log');
set(gca,'XScale','log');   % echelle log en x : lisible malgre des nombres d'iterations tres differents
xlabel('Iteration k (echelle log)');
ylabel('Residu relatif  || b - A x_k || / || b ||');
title(sprintf('Convergence des methodes de resolution de A x = b  (n = %d)', n));
legend(hist(:,1), 'Location','northeast');
hold off;
saveas(gcf, fullfile(here, 'convergence_methodes.png'));

% =========================================================================
%  4) Graphe dedie aux methodes de Krylov (equations normales) : CGNR / CGNE
%     (traitees separement car applicables aux matrices generales)
% =========================================================================
[~, rCGNR] = CGNR(A, b, x0);
[~, rCGNE] = CGNE(A, b, x0);

figure('Name','Methodes de Krylov','Position',[150 150 900 600]);
semilogy(1:numel(rCGNR), rCGNR, '-o', 'LineWidth',1.8, 'MarkerSize',4); hold on;
semilogy(1:numel(rCGNE), rCGNE, '-s', 'LineWidth',1.8, 'MarkerSize',4);
grid on;
xlabel('Iteration k');
ylabel('Residu relatif  || b - A x_k || / || b ||');
title('Methodes de Krylov (equations normales)');
legend({'CGNR','CGNE'}, 'Location','northeast');
hold off;
saveas(gcf, fullfile(here, 'convergence_krylov.png'));

% =========================================================================
%  5) Tableau recapitulatif
% =========================================================================
fprintf('\n--- Recapitulatif ---\n');
fprintf('%-22s %8s %14s\n','Methode','#iter','residu final');
for k = 1:size(hist,1)
    rv = hist{k,2};
    fprintf('%-22s %8d %14.2e\n', hist{k,1}, numel(rv), rv(end));
end
fprintf('%-22s %8d %14.2e\n','CGNR', numel(rCGNR), rCGNR(end));
fprintf('%-22s %8d %14.2e\n','CGNE', numel(rCGNE), rCGNE(end));

fprintf('\nFigures enregistrees : convergence_methodes.png, convergence_krylov.png\n');
