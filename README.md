# TP Calcul Numérique — Résolution de A·x = b

Projet réorganisé : **uniquement les méthodes de résolution de systèmes linéaires**.
Les fichiers liés aux **matrices creuses** (COO, CRS, CSC et les produits `ProduitCoo`,
`ProduitCRS`, `ProduitCRC`) ont été **retirés**.

## Structure

```
TP_Ax_egale_b/
├── Methodes_Iteratives/        méthodes itératives classiques et de gradient
│   ├── Jacobi_Meth.m
│   ├── Gauss_Siedel_Meth.m
│   ├── Gauss_Siedel_Recto_Meth.m
│   ├── Relaxation_Meth.m           (SOR, facteur w)
│   ├── sor_method.m                (SOR paramétré : tol, max_iter)
│   ├── Gradient_Pas_Fix.m
│   ├── Gradient_Pas_Opt.m
│   ├── Gradient_Conjugue.m         (CG)
│   └── Gradient_Conjugue_Precond.m (PCG)
│
├── Krylov/                     méthodes de Krylov, isolées
│   ├── arnoldi.m                   (base orthonormée du sous-espace de Krylov)
│   ├── CGNR.m                      (CG sur les équations normales, résidu minimal)
│   ├── CGNE.m                      (CG sur les équations normales, erreur minimale)
│   └── main.m                      (démonstration d'Arnoldi)
│
└── analyse_erreurs.m           script d'analyse des erreurs + tracé des courbes
```

## Analyse des erreurs

Chaque méthode a reçu une **2ᵉ sortie optionnelle** `resvec`, l'historique du
résidu relatif `‖b − A·x_k‖ / ‖b‖` à chaque itération :

```matlab
[U, resvec] = Gradient_Conjugue(A, b, x0);
```

L'appel à une seule sortie (`U = Jacobi_Meth(A,b,x0)`) reste valable.

### Lancer l'analyse

Depuis la racine du projet, sous MATLAB ou Octave :

```matlab
analyse_erreurs
```

Le script :
1. construit un système test SPD (Laplacien 1D, `n = 30`, solution connue) ;
2. exécute toutes les méthodes et récupère leur historique de résidu ;
3. trace les **courbes de convergence** en échelle log-log
   (`convergence_methodes.png`) ;
4. trace un graphe dédié aux méthodes de Krylov (`convergence_krylov.png`) ;
5. affiche un tableau récapitulatif (nombre d'itérations, résidu final).

Les fichiers `apercu_convergence_*.png` fournis à côté de l'archive montrent le
résultat attendu.

## Remarques sur le nettoyage du code

- `Gradient_Conjugue_Precond.m` : résolution du préconditionneur via `M\r`
  (au lieu de `inv(M)*r`) et correction du dénominateur de β
  (`z'*r1` au lieu de `z1'*r1`).
- `CGNR.m` / `CGNE.m` : suppression des affichages de débogage parasites
  (variables sans `;`) et ajout de l'historique de résidu.
- `arnoldi.m` : troncature propre de `V` et `H` en cas de saturation du sous-espace.
```
# Ax_egale_b---Codes
