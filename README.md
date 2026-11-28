# TP 02 – Méthodes Numériques 2 : Choisir un pas, défendre une simulation

**Institut 2iE** – Bachelor en Ingénierie (S4 – 2026–2027)  
**Enseignant :** Dr Babacar LEYE

## 1. Description du problème

Ce dépôt contient les scripts Scilab, les jeux de données (CSV) et les figures associés au TP2 portant sur la résolution numérique d'équations différentielles ordinaires (EDO) scalaires du premier ordre par les schémas explicites d'**Euler**, de **Heun** et de **Runge-Kutta d'ordre 4 (RK4)**.
L'étude comprend la validation des solveurs sur un problème de référence ($y' = -15y$), l'analyse de convergence, de coût et de stabilité, ainsi qu'une application à un modèle d'échauffement thermique concentré.

## 2. Environnement et exécution

* **Logiciel :** Scilab (version 6.1.1 ou 2024.x / 2025.x)
* **Commande de relance :** Ouvrir Scilab, charger le script principal et l'exécuter depuis le dossier racine :
  ```scilab
  exec("TP_02_Application_Etudiant.sce", -1);
  ```

## 3. Structure des fichiers

* `TP_02_Outils_EDO.sci` : Bibliothèque contenant le solveur générique `integrer_edo` (Euler, Heun, RK4) et la fonction de calcul d'ordre `ordre_edo`.
* `TP_02_Application_Etudiant.sce` : Script principal exécutant les tests unitaires (Q2), l'étude de convergence et de coût (Q3–Q5), les tracés de stabilité (Q6) et l'application thermique (Q9–Q10).
* `TP2_methodes.csv` : Table de correspondance des identifiants des méthodes.
* `TP2_convergence.csv` : Erreurs maximales $E_N$, coûts $N_f$, ordres observés $p_{N \to 2N}$ et diagnostics de stabilité/interprétabilité.
* `TP2_budget_egal.csv` : Comparaison des erreurs à budget fixe de 400 évaluations de $f$.
* `TP2_thermique.csv` : Erreurs nodales (en °C) et coûts pour le modèle thermique ($N \in \{100, 10, 4\}$).
* `TP2_sensibilite_H.csv` : Analyse de sensibilité du modèle thermique pour $H \in \{8, 10, 12\}\ \text{W/K}$.
* `figures/` : Graphiques exportés (courbe de convergence log-log et trajectoires de stabilité).

## 4. Contributions du groupe

* **ZONOU Zinta-Kévin** (`@identifiant-github`) : Implémentation des schémas Heun/RK4, tests de contrôle et analyse de convergence.
* **[Nom Prénom Membre 2]** (`@identifiant-github-2`) : Étude de stabilité, génération des graphiques et application thermique.
* **[Nom Prénom Membre 3]** (`@identifiant-github-3`) : Analyse de sensibilité, vérification indépendante et rédaction du rapport PDF.
