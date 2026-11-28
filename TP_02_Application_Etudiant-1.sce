// Executer depuis le dossier contenant les deux fichiers Scilab.
clear; clc; close();
chdir(get_absolute_file_path("TP_02_Application_Etudiant.sce"));
exec("TP_02_Outils_EDO.sci", -1);

// =========================================================================
// 1. TESTS MINIMAUX ET CONTROLE DU TEMPS (Q2)
// =========================================================================
function z = f_test(t, y)
    z = 1;
endfunction

function z = f_temps(t, y)
    z = t;
endfunction

methodes = ["euler", "heun", "rk4"];
couts_attendus = [10, 20, 40];

for m = 1:3
    [t, y, c] = integrer_edo(f_test, 0, 1, 2, 10, methodes(m));
    if max(abs(y - (2 + t))) > 1d-12 then error("Test constant echoue : " + methodes(m)); end
    if t(1) <> 0 | abs(t($) - 1) > 1d-15 | size(y, "*") <> 11 | c <> couts_attendus(m) then
        error("Verification maillage/cout echouee : " + methodes(m));
    end
    [tt, yt, ct] = integrer_edo(f_temps, 0, 0.2, 0, 1, methodes(m));
    mprintf("Q2 [%s] : OK (cout=%d) | y(0.2) pour y''=t : %.4f\n", methodes(m), c, yt($));
end

// =========================================================================
// 2. CONVERGENCE ET COUT SUR CAS DE REFERENCE (Q3, Q4, Q5)
// =========================================================================
function z = f_decay(t, y)
    z = -15 * y;
endfunction

Ns = [5 10 20 40 80];
resultats = [];
csvWrite([1; 2; 3], "TP2_methodes.csv", ";", ".", "%d", "methode_id (1=euler, 2=heun, 3=rk4)");

scf(0); clf();
couleurs = ["r-o", "b-s", "g-^"];

for m = 1:3
    E = zeros(1, size(Ns, "*"));
    cout = E;
    hs = 1 ./ Ns;
    for j = 1:size(Ns, "*")
        [t, y, c] = integrer_edo(f_decay, 0, 1, 1, Ns(j), methodes(m));
        E(j) = max(abs(y - exp(-15 * t)));
        cout(j) = c;
    end
    idx_pos = find(E > 0 & ~isnan(E));
    plot2d(hs(idx_pos), E(idx_pos), logflag="ll");
    e = gce(); e.children.mark_style = m; e.children.foreground = m + 1;

    for j = 1:size(Ns, "*")
        p = %nan;
        if j < size(Ns, "*") then p = ordre_edo(E(j), E(j+1)); end
        z_val = -15 * hs(j);
        if m == 1 then
            R = 1 + z_val;
        elseif m == 2 then
            R = 1 + z_val + z_val^2 / 2;
        else
            R = 1 + z_val + z_val^2 / 2 + z_val^3 / 6 + z_val^4 / 24;
        end
        est_stable = bool2s(abs(R) < 1);
        est_interp = 0;
        if j < size(Ns, "*") & est_stable == 1 then est_interp = 1; end
        resultats = [resultats; m Ns(j) hs(j) E(j) cout(j) p est_stable est_interp];
    end
end
xtitle("Convergence des schemas (Q4)", "Pas de temps h (adimensionne)", "Erreur maximale E_N");
legend(["Euler", "Heun", "RK4"], 4);
xgrid();

csvWrite(resultats, "TP2_convergence.csv", ";", ".", "%.12e", ..
    "methode_id;N;h;Emax;nfev;p_vers_ligne_suivante;stable(1=oui);interpretable(1=oui)");

// Comparaison equitable a budget egal (400 evaluations de f) (Q5)
Ns_budget = [400, 200, 100];
budget_res = [];
mprintf("\n--- Q5 : COMPARAISON EQUITABLE (400 EVALUATIONS) ---\n");
for m = 1:3
    [t, y, c] = integrer_edo(f_decay, 0, 1, 1, Ns_budget(m), methodes(m));
    err_b = max(abs(y - exp(-15 * t)));
    budget_res = [budget_res; m Ns_budget(m) 1/Ns_budget(m) err_b c];
    mprintf("Methode %s (N=%d) : Emax = %.6e | Cout = %d\n", methodes(m), Ns_budget(m), err_b, c);
end
csvWrite(budget_res, "TP2_budget_egal.csv", ";", ".", "%.12e", "methode_id;N;h;Emax;nfev");

// =========================================================================
// 3. TRAJECTOIRES DE STABILITE (Q6)
// =========================================================================
scf(1); clf();
hs_stab = [0.2, 0.1];
for idx = 1:2
    subplot(1, 2, idx);
    h_cur = hs_stab(idx);
    N_cur = round(1 / h_cur);
    t_ex = linspace(0, 1, 200);
    plot(t_ex, exp(-15 * t_ex), "k-", "LineWidth", 2);
    for m = 1:3
        [t, y, c] = integrer_edo(f_decay, 0, 1, 1, N_cur, methodes(m));
        plot(t, y, couleurs(m));
    end
    xtitle("Trajectoires pour h = " + string(h_cur) + " (z = " + string(-15*h_cur) + ")", "t", "y(t)");
    legend(["Exacte", "Euler", "Heun", "RK4"], 1);
    xgrid();
end

// =========================================================================
// 4. APPLICATION THERMIQUE ET SENSIBILITE (Q9, Q10)
// =========================================================================
Cth = 1000; H = 10; P = 100; Ta = 20; theta0 = 20;

function z = f_therm(t, theta)
    z = (P - H * (theta - Ta)) / Cth;
endfunction

function theta = theta_ref(t, Hval)
    eq = Ta + P / Hval;
    theta = eq + (theta0 - eq) * exp(-Hval * t / Cth);
endfunction

// Horizon 1000 s, N = 100, 10, 4 (Q9)
Ns_th = [100, 10, 4];
res_therm = [];
mprintf("\n--- Q9 : APPLICATION THERMIQUE (H = 10 W/K) ---\n");
for m = 1:3
    for j = 1:3
        N_cur = Ns_th(j);
        h_cur = 1000 / N_cur;
        [t, y, c] = integrer_edo(f_therm, 0, 1000, theta0, N_cur, methodes(m));
        err_th = max(abs(y - theta_ref(t, H)));
        z_th = -H * h_cur / Cth;
        res_therm = [res_therm; m N_cur h_cur z_th err_th c];
        mprintf("%s | N=%3d (h=%3ds, z=%5.2f) : Emax = %.4e C | Cout = %d\n", ..
            methodes(m), N_cur, h_cur, z_th, err_th, c);
    end
end
csvWrite(res_therm, "TP2_thermique.csv", ";", ".", "%.12e", "methode_id;N;h;z;Emax_C;nfev");

// Sensibilite au parametre H = 8, 10, 12 W/K (Q10)
t_fixes = [0, 100, 500, 1000];
th_10 = theta_ref(t_fixes, 10);
th_8 = theta_ref(t_fixes, 8);
th_12 = theta_ref(t_fixes, 12);
ecart_8 = th_8 - th_10;
ecart_12 = th_12 - th_10;

mprintf("\n--- Q10 : SENSIBILITE A H AUX TEMPS 0, 100, 500, 1000 s ---\n");
mprintf("Ecarts signes (H=8 - H=10) : %.4f, %.4f, %.4f, %.4f C | Max abs = %.4f C\n", ..
    ecart_8(1), ecart_8(2), ecart_8(3), ecart_8(4), max(abs(ecart_8)));
mprintf("Ecarts signes (H=12 - H=10) : %.4f, %.4f, %.4f, %.4f C | Max abs = %.4f C\n", ..
    ecart_12(1), ecart_12(2), ecart_12(3), ecart_12(4), max(abs(ecart_12)));

res_sens = [t_fixes' th_10' th_8' ecart_8' th_12' ecart_12'];
csvWrite(res_sens, "TP2_sensibilite_H.csv", ";", ".", "%.6f", ..
    "t_s;theta_H10;theta_H8;ecart_H8;theta_H12;ecart_H12");

// Export des figures pour le rapport LaTeX
if ~isdir("figures") then mkdir("figures"); end
xs2png(0, "figures/fig_convergence.png");
xs2png(1, "figures/fig_stabilite.png");
