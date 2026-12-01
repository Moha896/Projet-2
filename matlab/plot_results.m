% Tracer et enregistrer les courbes propres pour le rapport P2-J1
clear; clc; close all;

% Test A : signaux x, y et chi (ch03_ref.csv)
T_ref = readtable('../fig/ch03_ref.csv');
t = T_ref{:, 1};

figure(1); clf;

%Sous-graphe 1 : x
subplot(3,1,1);
plot(t, T_ref{:, 2}, '-',  'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(t, T_ref{:, 5}, 'r--', 'LineWidth', 1.4);
plot(t, T_ref{:, 8}, 'b-',  'LineWidth', 1.4);
ylabel('x');
grid on;
legend('true', 'reference script', 'observer of the paper', ...
       'Orientation', 'horizontal', 'Location', 'northoutside', 'Box', 'off');

%Sous-graphe 2 : y
subplot(3,1,2);
plot(t, T_ref{:, 3}, '-',  'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(t, T_ref{:, 6}, 'r--', 'LineWidth', 1.4);
plot(t, T_ref{:, 9}, 'b-',  'LineWidth', 1.4);
ylabel('y');
grid on;

%Sous-graphe 3 : chi
subplot(3,1,3);
plot(t, T_ref{:, 4},  '-',  'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(t, T_ref{:, 7},  'r--', 'LineWidth', 1.4);
plot(t, T_ref{:, 10}, 'b-',  'LineWidth', 1.4);
ylabel('\chi (m^{-1})');
xlabel('Temps (s)');
grid on;

saveas(gcf, '../fig/courbe_A_xyz.png');


% Norme de l'erreur d'état ||e(t)|| (ch03_ref.csv)
err_ref   = vecnorm(T_ref{:, 2:4} - T_ref{:, 5:7},  2, 2); % mode reference
err_paper = vecnorm(T_ref{:, 2:4} - T_ref{:, 8:10}, 2, 2); % mode paper

figure(2); clf;
semilogy(t, err_ref,   'r--', 'LineWidth', 1.5); hold on;
semilogy(t, err_paper, 'b-',  'LineWidth', 1.5);
grid on;
xlabel('Temps (s)');
ylabel('Norme de l''erreur ||e(t)|| (échelle log)');
title('Test A : Évolution de la norme de l''erreur (reference vs paper)');
legend('Reference', 'Paper', 'Location', 'best');

saveas(gcf, '../fig/courbe_A_erreur.png');


%%
% Test B : decroissance de l'erreur selon les 4 modes (ch03_modes.csv)
T_modes = readtable('../fig/ch03_modes.csv');
figure(3);
semilogy(T_modes{:,1}, T_modes{:,2:5}, 'LineWidth', 1.5);
grid on;
xlabel('Temps (s)');
ylabel('Erreur d''estimation |e(t)| (echelle log)');
title('Test B : Convergence de l''erreur selon le mode');
legend('reference', 'refH', 'paper', 'const');
saveas(gcf, '../fig/courbe_B.png');

% Test B2 : taux predits vs mesures et rapport median selon le gain k
here   = fileparts(mfilename('fullpath'));
figDir = fullfile(here, '..', 'fig');
resDir = fullfile(here, 'results');

% Recuperer les resultats (adapte le chemin si ton script est ailleurs)
S = load(fullfile(resDir, 'ch03_results.mat'), 'sw');
sw = S.sw;
kList = [10, 100, 1000];

% Tracer et enregistrer la figure
figure(4);
semilogx(kList, sw.predP, '-o', 'LineWidth', 1.5); hold on;
semilogx(kList, sw.measP, '--s', 'LineWidth', 1.5);
semilogx(kList, sw.predR, '-^', 'LineWidth', 1.5);
semilogx(kList, sw.measR, '--d', 'LineWidth', 1.5);
hold off;
grid on;
xticks(kList);
xlabel('Gain k (echelle log)');
ylabel('Taux de convergence (s^{-1})');
title('Test B2 : Taux predits et mesures selon k');
legend('paper pred', 'paper meas', 'reference pred', 'reference meas', 'Location', 'northwest');
saveas(gcf, fullfile(figDir, 'courbe_B2.png'));


% Test B2 : amortissement D1 (h = 2*sqrt(k)*sigma) vs vitesse de rotation |thdot|
T_rot = readtable('../fig/ch03_rot.csv');
t_rot = T_rot.t;

figure(5); clf;
semilogy(t_rot, T_rot.thdot, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2); hold on;
semilogy(t_rot, T_rot.h10,   'b-',                    'LineWidth', 1.5);
semilogy(t_rot, T_rot.h1000, 'r-',                    'LineWidth', 1.5);
hold off;

grid on;
ylim([1e-1, 2e2]); % adapte si besoin pour coller à l'échelle de la figure
xlabel('Temps (s)');
ylabel('[s^{-1}]');
title('Test B2 : Amortissement et vitesse de rotation de \Omega');
legend('|\theta\cdot|', 'D_1 (k = 10)', 'D_1 (k = 1000)', ...
       'Orientation', 'horizontal', 'Location', 'northoutside', 'Box', 'off');

saveas(gcf, '../fig/courbe_B2_rot.png');

%%
% Test C : quantite de parallaxe sigma^2 (ch03_active.csv)
T_act = readtable('../fig/ch03_active.csv');
figure(6);
plot(T_act{:,1}, T_act{:,2}, 'b-',  'LineWidth', 1.5); hold on;
plot(T_act{:,1}, T_act{:,3}, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Temps (s)');
ylabel('Parallaxe \sigma^2');
title('Test C : Parallaxe obtenue (pilotage actif vs passif)');
legend('Cas I : Orbite active', 'Cas II : Sans excitation');
saveas(gcf, '../fig/courbe_C.png');

% Test C : erreur de profondeur inverse et reponses ideales (ch03_active.csv)
T_act = readtable('../fig/ch03_active.csv');
tC    = T_act.t;
figure(7);
plot(tC, T_act.eI,   'b-',  'LineWidth', 1.5); hold on;
plot(tC, T_act.eII,  'r-',  'LineWidth', 1.5);
plot(tC, T_act.etaI, 'k--', 'LineWidth', 1.5);
plot(tC, T_act.etaII,'k:',  'LineWidth', 1.5);
hold off;
grid on;
xlabel('Temps (s)');
ylabel('$\chi - \hat{\chi}$', 'Interpreter', 'latex');
title('Test C : Erreur de profondeur inverse et reponses ideales');
legend('Cas I', 'Cas II', 'Ideal I', 'Ideal II', 'Location', 'northeast');
saveas(gcf, '../fig/courbe_C_err.png');

% trajectoires 3D de la caméra (ch03_active.csv)
T_act = readtable('../fig/ch03_active.csv');

figure(8); clf;
set(gcf, 'Color', 'w');
plot3(T_act.cxI,  T_act.cyI,  T_act.czI,  'b-',  'LineWidth', 1.8); hold on;
plot3(T_act.cxII, T_act.cyII, T_act.czII, 'r--', 'LineWidth', 1.8);

% Point initial de la caméra (carré noir) et point P (cercle)
plot3(T_act.cxI(1), T_act.cyI(1), T_act.czI(1), 'ks', 'MarkerSize', 7, 'MarkerFaceColor', 'k');
plot3(0, 0, 1, 'ko', 'MarkerSize', 7, 'MarkerFaceColor', 'k'); % adapte selon l'axe du point P
hold off;

grid on;
box on;
xlabel('X_w [m]');
ylabel('Y_w [m]');
zlabel('Z_w [m]');
title('Test C : Trajectoires 3D de la caméra');
legend('Cas I', 'Cas II', 'Caméra initiale', 'Point P', 'Location', 'best');
view(135, 25); % ajuste l'angle de vue 3D selon tes axes

saveas(gcf, '../fig/courbe_C_3d.png');