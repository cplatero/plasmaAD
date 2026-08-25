function logrank_KM_comparison(tiempos1, eventos1, tiempos2, eventos2, year_max,title_comparison)
% ----------------------------------------------------------
% Dibuja curvas de incidencia acumulada con IC 95% para dos grupos
% y calcula si hay diferencias con test log-rank
%
% tiemposX : vector con tiempos de seguimiento
% eventosX : vector binario (1 = evento, 0 = censura)
% year_max : límite superior del eje X
% ----------------------------------------------------------
%
% -------------------------------------------------------------------------
% Author: Carlos Platero (with the assistance of Claude, Anthropic)
% Affiliation: Universidad Politecnica de Madrid (UPM)
% Contact: carlos.platero@upm.es
%
% Companion code for the article:
%   "ABC-in-disease-time: metrics for the discrete and continuous
%   validation of biomarkers in disease progression, applied to fluid
%   amyloid burden biomarkers versus amyloid PET"
%
% Repository: https://github.com/cplatero/plasmaAD
% -------------------------------------------------------------------------
%

hold on;

% ======= Grupo 1 =======
[f1, T1, flo1, fup1] = ecdf(tiempos1, 'censoring', ~eventos1, 'function', 'survivor');
inc1      = 1 - f1;
inc1_inf  = max(0, 1 - fup1);
inc1_sup  = min(1, 1 - flo1);

% Quitar primer punto en t=0
T1 = T1(2:end);
inc1 = inc1(2:end);
inc1_inf = inc1_inf(2:end);
inc1_sup = inc1_sup(2:end);

fill([T1; flipud(T1)], [inc1_inf; flipud(inc1_sup)], 'b', ...
    'EdgeColor', 'none', 'FaceAlpha', 0.3);
stairs(T1, inc1, 'b-', 'LineWidth', 1.8);

% ======= Grupo 2 =======
[f2, T2, flo2, fup2] = ecdf(tiempos2, 'censoring', ~eventos2, 'function', 'survivor');
inc2      = 1 - f2;
inc2_inf  = max(0, 1 - fup2);
inc2_sup  = min(1, 1 - flo2);

% Quitar primer punto en t=0
T2 = T2(2:end);
inc2 = inc2(2:end);
inc2_inf = inc2_inf(2:end);
inc2_sup = inc2_sup(2:end);

fill([T2; flipud(T2)], [inc2_inf; flipud(inc2_sup)], 'r', ...
    'EdgeColor', 'none', 'FaceAlpha', 0.3);
stairs(T2, inc2, 'r-', 'LineWidth', 1.8);

% ======= Configuración gráfica =======
xlabel('Years');
ylabel('Cumulative probability of conversion');
title(title_comparison(1));
%legend({'IC Grupo 1','Grupo 1','IC Grupo 2','Grupo 2'}, 'Location', 'northeast');
legend({title_comparison(2),title_comparison(3),title_comparison(4),title_comparison(5)}, 'Location', 'northwest');
%
grid on;
ylim([0,1]);
xlim([0,year_max]);

% ======= Test log-rank =======
[pval, chi2stat] = logrank_test(tiempos1, eventos1, tiempos2, eventos2);

% Mostrar resultado en consola
disp(['Comparative between survival curves: Test log-rank: Chi² = ' num2str(chi2stat,3) ', p = ' num2str(pval,3)]);
fprintf('\n\n');

% Mostrar p-valor en la figura
yl = ylim;
text(year_max*0.7, yl(2)*0.9, ...
     ['p = ' num2str(pval,3)], ...
     'FontSize', 12, 'HorizontalAlignment','center');

hold off;

end


function [pval, chi2stat] = logrank_test(t1,e1,t2,e2)
% Implementación sencilla del test log-rank para 2 grupos

% Combinar datos
tiempos = [t1(:); t2(:)];
eventos = [e1(:); e2(:)];
grupo   = [ones(size(t1(:))); 2*ones(size(t2(:)))];

% Ordenar por tiempo
[tiempos, idx] = sort(tiempos);
eventos = eventos(idx);
grupo   = grupo(idx);

% Inicializar
O = [0 0]; % eventos observados
E = [0 0]; % eventos esperados

for i = unique(tiempos(eventos==1))' % solo tiempos de evento
    % Riesgo en este tiempo
    at_risk1 = sum(t1 >= i);
    at_risk2 = sum(t2 >= i);
    at_risk  = at_risk1 + at_risk2;

    % Eventos en este tiempo
    d1 = sum(t1 == i & e1 == 1);
    d2 = sum(t2 == i & e2 == 1);
    d  = d1 + d2;

    if at_risk > 0
        % Esperados según riesgo proporcional
        E1 = d * (at_risk1/at_risk);
        E2 = d * (at_risk2/at_risk);

        % Acumular
        O(1) = O(1) + d1;  E(1) = E(1) + E1;
        O(2) = O(2) + d2;  E(2) = E(2) + E2;
    end
end

% Estadístico Chi² (log-rank)
num = (O(1)-E(1))^2 / (E(1)*(1 - (E(1)/(E(1)+E(2)))));
chi2stat = num;
pval = 1 - chi2cdf(chi2stat,1);

end

% function logrank_KM_comparison(tiempos1, eventos1, tiempos2, eventos2)
% % ----------------------------------------------------------
% % Dibuja curvas de supervivencia Kaplan-Meier para dos grupos
% % con IC 95% y realiza test log-rank
% % ----------------------------------------------------------
% 
% hold on;
% 
% % ===== KM grupo 1 =====
% [f1, T1, flo1, fup1] = ecdf(tiempos1, 'censoring', ~eventos1, 'function', 'survivor');
% S1      = f1;
% S1_low  = max(0, 1 - fup1);
% S1_high = min(1, 1 - flo1);
% 
% stairs(T1, S1, 'b-', 'LineWidth', 1.8);
% fill([T1; flipud(T1)], [S1_low; flipud(S1_high)], 'b', ...
%     'FaceAlpha', 0.2, 'EdgeColor', 'none');
% 
% % ===== KM grupo 2 =====
% [f2, T2, flo2, fup2] = ecdf(tiempos2, 'censoring', ~eventos2, 'function', 'survivor');
% S2      = f2;
% S2_low  = max(0, 1 - fup2);
% S2_high = min(1, 1 - flo2);
% 
% stairs(T2, S2, 'r-', 'LineWidth', 1.8);
% fill([T2; flipud(T2)], [S2_low; flipud(S2_high)], 'r', ...
%     'FaceAlpha', 0.2, 'EdgeColor', 'none');
% 
% % Configuración gráfica
% xlabel('Tiempo');
% ylabel('Probabilidad de supervivencia');
% title('Curvas de Kaplan-Meier con IC 95%');
% legend({'KM Grupo 1','IC Grupo 1','KM Grupo 2','IC Grupo 2'}, 'Location','SouthWest');
% grid on;
% 
% % ===== Test log-rank =====
% [pval, chi2stat] = logrank_test(tiempos1, eventos1, tiempos2, eventos2);
% 
% % Mostrar resultado en consola
% disp(['Test log-rank: Chi² = ' num2str(chi2stat,3) ', p = ' num2str(pval,3)]);
% 
% % También lo muestro en la figura
% yl = ylim;
% text(mean([min([T1;T2]) max([T1;T2])]), yl(2)*0.9, ...
%      ['p = ' num2str(pval,3)], 'FontSize', 12, 'HorizontalAlignment','center');
% 
% hold off;
% 
% end

% function logrank_KM_comparison(tiempos1, eventos1, tiempos2, eventos2)
% % ----------------------------------------------------------
% % Dibuja curvas de supervivencia Kaplan-Meier para dos grupos
% % con IC 95% y realiza test log-rank
% %
% % tiemposX : vector con tiempos de seguimiento
% % eventosX : vector binario (1 = evento, 0 = censura)
% % ----------------------------------------------------------
% 
% hold on;
% 
% % ======= KM grupo 1 =======
% [f1, T1, flo1, fup1] = ecdf(tiempos1, 'censoring', ~eventos1, 'function', 'survivor');
% stairs(T1, f1, 'b-', 'LineWidth', 1.8);
% fill([T1; flipud(T1)], [flo1; flipud(fup1)], 'b', ...
%     'FaceAlpha', 0.3, 'EdgeColor', 'none');
% 
% % ======= KM grupo 2 =======
% [f2, T2, flo2, fup2] = ecdf(tiempos2, 'censoring', ~eventos2, 'function', 'survivor');
% stairs(T2, f2, 'r-', 'LineWidth', 1.8);
% fill([T2; flipud(T2)], [flo2; flipud(fup2)], 'r', ...
%     'FaceAlpha', 0.3, 'EdgeColor', 'none');
% 
% % Configuración gráfica
% xlabel('Tiempo');
% ylabel('Probabilidad de supervivencia');
% title('Curvas de Kaplan-Meier con IC 95%');
% legend({'KM Grupo 1','IC Grupo 1','KM Grupo 2','IC Grupo 2'}, 'Location','SouthWest');
% grid on;
% 
% % ======= Test log-rank =======
% [pval, chi2stat] = logrank_test(tiempos1, eventos1, tiempos2, eventos2);
% 
% % Mostrar resultado
% disp(['Test log-rank: Chi² = ' num2str(chi2stat,3) ', p = ' num2str(pval,3)]);
% 
% hold off;
% 
% end
% 

% function [pval, chi2stat] = logrank_test(t1,e1,t2,e2)
% % Implementación sencilla del test log-rank para 2 grupos
% 
% % Combinar datos
% tiempos = [t1(:); t2(:)];
% eventos = [e1(:); e2(:)];
% grupo   = [ones(size(t1(:))); 2*ones(size(t2(:)))];
% 
% % Ordenar por tiempo
% [tiempos, idx] = sort(tiempos);
% eventos = eventos(idx);
% grupo   = grupo(idx);
% 
% % Inicializar
% O = [0 0]; % eventos observados
% E = [0 0]; % eventos esperados
% 
% n = length(tiempos);
% 
% for i = unique(tiempos(eventos==1))' % solo tiempos de evento
%     % Riesgo en este tiempo
%     at_risk1 = sum(t1 >= i);
%     at_risk2 = sum(t2 >= i);
%     at_risk  = at_risk1 + at_risk2;
% 
%     % Eventos en este tiempo
%     d1 = sum(t1 == i & e1 == 1);
%     d2 = sum(t2 == i & e2 == 1);
%     d  = d1 + d2;
% 
%     if at_risk > 0
%         % Esperados según riesgo proporcional
%         E1 = d * (at_risk1/at_risk);
%         E2 = d * (at_risk2/at_risk);
% 
%         % Acumular
%         O(1) = O(1) + d1;  E(1) = E(1) + E1;
%         O(2) = O(2) + d2;  E(2) = E(2) + E2;
%     end
% end
% 
% % Estadístico Chi² (log-rank)
% num = (O(1)-E(1))^2 / (E(1)*(1 - (E(1)/(E(1)+E(2)))));
% chi2stat = num;
% pval = 1 - chi2cdf(chi2stat,1);
% 
% end
