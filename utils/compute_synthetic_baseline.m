function marker_bl=compute_synthetic_baseline(marker,RID,M)
% Inicializar la nueva columna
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
T=table;
T.RID=RID;
T.M=M;
T.marker=marker;
marker_bl = nan(height(T),1);

% Obtener lista de pacientes
rids = unique(T.RID);

for i = 1:numel(rids)
    idx = T.RID == rids(i);        % Filas del paciente
    Tp = T(idx,:);                 % Subtabla del paciente
    
    % Ordenar por visita
    Tp = sortrows(Tp, 'M');
    
    % Encontrar primera visita con PLASMA no NaN
    first_valid = find(~isnan(Tp.marker), 1, 'first');
    
    if ~isempty(first_valid)
        plasma_bl = Tp.marker(first_valid);
        marker_bl(idx) = plasma_bl;
    end
end
