function colName = resolve_column(T, candidates, label)
% RESOLVE_COLUMN
%   Devuelve el primer nombre de columna de 'candidates' que exista
%   realmente en la tabla T, con un error claro (listando las columnas
%   disponibles) si ninguno existe. Se usa cuando el nombre resultante
%   de un outerjoin puede o no llevar sufijo segun los datos de entrada
%   (MATLAB's outerjoin desambigua colisiones de columnas con el nombre
%   literal de la variable de entrada, via inputname()).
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
    for i = 1:numel(candidates)
        if ismember(candidates{i}, T.Properties.VariableNames)
            colName = candidates{i};
            return;
        end
    end
    error('resolve_column:columnNotFound', ...
        ['Ninguna de estas columnas (%s) para "%s" esta en la tabla.\n' ...
         'Columnas disponibles: %s'], ...
        strjoin(candidates, ', '), label, strjoin(T.Properties.VariableNames, ', '));
end
