function T = coerce_text_columns_to_string(T)
% COERCE_TEXT_COLUMNS_TO_STRING
%   readtable() imports text columns from CSV as 'cell' arrays of char
%   by default, not as 'categorical' (what load_adnimerge_cohort
%   originally produces) or 'string'. Comparisons like
%   T.DX_bl == "CN" or T.PTGENDER == 'Female' fail on 'cell' with
%   "Operator '==' is not supported for operands of type 'cell'".
%
%   Rather than coercing each text column by name one at a time (DX_bl,
%   DX, PTGENDER, ... -- a pattern that has already needed fixing twice),
%   this converts every 'cell' column in T to 'string' in one pass, right
%   after reading a CSV. Numeric columns are left untouched.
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
    varTypes = varfun(@class, T, 'OutputFormat', 'cell');
    isCellCol = strcmp(varTypes, 'cell');
    colNames = T.Properties.VariableNames(isCellCol);
    for i = 1:numel(colNames)
        T.(colNames{i}) = string(T.(colNames{i}));
    end
end
