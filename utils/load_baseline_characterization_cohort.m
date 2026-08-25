function ADNI = load_baseline_characterization_cohort(group, bAlternative, bLong)
% PREPARE_ADNI_AMYLOID_FROM_CSV
%   Sustituye a aux_plasma/prepare_ADNI_Amyloid.m para
%   table1_amyloid_status_characterization.m,
%   table2_longitudinal_amyloid_stability.m y
%   table3_biomarker_availability_subgroups.m. Lee
%   ./data/ADNI_baseline_characterization.csv (ver
%   build_baseline_characterization_data_table.m) en vez de releer y
%   unir los ficheros ADNI crudos, y reaplica el filtro de grupo clinico
%   y el filtro bLong que el prepare_ADNI_Amyloid.m original aplicaba
%   internamente.
%
%   bAlternative debe ser 1 (rama Roche CSF): es la unica rama que el
%   CSV consolidado contiene. Si necesitas bAlternative = 0 (PTAU_bl/
%   ABETA_bl heredados de ADNIMERGE), hay que ampliar
%   build_baseline_characterization_data_table.m para incluir esa rama
%   tambien -- no esta disponible aqui.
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

    if bAlternative ~= 1
        error('load_baseline_characterization_cohort:unsupportedBranch', ...
            ['bAlternative = %d no esta soportado: el CSV consolidado ' ...
             'solo contiene la rama Roche CSF (bAlternative = 1). Ver ' ...
             'la nota en build_baseline_characterization_data_table.m.'], ...
            bAlternative);
    end

    ADNI = readtable('../data/ADNI_baseline_characterization.csv');
    ADNI = coerce_text_columns_to_string(ADNI);

    if bLong
        ADNI.convertTime_bl = compute_baseline_conversion_time(ADNI);
        ADNI = ADNI(ADNI.convertTime_bl > 0, :);
    end

    if group == 1
        mask_cog = (ADNI.DX_bl == "CN") | (ADNI.DX_bl == "SMC");
    elseif group == 2
        mask_cog = (ADNI.DX_bl == "EMCI") | (ADNI.DX_bl == "LMCI");
    else
        mask_cog = (ADNI.DX_bl == "CN") | (ADNI.DX_bl == "SMC");
        mask_cog = (ADNI.DX_bl == "EMCI") | (ADNI.DX_bl == "LMCI") | mask_cog;
    end

    ADNI = ADNI(mask_cog, :);
end
