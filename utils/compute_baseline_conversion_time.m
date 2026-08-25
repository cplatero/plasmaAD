function convertTime_bl = compute_baseline_conversion_time(ADNI)
% PUTCONVERTTIME_BL
%   Para cada sujeto (RID), toma el primer valor de -onset/12 entre sus
%   visitas y lo asigna a todas sus filas. 'onset' es la columna que
%   load_adnimerge_cohort calcula y anade a ADNIMERGE (edad de inicio
%   estimada por diagnostico). Se asume constante por sujeto, como en el
%   codigo original -- esta funcion antes estaba duplicada localmente en
%   varios scripts (KM_Density_survival_biomarkers.m,
%   compare_KM_pet_vs_plasma_supp.m, compare_Density_pet_vs_plasma_supp.m,
%   plot_tau_plasma_v1_b_tauFijo_dxBasal.m y su variante byRow,
%   plot_natural_history_supp.m, aux_plasma/prepare_ADNI_Amyloid.m); aqui
%   se deja como una unica copia compartida.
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
    convertTime_bl = nan(size(ADNI, 1), 1);
    converTime_p    = -ADNI.onset / 12;
    RID = unique(ADNI.RID);
    for i = 1:length(RID)
        mask_RID = ADNI.RID == RID(i);
        vals     = converTime_p(mask_RID);
        convertTime_bl(mask_RID) = vals(1);
    end
end
