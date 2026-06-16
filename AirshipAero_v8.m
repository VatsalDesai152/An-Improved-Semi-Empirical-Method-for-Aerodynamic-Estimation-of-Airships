function results = AirshipAero_v8(config_type, write_csv, out_prefix, validation_mode)
% ============================================================================
% AIRSHIP AERODYNAMICS ENGINE v8.0 — PHYSICS-BASED GENERAL MODEL (REFINED)
% ============================================================================
% Changes relative to v4.0:
%  [J] Geometry module refinement: wetted area integrated from station data
%  [K] Fin aspect ratio corrected using full span definition
%  [L] Hull skin-friction drag made nearly alpha-independent (no cos^2 alpha)
%  [M] Cross-flow scaling clarified: geometry factor separated from CD_cf0_hull
%  [N] Mild viscous reduction applied to hull potential normal force at high alpha
%  [O] Fin local angle of attack uses alpha*cos(Gamma) consistently
%  [P] Cl_max and Cd0_fin made Reynolds/thickness dependent helper functions
%  [Q] Fin efficiency functions depend on alpha, fin x/L, lambda, Re
%  [R] Induced drag uses actual CL from current-pass estimate, with effective span
%  [S] Tunable parameters centralized in params struct
%

% ============================================================================

if nargin < 1, config_type    = 'cruciform'; end
if nargin < 2, write_csv      = false; end %#ok<NASGU>
if nargin < 3, out_prefix     = 'airship_v8'; end %#ok<NASGU>
if nargin < 4, validation_mode = 'uss_akron'; end

fprintf('\n');
fprintf('╔═════════════════════════════════════════════════════════════════╗\n');
fprintf('║   AIRSHIP AERODYNAMICS ENGINE v8.0 — REFINED GENERAL MODEL    ║\n');
fprintf('║   Physics refinements [J-S] applied                           ║\n');
fprintf('║   Validation: %-46s ║\n', upper(validation_mode));
fprintf('╚═════════════════════════════════════════════════════════════════╝\n\n');

params = default_params();

%% SECTION 1: HULL GEOMETRY

a_over_L = [0.00,0.02,0.05,0.10,0.15,0.20,0.25,0.30,0.35,0.40, ...
            0.45,0.50,0.55,0.60,0.65,0.70,0.75,0.80,0.85,0.90,0.95,1.00];
r_inch_circ = [0.00,4.95,9.96,14.20,16.65,18.39,19.12,19.61,19.85,19.90, ...
               19.90,19.80,19.59,19.12,18.46,17.50,16.15,14.44,12.29,9.61,6.52,0.00];

L_model_ft = 19.62; scale_len = 40.0;
L_full_ft  = L_model_ft * scale_len;
L_full_m   = L_full_ft  * 0.3048;
x = a_over_L * L_full_m;
r = (r_inch_circ / 12.0) * scale_len * 0.3048;

geom = compute_hull_geometry(x, r);
c = geom.L;
d = geom.d;
Vol = geom.Vol;
Sref = geom.Sref;
Swet = geom.Swet;
lambda = geom.lambda;
IHAT1 = geom.IHAT1;
Vol_ratio = geom.Vol_ratio;
lever_CB = geom.lever_CB;
A_cf_geom = geom.A_cf_geom;

fprintf('Hull summary:  L=%.3f m, d=%.3f m, λ=L/d=%.2f\n', c, d, lambda);
fprintf('               Vol=%.0f m³, S_ref=%.1f m², S_wet=%.1f m²\n\n', Vol, Sref, Swet);

%% SECTION 2: FIN CONFIGURATION
CD_floor = 0.010;
bs_semi = 32.0;
cs_fin  = 12.0;
b_fin   = 2*bs_semi;
S_fin_single = b_fin * cs_fin;

switch lower(config_type)
    case 'cruciform'
        n_fins    = 4;
        Gamma_deg = [90, -90, 0, 180];
        S_fins    = S_fin_single * ones(1,4);
        Ls1_fins  = [0.9090*c, 0.9090*c, 0.9059*c, 0.9059*c];
        Ls2_fins  = Ls1_fins + 0.5*cs_fin;
        config_name         = 'CRUCIFORM CONFIGURATION (USS AKRON)';
        interference_factor = 1.0;
    case 'inverted-y'
        n_fins    = 3;
        Gamma_deg = [120, -120, 0];
        S_fins    = S_fin_single * ones(1,3);
        Ls1_fins  = 0.906*c * ones(1,3);
        Ls2_fins  = (0.906*c + 0.5*cs_fin) * ones(1,3);
        config_name         = 'INVERTED-Y CONFIGURATION';
        interference_factor = 0.95;
    case 'x-tail'
        n_fins    = 4;
        Gamma_deg = [45, -45, 135, -135];
        S_fins    = S_fin_single * ones(1,4);
        Ls1_fins  = 0.906*c * ones(1,4);
        Ls2_fins  = (0.906*c + 0.5*cs_fin) * ones(1,4);
        config_name         = 'X-TAIL CONFIGURATION';
        interference_factor = 0.98;
    otherwise
        error('Unsupported config. Use: cruciform | inverted-y | x-tail');
end

Gamma_rad = Gamma_deg * pi/180;
Ss = sum(S_fins .* (cos(Gamma_rad).^2));
Sf = sum(S_fins .* (sin(Gamma_rad).^2));

fprintf('Config: %s | n_fins=%d | Ss=%.1f m² | Sf=%.1f m²\n', config_name, n_fins, Ss, Sf);

%% SECTION 3: APPARENT MASS & FIN AERODYNAMICS

e_ell = sqrt(max(1 - (d/c)^2, 0));
if e_ell < 1e-10, e_ell = 1e-10; end
alpha0 = 2*(1-e_ell^2)/e_ell^3 * (0.5*log((1+e_ell)/(1-e_ell)) - e_ell);
beta0  = (1/e_ell^2) - (1-e_ell^2)/(2*e_ell^3)*log((1+e_ell)/(1-e_ell));
k1 = alpha0 / (2 - alpha0);
k3 = beta0  / (2 - beta0 );

AR_fin       = b_fin^2 / S_fin_single;
e_oswald_fin = params.e_oswald_fin;
Cl_2D        = params.Cl2D_base;
Cna_fin      = Cl_2D / (1 + Cl_2D / (pi * e_oswald_fin * AR_fin));

%% SECTION 4: FLOW PARAMETERS
V   = 45.0;
rho = 1.225;
mu  = 1.789e-5;
Re_full  = rho*V*c / mu;
Re_cross = rho*V*d / mu;
Re_fin   = rho*V*cs_fin / mu;

Cf_smooth = skin_friction_cf(Re_full);
Cf = Cf_smooth * params.k_rough_cf;
% Simple transition model: reduce Cf below a transition Reynolds number
Re_tr = max(params.Re_trans_hull, 1e5);
Re_ratio = min(1.0, Re_full / Re_tr);
Cf = Cf * (1.0 - params.cf_tr_reduction * (1.0 - Re_ratio));
FF = 1.0 + 60/lambda^3 + 0.27/lambda;
Cd0_hull_base = Cf * (Swet/Sref) * FF;
Sbase = pi*(0.5*d*params.rbase_factor)^2;
if Sbase > 0
    Cd_base_hull = 0.029*(Sbase/Sref)/(Cf*(Swet/max(Sbase,eps)))^0.5;
else
    Cd_base_hull = 0.0;
end
Cd0_hull_bare = Cd0_hull_base + Cd_base_hull;
Cd0_hull = params.ExcressFactor * Cd0_hull_bare;
CD_cf0_hull = hull_crossflow_cd0(lambda, Re_cross, params);
Cd0_fin = fin_cd0(Re_fin, params.tc_max, params);
Cl_max_fin = fin_clmax(Re_fin, params.tc_max, params);
Cdcrossstar = fin_crossflow_cd(params.tc_max, Re_fin, params);

CD_parasitic_total = params.CD_parasitic + params.CD_gondola + params.CD_struts + params.CD_cables;

% Segment-wise cross-flow geometry based on projected area
NS = numel(x);
dx_seg = diff(x);
r_mid = 0.5*(r(1:end-1) + r(2:end));
A_cf_seg = 2*r_mid .* dx_seg / Sref;  % normalized projected area
Cd_cyl_seg = zeros(1, NS-1);
for iseg = 1:NS-1
    ReD = rho*V*(2*r_mid(iseg))/mu;
    Cd_cyl_seg(iseg) = cylinder_cd(ReD);
end
cf_geom_total = sum(Cd_cyl_seg .* A_cf_seg);

% Hull-fin interference calculations
HullFinParameter = (Ss / max(Sref, eps));
etaklong  = (1.0 + 1.40*(HullFinParameter)^2) * interference_factor;
Sfh       = 0.15 * max(Ss, eps);
etas_base = 1.0 - 1.4*(Sfh/max(Ss,1e-6)) + 0.4*(Sfh/max(Ss,1e-6))^2;
etas      = etas_base * interference_factor;

b_eff = max(d + 0.35*sqrt(sum(S_fins)), d);
AR_eff = max(1.0, b_eff^2 / Sref);
e_oswald_hull = params.e_oswald_hull;

%% SECTION 5: MAIN LOOP
alpha_deg = -30:1:30;
n_alpha   = numel(alpha_deg);
CL = zeros(1,n_alpha); CD = zeros(1,n_alpha); CM_cb = zeros(1,n_alpha);
CL_bare = zeros(1,n_alpha); CD_bare = zeros(1,n_alpha); CM_bare = zeros(1,n_alpha);

for ii = 1:n_alpha
    alpha = alpha_deg(ii) * pi/180;
    alpha_geom = alpha;
    alpha = alpha + params.alpha_trim; % effective aerodynamic AoA including trim
    eta_hull_m = eta_hull_moment(alpha, lambda, Re_full, params);
    eta_hull_n = eta_hull_force(alpha, lambda, Re_full, params);
    lever_CF = hull_crossflow_cp(alpha, lambda, params);

    Cn_hull_pot = (k3-k1) * etaklong * IHAT1 * sin(2*alpha) * eta_hull_n;
    CM_hull_pot_nose = +(k3-k1) * etaklong * Vol_ratio * sin(2*alpha) * eta_hull_m;
    Cn_hull_cf = cf_geom_total * sin(alpha)*abs(sin(alpha));
    CM_hull_cf_nose = -CD_cf0_hull * lever_CF * A_cf_geom * sin(alpha)*abs(sin(alpha));
    Cn_hull = Cn_hull_pot + Cn_hull_cf;
    CM_hull_nose = CM_hull_pot_nose + CM_hull_cf_nose;

    Cn_fins = 0.0; CM_fins_nose = 0.0; Cn_fins_cf = 0.0; CM_fins_cf_nose = 0.0;
    Cd_fin_profile = 0.0; Cd_cf_fin = 0.0;

    for ifin = 1:n_fins
        cg = cos(Gamma_rad(ifin));
        xfin_over_L = Ls1_fins(ifin)/c;
        eta_q_i = eta_fin_q(alpha, xfin_over_L, lambda, Re_full, params);
        eta_cf_i = eta_fin_cf(alpha, xfin_over_L, lambda, Re_full, params);
        alpha_local = alpha * cg;

        Cn_fin_linear = 0.5 * Cna_fin * etas * (S_fins(ifin)/Sref) * sin(2*alpha_local) * eta_q_i;
        Cn_fin_max = Cl_max_fin * (S_fins(ifin)/Sref) * max(cg^2, 0);
        Cn_i = Cn_fin_max * tanh(Cn_fin_linear / max(Cn_fin_max, eps));
        CM_i_nose = -(Ls1_fins(ifin)/c) * Cn_i;

        Cn_cf_i = Cdcrossstar * (S_fins(ifin)/Sref) * sin(alpha_local)*abs(sin(alpha_local)) * eta_cf_i;
        CM_cf_i_nose = -(Ls2_fins(ifin)/c) * Cn_cf_i;

        Cd_fin_profile = Cd_fin_profile + Cd0_fin * (S_fins(ifin)/Sref) * (1 + params.k_fin_profile_alpha * sin(alpha_local)^2);
        Cd_cf_fin = Cd_cf_fin + Cdcrossstar * (S_fins(ifin)/Sref) * sin(alpha_local)^2 * eta_cf_i;

        Cn_fins = Cn_fins + Cn_i;
        CM_fins_nose = CM_fins_nose + CM_i_nose;
        Cn_fins_cf = Cn_fins_cf + Cn_cf_i;
        CM_fins_cf_nose = CM_fins_cf_nose + CM_cf_i_nose;
    end

    Cn_total_ba = Cn_hull + Cn_fins + Cn_fins_cf;
    CM_total_nose_ba = CM_hull_nose + CM_fins_nose + CM_fins_cf_nose;
    CM_cb_ba = CM_total_nose_ba + Cn_total_ba * lever_CB;

    Cd_friction = Cd0_hull * (1 + params.k_hull_friction_alpha * sin(alpha)^2);
    Cd_cf_hull = cf_geom_total * sin(alpha)^2;
    % Additional separation drag at high angles of attack
    alpha_sep = params.alpha_sep_deg * pi/180;
    sep_arg = (abs(alpha) - alpha_sep) / (5*pi/180);
    sep_factor = 0.5 * (1 + tanh(sep_arg));
    Cd_sep_hull = params.k_sep_hull * sep_factor * sin(alpha)^2;
    CL_est = Cn_total_ba*cos(alpha);
    Cd_induced = CL_est^2 / (pi * e_oswald_hull * AR_eff + eps);
    Cd_total_ba = Cd_friction + Cd_cf_hull + Cd_sep_hull + Cd_fin_profile + Cd_cf_fin + Cd_induced + CD_parasitic_total;

    CL(ii) = Cn_total_ba*cos(alpha) - Cd_total_ba*sin(alpha);
    CD(ii) = Cd_total_ba*cos(alpha) + Cn_total_ba*sin(alpha);
    CD(ii) = max(CD(ii), CD_floor);
    CM_cb(ii) = CM_cb_ba;

    Cn_bare_ba = Cn_hull;
    CM_bare_nose_ba = CM_hull_nose;
    CM_bare_ba = CM_bare_nose_ba + Cn_bare_ba * lever_CB;
    CL_bare_est = Cn_bare_ba*cos(alpha);
    Cd_induced_bare = CL_bare_est^2 / (pi * e_oswald_hull * AR_eff + eps);
    Cd_bare_ba = Cd_friction + Cd_cf_hull + Cd_induced_bare + CD_parasitic_total;

    CL_bare(ii) = Cn_bare_ba*cos(alpha) - Cd_bare_ba*sin(alpha);
    CD_bare(ii) = Cd_bare_ba*cos(alpha) + Cn_bare_ba*sin(alpha);
    CD_bare(ii) = max(CD_bare(ii), CD_floor);
    CM_bare(ii) = CM_bare_ba;
end

validation_results = struct();
switch lower(validation_mode)
    case 'uss_akron'
        validation_results.bare = validate_uss_akron_bare(alpha_deg, CL_bare, CD_bare, CM_bare, Vol_ratio);
        validation_results.fins = validate_uss_akron_fins(alpha_deg, CL, CD, CM_cb, Vol_ratio);
    case 'custom'
        fprintf('Custom mode: provide experimental data and call validation pattern manually.\n\n');
    case 'none'
        fprintf('Validation disabled.\n\n');
    otherwise
        warning('Unknown validation mode: %s. Skipping.', validation_mode);
end

results = struct();
results.alpha_deg = alpha_deg;
results.CL = CL;
results.CD = CD;
results.CM_cb = CM_cb;
results.CL_bare = CL_bare;
results.CD_bare = CD_bare;
results.CM_bare = CM_bare;
results.validation = validation_results;
results.hull = geom;
results.aero.k1 = k1;
results.aero.k3 = k3;
results.aero.Cna_fin = Cna_fin;
results.aero.CD_cf0_hull = CD_cf0_hull;
results.aero.Cd0_hull_base = Cd0_hull_base;
results.aero.Cd0_fin = Cd0_fin;
results.aero.Cl_max_fin = Cl_max_fin;
results.params = params;
results.calculation_columns = {'alpha_deg', 'CL', 'CD', 'CM_cb', 'CL_bare', 'CD_bare', 'CM_bare'};
results.calculation_array = [alpha_deg(:), CL(:), CD(:), CM_cb(:), CL_bare(:), CD_bare(:), CM_bare(:)];
results.experimental.bare = package_experimental_dataset('bare', Vol_ratio);
results.experimental.fins = package_experimental_dataset('fins', Vol_ratio);
results.plot_model_vs_experiment = @plot_model_vs_experiment;
results.print_calculation_array = @print_calculation_array;

if nargout == 0
    print_calculation_array('all');
    if strcmpi(validation_mode, 'uss_akron')
        plot_model_vs_experiment('fins');
    end
end

    function fig = plot_model_vs_experiment(dataset_name, alpha_min, alpha_max)
        if nargin < 1 || isempty(dataset_name), dataset_name = 'fins'; end
        if nargin < 2 || isempty(alpha_min), alpha_min = -5; end
        if nargin < 3 || isempty(alpha_max), alpha_max = 30; end
        if alpha_max <= alpha_min
            error('alpha_max must be greater than alpha_min.');
        end

        [alpha_exp, CL_exp, CD_exp, CM_exp, dataset_label] = get_uss_akron_validation_data(dataset_name, Vol_ratio);
        [model_CL, model_CD, model_CM] = get_model_series(dataset_name);

        model_mask = alpha_deg > alpha_min & alpha_deg <= alpha_max;
        exp_mask = alpha_exp > alpha_min & alpha_exp <= alpha_max;

        if ~any(model_mask)
            error('No model data found in the requested alpha window.');
        end

        fig = figure('Color', 'w', ...
            'Name', sprintf('%s Model vs Experimental', dataset_label), ...
            'NumberTitle', 'off');

        ax1 = subplot(1, 3, 1, 'Parent', fig);
        plot_comparison_panel(ax1, ...
            alpha_deg(model_mask), model_CL(model_mask), ...
            alpha_exp(exp_mask), CL_exp(exp_mask), ...
            'C_L', [alpha_min, alpha_max]);
        title(ax1, 'Lift Coefficient');

        ax2 = subplot(1, 3, 2, 'Parent', fig);
        plot_comparison_panel(ax2, ...
            alpha_deg(model_mask), model_CD(model_mask), ...
            alpha_exp(exp_mask), CD_exp(exp_mask), ...
            'C_D', [alpha_min, alpha_max]);
        title(ax2, 'Drag Coefficient');

        ax3 = subplot(1, 3, 3, 'Parent', fig);
        plot_comparison_panel(ax3, ...
            alpha_deg(model_mask), model_CM(model_mask), ...
            alpha_exp(exp_mask), CM_exp(exp_mask), ...
            'C_M', [alpha_min, alpha_max]);
        title(ax3, 'Moment Coefficient');

        drawnow;
    end

    function print_calculation_array(dataset_name)
        if nargin < 1 || isempty(dataset_name), dataset_name = 'all'; end

        switch lower(strtrim(dataset_name))
            case 'all'
                fprintf('\nFull calculation array:\n');
                fprintf(' alpha_deg        CL        CD      CM_cb   CL_bare   CD_bare   CM_bare\n');
                fprintf('------------------------------------------------------------------------\n');
                for irow = 1:numel(alpha_deg)
                    fprintf('%10.1f %9.5f %9.5f %10.5f %9.5f %9.5f %10.5f\n', ...
                        alpha_deg(irow), CL(irow), CD(irow), CM_cb(irow), ...
                        CL_bare(irow), CD_bare(irow), CM_bare(irow));
                end
            case {'fins', 'with-fins', 'finned', 'full'}
                fprintf('\nFinned configuration calculation array:\n');
                fprintf(' alpha_deg        CL        CD      CM_cb\n');
                fprintf('------------------------------------------\n');
                for irow = 1:numel(alpha_deg)
                    fprintf('%10.1f %9.5f %9.5f %10.5f\n', ...
                        alpha_deg(irow), CL(irow), CD(irow), CM_cb(irow));
                end
            case {'bare', 'bare-hull', 'hull'}
                fprintf('\nBare hull calculation array:\n');
                fprintf(' alpha_deg   CL_bare   CD_bare   CM_bare\n');
                fprintf('-----------------------------------------\n');
                for irow = 1:numel(alpha_deg)
                    fprintf('%10.1f %9.5f %9.5f %10.5f\n', ...
                        alpha_deg(irow), CL_bare(irow), CD_bare(irow), CM_bare(irow));
                end
            otherwise
                error('Unsupported dataset "%s". Use "all", "fins", or "bare".', dataset_name);
        end
    end

    function [model_CL, model_CD, model_CM] = get_model_series(dataset_name)
        switch normalize_dataset_name(dataset_name)
            case 'bare'
                model_CL = CL_bare;
                model_CD = CD_bare;
                model_CM = CM_bare;
            case 'fins'
                model_CL = CL;
                model_CD = CD;
                model_CM = CM_cb;
            otherwise
                error('Unsupported dataset "%s". Use "fins" or "bare".', dataset_name);
        end
    end

    function key = normalize_dataset_name(dataset_name)
        key = lower(strtrim(dataset_name));
        key = strrep(key, '_', '-');
        key = strrep(key, ' ', '-');
        switch key
            case {'bare', 'bare-hull', 'hull'}
                key = 'bare';
            case {'fins', 'with-fins', 'with-fin', 'finned', 'full'}
                key = 'fins';
            otherwise
                error('Unsupported dataset "%s". Use "fins" or "bare".', dataset_name);
        end
    end

    function [alpha_exp, CL_exp, CD_exp, CM_exp, label] = get_uss_akron_validation_data(dataset_name, VR)
        switch normalize_dataset_name(dataset_name)
            case 'bare'
                alpha_exp  = [-3, 0, 3, 6, 9, 12, 15, 18, 20];
                CL_exp     = [-0.006, 0.000, 0.011, 0.029, 0.054, 0.080, 0.115, 0.155, 0.183];
                CD_exp     = [0.0191, 0.0190, 0.0200, 0.0219, 0.0270, 0.0342, 0.0460, 0.0613, 0.0737];
                CM_exp_vol = [-0.070, 0.003, 0.078, 0.150, 0.212, 0.260, 0.307, 0.348, 0.377];
                label = 'Bare Hull';
            case 'fins'
                alpha_exp  = [-3, 0, 3, 6, 9, 12, 15, 18, 20];
                CL_exp     = [-0.035, 0.000, 0.038, 0.081, 0.135, 0.199, 0.271, 0.350, 0.407];
                CD_exp     = [0.0261, 0.0242, 0.0268, 0.0318, 0.0435, 0.0608, 0.0871, 0.1238, 0.1536];
                CM_exp_vol = [0.037, 0.073, 0.113, 0.142, 0.156, 0.158, 0.157, 0.147, 0.135];
                label = 'With Fins';
            otherwise
                error('Unsupported dataset "%s". Use "fins" or "bare".', dataset_name);
        end

        CM_exp = CM_exp_vol * VR;
    end

    function dataset = package_experimental_dataset(dataset_name, VR)
        [alpha_exp, CL_exp, CD_exp, CM_exp, label] = get_uss_akron_validation_data(dataset_name, VR);
        dataset = struct( ...
            'label', label, ...
            'alpha_deg', alpha_exp, ...
            'CL', CL_exp, ...
            'CD', CD_exp, ...
            'CM', CM_exp);
    end

    function val = validate_uss_akron_bare(alpha_pred, CL_b, CD_b, CM_b, VR)
        [alpha_exp, CL_exp, CD_exp, CM_exp] = get_uss_akron_validation_data('bare', VR);
        CL_at = interp1(alpha_pred, CL_b, alpha_exp, 'pchip');
        CD_at = interp1(alpha_pred, CD_b, alpha_exp, 'pchip');
        CM_at = interp1(alpha_pred, CM_b, alpha_exp, 'pchip');
        val = package_validation(alpha_exp, CL_at, CD_at, CM_at, CL_exp, CD_exp, CM_exp, 'BARE HULL');
    end

    function val = validate_uss_akron_fins(alpha_pred, CL_p, CD_p, CM_p, VR)
        [alpha_exp, CL_exp, CD_exp, CM_exp] = get_uss_akron_validation_data('fins', VR);
        CL_at = interp1(alpha_pred, CL_p, alpha_exp, 'pchip');
        CD_at = interp1(alpha_pred, CD_p, alpha_exp, 'pchip');
        CM_at = interp1(alpha_pred, CM_p, alpha_exp, 'pchip');
        val = package_validation(alpha_exp, CL_at, CD_at, CM_at, CL_exp, CD_exp, CM_exp, 'WITH FINS');
    end

    function val = package_validation(alpha_exp, CL_at, CD_at, CM_at, CL_exp, CD_exp, CM_exp, label)
        val.alpha_exp = alpha_exp;
        val.CL_exp = CL_exp;
        val.CD_exp = CD_exp;
        val.CM_exp = CM_exp;
        val.CL_pred = CL_at;
        val.CD_pred = CD_at;
        val.CM_pred = CM_at;
        val.dCL = CL_at - CL_exp;
        val.dCD = CD_at - CD_exp;
        val.dCM = CM_at - CM_exp;
        val.RMSE_CL = sqrt(mean(val.dCL.^2));
        val.RMSE_CD = sqrt(mean(val.dCD.^2));
        val.RMSE_CM = sqrt(mean(val.dCM.^2));
        val.MAE_CL = mean(abs(val.dCL));
        val.MAE_CD = mean(abs(val.dCD));
        val.MAE_CM = mean(abs(val.dCM));
        fprintf('%s validation: Max errors |ΔCL|=%.4f, |ΔCD|=%.4f, |ΔCM|=%.4f\n', label, ...
            max(abs(val.dCL)), max(abs(val.dCD)), max(abs(val.dCM)));
        fprintf('%s validation: RMSE CL=%.4f, CD=%.4f, CM=%.4f | MAE CL=%.4f, CD=%.4f, CM=%.4f\n\n', label, ...
            val.RMSE_CL, val.RMSE_CD, val.RMSE_CM, val.MAE_CL, val.MAE_CD, val.MAE_CM);
    end
end

function params = default_params()
params = struct();
params.e_oswald_fin = 0.85;
params.e_oswald_hull = 0.80;
params.Cl2D_base = 2*pi;
params.tc_max = 0.12;
params.ExcressFactor = 1.05; % excrescence factor on zero-lift hull drag
params.rbase_factor = 0.9;     % base separation radius as fraction of max radius
params.k_rough_cf = 1.15; % roughness factor (>1 for rough envelope)
params.CD_base_hull = 0.004; % base drag of hull (pressure recovery loss)
params.CD_parasitic = 0.0; % generic extra parasitic drag normalized by Sref
params.CD_gondola = 0.0;   % gondola drag contribution normalized by Sref
params.CD_struts  = 0.0;   % strut/landing gear drag normalized by Sref
params.CD_cables  = 0.0;   % cable/wire drag normalized by Sref
params.alpha_trim = 0.0; % static trim angle [rad], added to geometric alpha
params.k_hull_friction_alpha = 0.0;
params.Re_trans_hull = 5e6;   % transition Reynolds for hull Cf correction
params.cf_tr_reduction = 0.15;   % max fractional Cf reduction due to partial laminar flow
params.k_sep_hull = 0.15;        % extra separation drag coefficient scale at high alpha
params.alpha_sep_deg = 20;       % onset angle for additional separation drag (deg)
params.k_fin_profile_alpha = 0.10;
params.eta_hull_force_drop = 0.10;
params.eta_hull_moment_drop = 0.35;
params.eta_hull_alpha_scale_deg = 20;
params.lever_cf_base = 0.60;
params.lever_cf_gain_alpha = 0.08;
params.lever_cf_gain_lambda = 0.02;
params.lever_cf_min = 0.55;
params.lever_cf_max = 0.70;
params.eta_fin_q0 = 0.92;
params.eta_fin_q_alpha = 0.18;
params.eta_fin_q_x = 0.10;
params.eta_fin_q_lambda = 0.03;
params.eta_fin_q_min = 0.60;
params.eta_fin_cf0 = 0.80;
params.eta_fin_cf_alpha = 0.22;
params.eta_fin_cf_x = 0.12;
params.eta_fin_cf_lambda = 0.03;
params.eta_fin_cf_min = 0.50;
params.cd_cf0_base = 0.28;
params.cd_cf0_lambda_gain = 0.40;
params.cd_cf0_re_gain = 0.03;
params.cd_cf0_min = 0.15;
params.cd_cf0_max = 0.50;
params.clmax_base = 1.05;
params.clmax_re_gain = 0.06;
params.clmax_tc_gain = 0.35;
params.fin_cd0_base = 0.010;
params.fin_cd0_tc_gain = 0.020;
params.fin_cd0_re_gain = 0.0015;
params.fin_cf_cd_base = 1.10;
params.fin_cf_cd_tc_gain = 0.30;
params.fin_cf_cd_re_gain = 0.03;
end

function geom = compute_hull_geometry(x, r)
NS = numel(x);
L = max(x) - min(x);
d = 2*max(r);
Vol = 0.0; Swet = 0.0; I1 = 0.0; I3 = 0.0; J1 = 0.0; J2 = 0.0;
for i = 1:NS-1
    dx = x(i+1)-x(i);
    Vol = Vol + pi*0.5*(r(i)^2 + r(i+1)^2)*dx;
    I1 = I1 + 0.5*(r(i)^2 + r(i+1)^2)*dx;
    I3 = I3 + 0.5*(r(i)^2*x(i) + r(i+1)^2*x(i+1))*dx;
    J1 = J1 + 0.5*(r(i)^2 + r(i+1)^2)*dx;
    J2 = J2 + 0.5*(r(i)^2*x(i) + r(i+1)^2*x(i+1))*dx;
    drdx = (r(i+1)-r(i))/max(dx, eps);
    ds_i = 2*pi*r(i)*sqrt(1 + drdx^2)*dx;
    ds_ip1 = 2*pi*r(i+1)*sqrt(1 + drdx^2)*dx;
    Swet = Swet + 0.5*(ds_i + ds_ip1);
end
Sref = Vol^(2/3);
lambda = L / d;
IHAT1 = I1 / Vol;
IHAT3 = I3 / (Vol * L);
JHAT1 = J1 / Vol;
JHAT2 = J2 / (Vol * L);
x_CB = I3 / max(I1, eps);
lever_CB = x_CB / L;
Vol_ratio = Vol / (Sref * L);
A_cf_geom = J1 / Sref;
geom = struct('L',L,'d',d,'Vol',Vol,'Sref',Sref,'Swet',Swet,'lambda',lambda, ...
    'IHAT1',IHAT1,'IHAT3',IHAT3,'JHAT1',JHAT1,'JHAT2',JHAT2,'x_CB',x_CB, ...
    'lever_CB',lever_CB,'Vol_ratio',Vol_ratio,'A_cf_geom',A_cf_geom);
end

function plot_comparison_panel(ax, alpha_model, model_values, alpha_exp, exp_values, coeff_label, x_limits)
model_color = [0.00, 0.45, 0.74];
exp_color = [0.85, 0.33, 0.10];

plot(ax, alpha_model, model_values, '-', ...
    'LineWidth', 1.8, ...
    'Color', model_color, ...
    'DisplayName', 'Model');
hold(ax, 'on');

if ~isempty(alpha_exp)
    plot(ax, alpha_exp, exp_values, '--o', ...
        'LineWidth', 1.3, ...
        'MarkerSize', 6, ...
        'Color', exp_color, ...
        'MarkerFaceColor', exp_color, ...
        'DisplayName', 'Experimental');
end

xlabel(ax, 'Angle of Attack (deg)');
ylabel(ax, coeff_label, 'Interpreter', 'tex');
xlim(ax, x_limits);
grid(ax, 'on');
box(ax, 'on');
legend(ax, 'Location', 'best');
end

function Cf = skin_friction_cf(Re)
Re = max(Re, 1e5);
Cf = 0.455 / (log10(Re))^2.58;
end

function cd0 = hull_crossflow_cd0(lambda, Re_cross, params)
% Fineness-ratio-based cross-flow coefficient (Wingfoot-style polynomial)
gamma_f = 0.5088 + 0.0275*lambda - 0.001011*lambda^2;
log_Re_c = log10(max(Re_cross, 1e4));
cd0_clean = 0.29 * gamma_f;
cd0 = cd0_clean * (1.0 - params.cd_cf0_re_gain*(log_Re_c - 5.0));
cd0 = max(params.cd_cf0_min, min(params.cd_cf0_max, cd0));
end

function eta = eta_hull_moment(alpha, lambda, Re_full, params)
alpha_s = params.eta_hull_alpha_scale_deg*pi/180;
Re_term = 1.0 - 0.015*(log10(max(Re_full,1e5)) - 6.0);
lambda_term = 1.0 + 0.03*(lambda - 6.0)/6.0;
eta = 1.0 - params.eta_hull_moment_drop * tanh(abs(alpha)/alpha_s) * Re_term / lambda_term;
eta = max(0.60, min(1.00, eta));
end

function eta = eta_hull_force(alpha, lambda, Re_full, params)
alpha_s = (params.eta_hull_alpha_scale_deg+5)*pi/180;
Re_term = 1.0 - 0.010*(log10(max(Re_full,1e5)) - 6.0);
lambda_term = 1.0 + 0.02*(lambda - 6.0)/6.0;
eta = 1.0 - params.eta_hull_force_drop * tanh(abs(alpha)/alpha_s) * Re_term / lambda_term;
eta = max(0.85, min(1.00, eta));
end

function lever = hull_crossflow_cp(alpha, lambda, params)
lever = params.lever_cf_base + params.lever_cf_gain_alpha * tanh(abs(alpha)/(20*pi/180)) + params.lever_cf_gain_lambda/lambda;
lever = max(params.lever_cf_min, min(params.lever_cf_max, lever));
end

function val = fin_clmax(Re_fin, tc, params)
val = params.clmax_base + params.clmax_re_gain*(log10(max(Re_fin,1e5)) - 5.5) + params.clmax_tc_gain*(tc - 0.10);
val = max(0.9, min(1.35, val));
end

function val = fin_cd0(Re_fin, tc, params)
val = params.fin_cd0_base + params.fin_cd0_tc_gain*(tc - 0.10) - params.fin_cd0_re_gain*(log10(max(Re_fin,1e5)) - 5.5);
val = max(0.006, min(0.020, val));
end

function val = fin_crossflow_cd(tc, Re_fin, params)
val = params.fin_cf_cd_base*(1 - params.fin_cf_cd_tc_gain*tc) * (1 - params.fin_cf_cd_re_gain*(log10(max(Re_fin,1e5)) - 5.5));
val = max(0.85, min(1.20, val));
end

function eta = eta_fin_q(alpha, x_over_L, lambda, Re_full, params)
alpha_term = params.eta_fin_q_alpha * abs(alpha)/(pi/4);
x_term = params.eta_fin_q_x * max(0, x_over_L - 0.75)/0.20;
lambda_term = params.eta_fin_q_lambda / lambda;
Re_term = 0.02*(log10(max(Re_full,1e5)) - 6.0);
eta = params.eta_fin_q0 - alpha_term - x_term + lambda_term + Re_term;
eta = max(params.eta_fin_q_min, min(1.00, eta));
end

function eta = eta_fin_cf(alpha, x_over_L, lambda, Re_full, params)
alpha_term = params.eta_fin_cf_alpha * abs(alpha)/(pi/4);
x_term = params.eta_fin_cf_x * max(0, x_over_L - 0.75)/0.20;
lambda_term = params.eta_fin_cf_lambda / lambda;
Re_term = 0.02*(log10(max(Re_full,1e5)) - 6.0);
eta = params.eta_fin_cf0 - alpha_term - x_term + lambda_term + Re_term;
eta = max(params.eta_fin_cf_min, min(1.00, eta));
end


function cd = cylinder_cd(ReD)
ReD = max(ReD, 1e3);
if ReD < 1e4
    cd = 1.50;
elseif ReD < 1e5
    cd = 1.40;
elseif ReD < 3e5
    cd = 1.20;
else
    cd = 0.70;
end

end
