function [t, V_out] = TenTusscher2mod_batch(HT, STOPTIME, CT_vec, phases_mod, HR, ISO, N_beats)
% TENTUSSCHER2MOD_BATCH Vectorized Ten Tusscher 2 (2006) model with pacing.
% Integrates N independent cells (varying CT and phase modifiers) in a
% single vectorized pass and records ONLY the last beat.
%
% INPUTS:
%   HT         : Integration time step [ms] (e.g., 0.1)
%   STOPTIME   : Recorded duration of the final beat [ms] (e.g., 800)
%   CT_vec     : [N x 1] cell types (1=Epicardial, 2=Mid-myocardial, 3=Endocardial)
%   phases_mod : [N x 3] or [1 x 3] current multipliers [phase1_Ito, phase2_ICaL, phase3_IKrIKs]
%   HR         : Heart rate [bpm] (default: 75)
%   ISO        : Beta-adrenergic stimulation in [0, 1] (default: 0)
%   N_beats    : Number of pacing beats for restitution (default: 10)
%
% OUTPUTS:
%   t          : [M x 1] time vector of the last beat [ms]
%   V_out      : [N x M] membrane potentials of the last beat [mV]

    if nargin < 5 || isempty(HR),      HR = 75;     end
    if nargin < 6 || isempty(ISO),     ISO = 0;     end
    if nargin < 7 || isempty(N_beats), N_beats = 10; end

    CT_vec = CT_vec(:);
    N = numel(CT_vec);

    if size(phases_mod, 1) == 1 && N > 1
        phases_mod = repmat(phases_mod, N, 1);
    end
    phase1_I_mod = phases_mod(:, 1);
    phase2_I_mod = phases_mod(:, 2);
    phase3_I_mod = phases_mod(:, 3);

    is_epi   = (CT_vec == 1);
    is_mid   = (CT_vec == 2);
    is_endo  = (CT_vec == 3);
    not_endo = ~is_endo;
    has_endo     = any(is_endo);
    has_non_endo = any(not_endo);

    %% Beta-adrenergic parameters (Gong / Zhang et al.)
    beta_GCal         = 1 + (1.9 - 1) * ISO;
    beta_f_shift_ICal = 8 * ISO;
    beta_d_shift_ICal = 12 * ISO;
    beta_GKs          = 1 + (8 - 1) * ISO;
    beta_GNa          = 1 + (2.7 - 1) * ISO;
    beta_h_INa_shift  = 5 * ISO;
    beta_kNai         = 1 + (0.7 - 1) * ISO;
    Irel_beta         = 1 + (2.5 - 1) * ISO;
    Iup_scale         = 1 + (0.54 - 1) * ISO;
    IKs_beta_shift    = 10 * ISO;
    IpK_beta          = 1 + (2 - 1) * ISO;

    %% Electrophysiological constants
    Ko  = 5.4;
    Cao = 2.0;
    Nao = 140.0;
    Nao3 = Nao^3;

    Vc  = 0.016404;
    Vsr = 0.001094;
    Vss = 0.00005468;
    Capacitance = 0.185;

    Bufc   = 0.2;   Kbufc  = 0.001;
    Bufsr  = 10.0;  Kbufsr = 0.3;
    Bufss  = 0.4;   Kbufss = 0.00025;

    Vmaxup = 0.000425; Kup = 0.00025;
    Vrel   = 0.102;
    k1_    = 0.15;  k2_ = 0.045; k3 = 0.06; k4 = 0.005;
    EC     = 1.5;   maxsr = 2.5; minsr = 1.0;
    Vleak  = 0.00036;
    Vxfer  = 0.0038;

    R = 8314.472;
    F = 96485.3415;
    T = 310;
    RTonF     = R * T / F;
    inv_RTonF = 1 / RTonF;

    %% Cell-type-specific maximal conductances [N x 1]
    GKr = 0.046 * ones(N, 1);
    GKr(is_epi) = 0.046 * 1.3;
    GKr(is_mid) = 0.046 * 0.8;

    GK1 = 0.1908 * ones(N, 1);
    GK1(is_epi) = 0.1908 * 1.2;
    GK1(is_mid) = 0.1908 * 1.3;

    GKs = 0.392 * beta_GKs * ones(N, 1);
    GKs(is_mid) = 0.098 * beta_GKs;

    Gto = 0.294 * ones(N, 1);
    Gto(is_endo) = 0.073;

    GNaL = 0.0075 * ones(N, 1);
    GNaL(is_epi) = 0.0075 * 0.6;

    GNa   = 75 * beta_GNa;
    GbNa  = 0.00029;
    KmK   = 1.0;
    KmNa  = 40.0 * beta_kNai;
    knak  = 2.724;
    pKNa  = 0.03;
    GCaL  = 0.0000398 * beta_GCal;
    GbCa  = 0.000592;
    knaca = 1000;
    KmNai = 87.5;
    KmCa  = 1.38;
    ksat  = 0.1;
    n_ncx = 0.35;
    GpCa  = 0.1238;
    KpCa  = 0.0005;
    GpK   = 0.0146;

    %% Precomputed loop-invariant terms
    sqrt_Ko    = sqrt(Ko);
    GKr_eff    = GKr .* phase3_I_mod * sqrt(Ko / 5.4);
    GKs_eff    = GKs .* phase3_I_mod;
    Gto_eff    = Gto .* phase1_I_mod;
    GCaL_eff   = GCaL * phase2_I_mod * (2 * F);
    GK1_eff    = GK1 * sqrt_Ko;
    IpK_eff    = GpK * IpK_beta;
    Vrel_eff   = Vrel * Irel_beta;

    naca_const = knaca / (KmNai^3 + Nao3) / (KmCa + Cao);
    nak_const  = knak * (Ko / (Ko + KmK));

    cap_invVcF   = Capacitance / (Vc * F);
    cap_invVcF2  = cap_invVcF * 0.5;
    cap_invVssF2 = Capacitance / (2 * Vss * F);
    Vc_over_Vss  = Vc / Vss;
    Vsr_over_Vss = Vsr / Vss;
    Vsr_over_Vc  = Vsr / Vc;
    exp_HL       = exp(-HT / 200.0);

    A_H_f = 0.99;
    A_H_s = 1.0 - A_H_f;

    %% Pacing protocol and recording window
    BCL = 60000 / HR;
    last_beat_start = (N_beats - 1) * BCL;

    step_save_start = max(1, ceil(last_beat_start / HT));
    step_save_end   = floor((last_beat_start + STOPTIME) / HT);
    n_steps         = step_save_end;
    n_save          = step_save_end - step_save_start + 1;

    Stim_I   = -52;
    Stim_T   = 1;
    Stim_Int = [1, ones(1, N_beats - 1) * BCL];

    Istim = zeros(n_steps + ceil(Stim_T / HT) + 2, 1);
    pulseStart = 1;
    for pulseNr = 1:N_beats
        pulseStart = pulseStart + ceil(Stim_Int(pulseNr) / HT);
        pulseStop  = pulseStart + floor(Stim_T / HT);
        Istim(pulseStart:pulseStop) = Stim_I;
    end

    %% Initial conditions [N x 1]
    svolt  = -86.2   * ones(N, 1);
    Cai    = 0.00007 * ones(N, 1);
    CaSR   = 1.3     * ones(N, 1);
    CaSS   = 0.0007  * ones(N, 1);
    Nai    = 7.67    * ones(N, 1);
    Ki     = 138.3   * ones(N, 1);

    rkr    = zeros(N, 1);
    xr     = ones(N, 1);
    sxs    = zeros(N, 1);
    sr     = zeros(N, 1);
    ss     = ones(N, 1);
    sd     = zeros(N, 1);
    sf     = ones(N, 1);
    sf2    = ones(N, 1);
    sfcass = ones(N, 1);
    sRR    = ones(N, 1);
    xrs    = 0.5  * ones(N, 1);
    xrf    = zeros(N, 1);
    rk1    = 0.5  * ones(N, 1);
    xk1    = 0.5  * ones(N, 1);
    shf    = 0.75 * ones(N, 1);
    shs    = 0.75 * ones(N, 1);
    sj     = 0.75 * ones(N, 1);
    smL    = zeros(N, 1);
    shL    = ones(N, 1);
    sm     = zeros(N, 1);

    S_Inf  = zeros(N, 1);
    Tau_S  = zeros(N, 1);

    % Column-major output allocation: V_out(:, k) is contiguous in memory
    V_out = zeros(N, n_save);
    t     = ((step_save_start:step_save_end)' * HT) - last_beat_start;

    report_interval = max(1, floor(n_steps / 100));
    progress_label  = sprintf('Solving ODEs (%d cells)', N);

    %% Main vectorized integration loop
    for step = 1:n_steps
        if step == 1 || mod(step, report_interval) == 0 || step == n_steps
            printProgress(step, n_steps, progress_label);
        end

        % Reversal potentials
        EK  = RTonF * log(Ko ./ Ki);
        ENa = RTonF * log(Nao ./ Nai);
        EKs = RTonF * log((Ko + pKNa * Nao) ./ (Ki + pKNa * Nai));
        ECa = 0.5 * RTonF * log(Cao ./ Cai);

        rec_iNaK = 1 ./ (1 + 0.1245 * exp(-0.1 * svolt * inv_RTonF) + ...
                             0.0353 * exp(-svolt * inv_RTonF));
        rec_ipK  = 1 ./ (1 + exp((25 - svolt) / 5.98));
        sh       = A_H_f * shf + A_H_s * shs;

        % Ion currents
        v_minus_EK  = svolt - EK;
        v_minus_ENa = svolt - ENa;

        INa  = GNa * (sm.^3) .* sh .* sj .* v_minus_ENa;
        INaL = GNaL .* v_minus_ENa .* smL .* shL;

        svolt_etc = 2 * (svolt - 15) * inv_RTonF;
        exp_etc   = exp(svolt_etc);
        ratio_etc = svolt_etc ./ (exp_etc - 1);
        near_zero = abs(svolt_etc) < 1e-6;
        if any(near_zero)
            ratio_etc(near_zero) = 1.0;
        end
        ICaL = GCaL_eff .* sd .* sf .* sf2 .* sfcass .* ratio_etc .* ...
               (0.25 * exp_etc .* CaSS - Cao);

        Ito = Gto_eff .* sr .* ss .* v_minus_EK;
        IKr = GKr_eff .* xr .* rkr .* v_minus_EK;
        IKs = GKs_eff .* (sxs.^2) .* (svolt - EKs);
        IK1 = GK1_eff .* rk1 .* xk1 .* v_minus_EK;

        exp_ncx_m1 = exp((n_ncx - 1) * svolt * inv_RTonF);
        INaCa = (naca_const ./ (1 + ksat * exp_ncx_m1)) .* ...
                (exp(n_ncx * svolt * inv_RTonF) .* (Nai.^3) * Cao - ...
                 exp_ncx_m1 .* (Nao3 * 2.5 * Cai));

        INaK = nak_const * (Nai ./ (Nai + KmNa)) .* rec_iNaK;
        IpCa = GpCa * Cai ./ (KpCa + Cai);
        IpK  = IpK_eff * rec_ipK .* v_minus_EK;
        IbNa = GbNa * v_minus_ENa;
        IbCa = GbCa * (svolt - ECa);

        Istim_now = Istim(step);
        sItot = IKr + IKs + IK1 + Ito + INa + INaL + IbNa + ...
                ICaL + IbCa + INaK + INaCa + IpCa + IpK + Istim_now;

        % Intracellular calcium dynamics
        kCaSR    = maxsr - (maxsr - minsr) ./ (1 + (EC ./ CaSR).^2);
        k1       = k1_ ./ kCaSR;
        k2       = k2_ .* kCaSR;
        sRR      = sRR + HT * (k4 * (1 - sRR) - k2 .* CaSS .* sRR);
        k1_CaSS2 = k1 .* (CaSS.^2);
        sOO      = k1_CaSS2 .* sRR ./ (k3 + k1_CaSS2);

        Irel  = Vrel_eff * sOO .* (CaSR - CaSS);
        Ileak = Vleak * (CaSR - Cai);
        Iup   = Vmaxup ./ ((1 + (Kup ./ Cai).^2) * Iup_scale);
        Ixfer = Vxfer * (CaSS - Cai);

        CaCSQN = Bufsr * CaSR ./ (CaSR + Kbufsr);
        dCaSR  = HT * (Iup - Irel - Ileak);
        bjsr   = Bufsr - CaCSQN - dCaSR - CaSR + Kbufsr;
        cjsr   = Kbufsr * (CaCSQN + dCaSR + CaSR);
        CaSR   = (sqrt(bjsr.^2 + 4 * cjsr) - bjsr) * 0.5;

        CaSSBuf = Bufss * CaSS ./ (CaSS + Kbufss);
        dCaSS   = HT * (-Ixfer * Vc_over_Vss + Irel * Vsr_over_Vss - ICaL * cap_invVssF2);
        bcss    = Bufss - CaSSBuf - dCaSS - CaSS + Kbufss;
        ccss    = Kbufss * (CaSSBuf + dCaSS + CaSS);
        CaSS    = min((sqrt(bcss.^2 + 4 * ccss) - bcss) * 0.5, 0.025);

        CaBuf = Bufc * Cai ./ (Kbufc + Cai);
        dCai  = HT * (-(IbCa + IpCa - 2 * INaCa) * cap_invVcF2 - ...
                      (Iup - Ileak) * Vsr_over_Vc + Ixfer);
        bc    = Bufc - CaBuf - dCai - Cai + Kbufc;
        cc    = Kbufc * (CaBuf + dCai + Cai);
        Cai   = (sqrt(bc.^2 + 4 * cc) - bc) * 0.5;

        Nai = Nai - HT * (INa + INaL + IbNa + 3 * INaK + 3 * INaCa) * cap_invVcF;
        Ki  = Ki  - HT * (Istim_now + IK1 + Ito + IKr + IKs - 2 * INaK + IpK) * cap_invVcF;

        % Gating steady-states and time constants
        M_Inf   = 1 ./ (1 + exp(-(svolt + 39.57) / 9.871));
        Tau_M   = 1 ./ (6.765 * exp((svolt + 11.64) / 34.77) + ...
                        8.552 * exp(-(svolt + 77.42) / 5.955));
        H_Inf   = 1 ./ (1 + exp((svolt + 82.90 + beta_h_INa_shift) / 6.086));
        Tau_H_f = 1 ./ (1.432e-5 * exp(-(svolt + 1.196) / 6.285) + ...
                        6.149 * exp((svolt + 0.5096) / 20.27));
        Tau_H_s = 1 ./ (0.009794 * exp(-(svolt + 17.95) / 28.05) + ...
                        0.3343 * exp((svolt + 5.730) / 56.66));
        Tau_J   = 2.038 + 1 ./ (0.02136 * exp(-(svolt + 100.6) / 8.281) + ...
                                0.3052 * exp((svolt + 0.9941) / 38.45));

        ML_Inf  = 1 ./ (1 + exp(-(svolt + 42.85) / 5.264));
        HL_Inf  = 1 ./ (1 + exp((svolt + 87.61) / 7.488));

        xrss = 1 ./ (1 + exp(-(svolt + 8.337) / 6.789));
        txrf = 12.98 + 1 ./ (0.3652 * exp((svolt - 31.66) / 3.869) + ...
                             4.123e-5 * exp(-(svolt - 47.78) / 20.38));
        txrs = 1.865 + 1 ./ (0.06629 * exp((svolt - 34.70) / 7.355) + ...
                             1.128e-5 * exp(-(svolt - 29.74) / 25.94));
        Axrf = 1 ./ (1 + exp((svolt + 54.81) / 38.21));
        xr   = Axrf .* xrf + (1 - Axrf) .* xrs;
        rkr  = (1 ./ (1 + exp((svolt + 55.0) / 75.0))) .* ...
               (1 ./ (1 + exp((svolt - 10.0) / 30.0)));

        xk1ss = 1 ./ (1 + exp(-(svolt + 2.5538 * Ko + 144.59) / (1.5692 * Ko + 3.8115)));
        txk1  = 122.2 ./ (exp(-(svolt + 127.2) / 20.36) + exp((svolt + 236.8) / 69.33));
        rk1   = 1 ./ (1 + exp((svolt + 105.8 - 2.6 * Ko) / 9.493));

        Xs_Inf = 1 ./ (1 + exp((-5 - svolt) / 14));
        Axs    = 1400 ./ sqrt(1 + exp((5 - svolt) / 6));
        Bxs    = 1 ./ (1 + exp((svolt - 35) / 15));
        if ISO ~= 0
            Axs_beta = 1400 ./ sqrt(1 + exp((5 - svolt + IKs_beta_shift) / 6));
            Bxs_beta = 1 ./ (1 + exp((svolt - 35 + IKs_beta_shift) / 15));
            Tau_Xs   = ((-1.75) * Axs_beta .* Bxs_beta + 80) * ISO + 2.75 * Axs .* Bxs + 80;
        else
            Tau_Xs   = 2.75 * Axs .* Bxs + 80;
        end

        R_Inf = 1 ./ (1 + exp((20 - svolt) / 6));
        Tau_R = 9.5 * exp(-((svolt + 40).^2) / 1800) + 0.8;

        if has_non_endo
            v_ne = svolt(not_endo);
            S_Inf(not_endo) = 1 ./ (1 + exp((v_ne + 20) / 5));
            Tau_S(not_endo) = 85 * exp(-((v_ne + 45).^2) / 320) + ...
                              5 ./ (1 + exp((v_ne - 20) / 5)) + 3;
        end
        if has_endo
            v_e = svolt(is_endo);
            S_Inf(is_endo) = 1 ./ (1 + exp((v_e + 28) / 5));
            Tau_S(is_endo) = 1000 * exp(-((v_e + 67).^2) / 1000) + 8;
        end

        D_Inf = 1 ./ (1 + exp((-8 - svolt - beta_d_shift_ICal) / 7.5));
        Tau_D = (1.4 ./ (1 + exp((-35 - svolt) / 13)) + 0.25) .* ...
                (1.4 ./ (1 + exp((svolt + 5) / 5))) .* ...
                (1 ./ (1 + exp((50 - svolt) / 20)));

        F_Inf = 1 ./ (1 + exp((svolt + 20 + beta_f_shift_ICal) / 7));
        Tau_F = 1102.5 * exp(-((svolt + 27).^2) / 225) + ...
                200 ./ (1 + exp((20.6 - svolt) / 10)) + ...
                180 ./ (1 + exp((svolt + 30) / 10)) + 20;

        F2_Inf = 0.67 ./ (1 + exp((svolt + 35 + beta_f_shift_ICal) / 7)) + 0.33;
        Tau_F2 = 600 * exp(-((svolt + 25).^2) / 170) + ...
                 16 ./ (1 + exp((svolt + 30) / 10));

        CaSS2_400 = 400 * (CaSS.^2);
        FCaSS_Inf = 0.6 ./ (1 + CaSS2_400) + 0.4;
        Tau_FCaSS = 80  ./ (1 + CaSS2_400) + 2;

        % Rush-Larsen gate updates (fixed xrf bug: uses xrf instead of xrs)
        sm     = M_Inf     - (M_Inf     - sm)     .* exp(-HT ./ Tau_M);
        sj     = H_Inf     - (H_Inf     - sj)     .* exp(-HT ./ Tau_J);
        shs    = H_Inf     - (H_Inf     - shs)    .* exp(-HT ./ Tau_H_s);
        shf    = H_Inf     - (H_Inf     - shf)    .* exp(-HT ./ Tau_H_f);
        smL    = ML_Inf    - (ML_Inf    - smL)    .* exp(-HT ./ Tau_M);
        shL    = HL_Inf    - (HL_Inf    - shL)    *  exp_HL;
        xrs    = xrss      - (xrss      - xrs)    .* exp(-HT ./ txrs);
        xrf    = xrss      - (xrss      - xrf)    .* exp(-HT ./ txrf);
        xk1    = xk1ss     - (xk1ss     - xk1)    .* exp(-HT ./ txk1);
        sxs    = Xs_Inf    - (Xs_Inf    - sxs)    .* exp(-HT ./ Tau_Xs);
        ss     = S_Inf     - (S_Inf     - ss)     .* exp(-HT ./ Tau_S);
        sr     = R_Inf     - (R_Inf     - sr)     .* exp(-HT ./ Tau_R);
        sd     = D_Inf     - (D_Inf     - sd)     .* exp(-HT ./ Tau_D);
        sf     = F_Inf     - (F_Inf     - sf)     .* exp(-HT ./ Tau_F);
        sf2    = F2_Inf    - (F2_Inf    - sf2)    .* exp(-HT ./ Tau_F2);
        sfcass = FCaSS_Inf - (FCaSS_Inf - sfcass) .* exp(-HT ./ Tau_FCaSS);

        % Forward Euler voltage update
        svolt = svolt - HT * sItot;

        if step >= step_save_start
            V_out(:, step - step_save_start + 1) = svolt;
        end
    end
end