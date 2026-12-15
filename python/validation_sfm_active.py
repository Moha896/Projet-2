import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


# Rotation nominale R_bc (colonnes : x_c, y_c, z_c exprimés dans R_b)
R_BC = np.array([
    [0.0, 0.0, 1.0],
    [-1.0, 0.0, 0.0],
    [0.0, -1.0, 0.0],
], dtype=float)

T_BC = np.array([0.08, 0.0, 0.01], dtype=float)
H_MAX = 0.005
SIGMA_MIN_OBS = 1e-8   # valeur par défaut dans obs_spica.m
SIGMA_MIN_ROS = 1e-3   # plancher indiqué dans la fiche ROS 2 sfm_active
CHI_MIN = 1e-3
CHI_MAX = 25.0
S_COORD_MAX = 5.0


# ============================================================
# 1. Cinématique caméra (repère optique R_c)
# ============================================================

def cam_sys(q, v_c, omega_c):
    x, y, chi = np.asarray(q, dtype=float)
    vx, vy, vz = np.asarray(v_c, dtype=float)
    wx, wy, wz = np.asarray(omega_c, dtype=float)

    Lw = np.array([
        [x * y, -(1.0 + x * x), y],
        [1.0 + y * y, -x * y, -x]
    ], dtype=float)

    Om = np.array([x * vz - vx, y * vz - vy], dtype=float)
    ds = Lw @ np.array([wx, wy, wz], dtype=float) + Om * chi
    dchi = vz * chi * chi + (y * wx - x * wy) * chi

    return np.array([ds[0], ds[1], dchi], dtype=float)


# ============================================================
# 2. Observateur SPICA (aligné sur obs_spica.m)
# ============================================================

def obs_spica_rhs(qhat, v_c, omega_c, y_meas, k=10.0, mode="paper",
                  d2=None, ell=1.0, sfloor=SIGMA_MIN_OBS):
    qhat = np.asarray(qhat, dtype=float)
    sh, chihat = qhat[:2], float(np.clip(qhat[2], 1e-4, 100.0))
    y_meas = np.asarray(y_meas, dtype=float)

    if mode == "reference":
        s = sh
    elif mode in ("paper", "refH", "const"):
        s = y_meas
    else:
        raise ValueError("mode doit être paper, reference, refH ou const")

    x, y = s
    vx, vy, vz = np.asarray(v_c, dtype=float)
    wx, wy, wz = np.asarray(omega_c, dtype=float)

    Om = np.array([x * vz - vx, y * vz - vy], dtype=float)
    sigma_raw = float(np.linalg.norm(Om))
    sigma = max(sigma_raw, float(sfloor))

    Lw = np.array([
        [x * y, -(1.0 + x * x), y],
        [1.0 + y * y, -x * y, -x]
    ], dtype=float)

    fm = Lw @ np.array([wx, wy, wz], dtype=float)
    fu = vz * chihat * chihat + (y * wx - x * wy) * chihat
    D1 = 2.0 * np.sqrt(k) * sigma

    if mode == "paper":
        D2 = D1 if (d2 is None or float(d2) == 0.0) else float(d2)
        V = np.array([
            [Om[0], -Om[1]],
            [Om[1], Om[0]]
        ], dtype=float) / sigma
        H = V @ np.diag([D1, D2]) @ V.T
    elif mode in ("reference", "refH"):
        V = np.array([
            [Om[0], -Om[1]],
            [Om[1], Om[0]]
        ], dtype=float) / (sigma * sigma)
        H = V @ (D1 * np.eye(2)) @ V.T
    else:
        H = float(ell) * np.eye(2)

    xi = y_meas - sh
    dsh = fm + Om * chihat + H @ xi
    dchi = fu + k * float(Om @ xi)

    return np.array([dsh[0], dsh[1], dchi], dtype=float), float(sigma_raw ** 2), float(D1)


# ============================================================
# 3. Outils numériques & transformations de repères
# ============================================================

def interp_vec(tq, t, arr):
    arr = np.asarray(arr, dtype=float)
    if arr.ndim == 1:
        return np.interp(tq, t, arr)
    if np.isscalar(tq):
        return np.array([np.interp(tq, t, arr[:, j]) for j in range(arr.shape[1])], dtype=float)
    return np.column_stack([np.interp(tq, t, arr[:, j]) for j in range(arr.shape[1])])


def rk4_step(fun, t, q, h):
    k1 = fun(t, q)
    k2 = fun(t + 0.5 * h, q + 0.5 * h * k1)
    k3 = fun(t + 0.5 * h, q + 0.5 * h * k2)
    k4 = fun(t + h, q + h * k3)
    return q + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def body_to_camera(v_b, w_b, t_bc=T_BC, r_bc=R_BC):
    v_b = np.asarray(v_b, dtype=float)
    w_b = np.asarray(w_b, dtype=float)
    t_bc = np.asarray(t_bc, dtype=float)
    r_bc = np.asarray(r_bc, dtype=float)

    v_camera_origin_b = v_b + np.cross(w_b, t_bc)

    if v_b.ndim == 1:
        return r_bc.T @ v_camera_origin_b, r_bc.T @ w_b

    return (
        (r_bc.T @ v_camera_origin_b.T).T,
        (r_bc.T @ w_b.T).T
    )


def camera_to_body_velocity(v_c, w_b, t_bc=T_BC, r_bc=R_BC):
    v_c = np.asarray(v_c, dtype=float)
    w_b = np.asarray(w_b, dtype=float)
    t_bc = np.asarray(t_bc, dtype=float)
    r_bc = np.asarray(r_bc, dtype=float)

    if v_c.ndim == 1:
        return (r_bc @ v_c) - np.cross(w_b, t_bc)
    return ((r_bc @ v_c.T).T) - np.cross(w_b, t_bc)


# ============================================================
# 4. Vérification & export non destructif des données CSV
# ============================================================

def _compare_yaw_rate_10hz(df, t, yaw_unwrapped, wz_prov):
    if "telem_tick_10hz" in df.columns:
        ticks = df["telem_tick_10hz"].to_numpy()
        idx_10hz = np.where(np.diff(ticks) != 0)[0] + 1
    else:
        idx_10hz = np.where(np.abs(np.diff(yaw_unwrapped)) > 1e-12)[0] + 1

    t_10 = t[idx_10hz]
    y_10 = yaw_unwrapped[idx_10hz]
    dt_10 = np.diff(t_10)
    valid_dt = dt_10 > 1e-9
    if not np.any(valid_dt):
        return np.nan, np.nan, int(len(idx_10hz))

    wz_10_diff = np.diff(y_10)[valid_dt] / dt_10[valid_dt]
    wz_10_prov = wz_prov[idx_10hz[1:]][valid_dt]
    diff = wz_10_diff - wz_10_prov
    rmse_10hz = float(np.sqrt(np.mean(diff ** 2)))
    corr_10hz = (
        float(np.corrcoef(wz_10_diff, wz_10_prov)[0, 1])
        if np.std(wz_10_diff) > 0 and np.std(wz_10_prov) > 0
        else np.nan
    )
    return rmse_10hz, corr_10hz, int(len(idx_10hz))


def validate_and_export_jeu_b_csv(df, t, out_csv_path):
    if "t_s" not in df.columns:
        raise ValueError("Colonne 't_s' absente du CSV.")
    if len(t) < 2 or np.any(np.diff(t) <= 0):
        raise ValueError("Les horodatages 't_s' doivent être strictement croissants.")

    required_b = ["vx_Rb_B_10hz", "vy_Rb_B_10hz", "vz_Rb_B_10hz", "yaw_B_10hz", "wz_att_deriv_B_10hz"]
    missing_b = [c for c in required_b if c not in df.columns]
    if missing_b:
        raise ValueError(f"Colonnes jeu B manquantes : {missing_b}")

    dt = np.diff(t)
    dt_mean = float(np.mean(dt))
    dt_std = float(np.std(dt))

    b_sub = df[required_b].to_numpy(float)
    n_nan = int(np.isnan(b_sub).sum())
    n_inf = int(np.isinf(b_sub).sum())

    yaw = df["yaw_B_10hz"].to_numpy(float)
    yaw_unwrapped = np.unwrap(yaw)
    wz_prov = df["wz_att_deriv_B_10hz"].to_numpy(float)
    wz_num_50hz = np.gradient(yaw_unwrapped, t)
    rmse_wz_50hz = float(np.sqrt(np.mean((wz_num_50hz - wz_prov) ** 2)))
    corr_wz_50hz = (
        float(np.corrcoef(wz_num_50hz, wz_prov)[0, 1])
        if np.std(wz_num_50hz) > 0 and np.std(wz_prov) > 0
        else np.nan
    )
    rmse_wz_10hz, corr_wz_10hz, n_ticks_10hz = _compare_yaw_rate_10hz(df, t, yaw_unwrapped, wz_prov)

    has_wx_b = "wx_B_10hz" in df.columns or "wx_att_deriv_B_10hz" in df.columns
    has_wy_b = "wy_B_10hz" in df.columns or "wy_att_deriv_B_10hz" in df.columns
    has_roll_b = "roll_B_10hz" in df.columns
    has_pitch_b = "pitch_B_10hz" in df.columns
    validation_3_axes_complete = bool(has_wx_b and has_wy_b)

    out_path = Path(out_csv_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df_out = df.copy()
    df_out["yaw_B_unwrapped_rad"] = yaw_unwrapped
    df_out["wz_num_50hz_rad_s"] = wz_num_50hz
    df_out["jeu_B_wx_disponible"] = bool(has_wx_b)
    df_out["jeu_B_wy_disponible"] = bool(has_wy_b)
    df_out["jeu_B_roll_pitch_disponibles"] = bool(has_roll_b and has_pitch_b)
    df_out["jeu_B_validation_3_axes_complete"] = validation_3_axes_complete
    df_out.to_csv(out_path, index=False)

    return {
        "fichier_sortie_csv": str(out_path),
        "n_echantillons": int(len(t)),
        "duree_s": float(t[-1] - t[0]),
        "dt_moyen_s": dt_mean,
        "dt_ecart_type_s": dt_std,
        "n_nan_jeu_B": n_nan,
        "n_inf_jeu_B": n_inf,
        "n_ticks_10hz_detectes": n_ticks_10hz,
        "rmse_wz_10hz_vs_fourni_rad_s": rmse_wz_10hz,
        "corr_wz_10hz_vs_fourni": corr_wz_10hz,
        "rmse_wz_50hz_vs_fourni_rad_s": rmse_wz_50hz,
        "corr_wz_50hz_vs_fourni": corr_wz_50hz,
        "wx_B_disponible": bool(has_wx_b),
        "wy_B_disponible": bool(has_wy_b),
        "roll_pitch_B_disponibles": bool(has_roll_b and has_pitch_b),
        "validation_3_axes_complete": validation_3_axes_complete,
    }


# ============================================================
# 5. Rejeu hors ligne, excitation & critères d'évaluation
# ============================================================

def replay_observer(t, s_meas, v_b, w_b, z0, k, mode, d2=None,
                    ell=1.0, t_bc=T_BC, sfloor=SIGMA_MIN_OBS):

    t = np.asarray(t, dtype=float)
    s_meas = np.asarray(s_meas, dtype=float)
    v_b = np.asarray(v_b, dtype=float)
    w_b = np.asarray(w_b, dtype=float)

    if len(t) < 2:
        raise ValueError("Il faut au moins deux mesures.")

    if np.any(np.diff(t) <= 0):
        raise ValueError("Les temps doivent être strictement croissants.")

    if not np.all(np.isfinite(s_meas)):
        raise ValueError("Les mesures image contiennent des valeurs invalides.")

    if not np.isfinite(z0) or z0 <= 0:
        raise ValueError("La profondeur initiale z0 doit être positive.")

    v_c, w_c = body_to_camera(v_b, w_b, t_bc)

    n = len(t)

    qhat = np.full((n, 3), np.nan, dtype=float)
    sigma2 = np.full(n, np.nan, dtype=float)
    D1 = np.full(n, np.nan, dtype=float)

    qhat[0] = [s_meas[0, 0], s_meas[0, 1], 1.0 / z0]

    for i in range(n - 1):

        h = float(t[i + 1] - t[i])

        s0 = s_meas[i]
        s1 = s_meas[i + 1]

        v0 = v_c[i]
        v1 = v_c[i + 1]

        w0 = w_c[i]
        w1 = w_c[i + 1]

        n_sub = max(1, int(np.ceil(h / H_MAX)))

        if mode in ("reference", "refH"):

            Om = np.array([
                s0[0] * v0[2] - v0[0],
                s0[1] * v0[2] - v0[1]
            ])

            sig = max(
                float(sfloor),
                float(np.linalg.norm(Om))
            )

            n_sub = max(
                n_sub,
                int(np.ceil(h * 2.0 * np.sqrt(k) / sig))
            )

            n_sub = min(n_sub, 250)

        hs = h / n_sub
        q = qhat[i].copy()

        def rhs_local(alpha, state):

            sm = s0 + alpha * (s1 - s0)
            vv = v0 + alpha * (v1 - v0)
            ww = w0 + alpha * (w1 - w0)

            return obs_spica_rhs(
                state,
                vv,
                ww,
                sm,
                k,
                mode,
                d2,
                ell,
                sfloor
            )[0]

        for j in range(n_sub):

            alpha0 = j / n_sub
            alpha_mid = (j + 0.5) / n_sub
            alpha1 = (j + 1.0) / n_sub

            k1 = rhs_local(alpha0, q)
            k2 = rhs_local(alpha_mid, q + 0.5 * hs * k1)
            k3 = rhs_local(alpha_mid, q + 0.5 * hs * k2)
            k4 = rhs_local(alpha1, q + hs * k3)

            q = q + (hs / 6.0) * (
                k1 + 2.0 * k2 + 2.0 * k3 + k4
            )

            if not np.all(np.isfinite(q)):
                raise FloatingPointError(
                    f"Instabilité numérique : mode={mode}, "
                    f"échantillon={i}, sous-pas={j}."
                )

        qhat[i + 1] = q

    for i in range(n):

        _, sigma2[i], D1[i] = obs_spica_rhs(
            qhat[i],
            v_c[i],
            w_c[i],
            s_meas[i],
            k,
            mode,
            d2,
            ell,
            sfloor
        )

    return qhat, v_c, w_c, sigma2, D1


def safe_depth(chi):
    chi = np.asarray(chi, dtype=float)
    z = np.full(chi.shape, np.nan, dtype=float)
    valid = np.isfinite(chi) & (chi > 1e-9)
    z[valid] = 1.0 / chi[valid]
    return z


def metrics(t, zhat, chihat, zref, chiref):
    okz = np.isfinite(zhat) & np.isfinite(zref)
    okc = np.isfinite(chihat) & np.isfinite(chiref)

    ez = np.abs(zref[okz] - zhat[okz])
    ec = np.abs(chiref[okc] - chihat[okc])

    return {
        "n_valide_Z": int(okz.sum()),
        "MAE_Z_m": float(np.mean(ez)) if len(ez) else np.nan,
        "RMSE_Z_m": float(np.sqrt(np.mean(ez ** 2))) if len(ez) else np.nan,
        "MAE_chi_m-1": float(np.mean(ec)) if len(ec) else np.nan,
        "RMSE_chi_m-1": float(np.sqrt(np.mean(ec ** 2))) if len(ec) else np.nan,
        "erreur_Z_finale_m": float(
            abs(zref[np.where(okz)[0][-1]] - zhat[np.where(okz)[0][-1]])
        ) if np.any(okz) else np.nan,
    }


def angular_excitation(t, s, v_c, sfloor=SIGMA_MIN_ROS):
    x, y = s[:, 0], s[:, 1]
    vx, vy, vz = v_c[:, 0], v_c[:, 1], v_c[:, 2]

    Om = np.column_stack((x * vz - vx, y * vz - vy))
    sigma2 = np.sum(Om ** 2, axis=1)
    bound = (1.0 + x * x + y * y) * np.sum(v_c * v_c, axis=1)

    theta = np.unwrap(np.arctan2(Om[:, 1], Om[:, 0]))
    theta_dot = np.gradient(theta, t)
    theta_dot[sigma2 < sfloor ** 2] = np.nan

    return sigma2, bound, np.abs(theta_dot), np.sqrt(np.maximum(sigma2, 0.0))


def critical_ideal_response(t, err0, sigma0, k):
    eta0 = float(err0)
    sigma_tilde = float(np.sqrt(k) * float(sigma0))
    tau = t - t[0]
    eta = eta0 * (1.0 + sigma_tilde * tau) * np.exp(-sigma_tilde * tau)
    return eta, sigma_tilde


def evaluation_four_criteria(t, zhat, zref, sigma2, seuil=0.05,
                             sfloor=SIGMA_MIN_ROS, maintien_fin=True,
                             min_frac_excite=0.5):
    """
    Évalue les 4 critères exigés :
    1. Erreur relative de profondeur (moyenne et finale)
    2. Temps de réponse à 5 % (évite un 0.0 s artificiel si déjà dans la bande à t0)
    3. Erreur RMS après convergence (uniquement sur les échantillons post-convergence)
    4. Indicateur d'excitation spécifique à la méthode (sigma²) et distinction
       explicite entre convergence numérique et convergence théorique valide.
    """
    t = np.asarray(t, dtype=float)
    zhat = np.asarray(zhat, dtype=float)
    zref = np.asarray(zref, dtype=float)
    sig_all = np.asarray(sigma2, dtype=float)

    valid = np.isfinite(zhat) & np.isfinite(zref) & (np.abs(zref) > 1e-9) & np.isfinite(sig_all)
    valid_toute_periode = bool(np.all(valid))

    rel = np.full(len(t), np.nan, dtype=float)
    rel[valid] = np.abs(zhat[valid] - zref[valid]) / np.abs(zref[valid])
    good = valid & (rel <= seuil)

    t5 = np.nan
    idx_conv = None
    initialise_deja_converge = bool(valid_toute_periode and len(t) > 0 and good[0])

    if valid_toute_periode and len(t) > 0:
        if good[0] and ((not maintien_fin) or np.all(good)):
            t5 = 0.0
            idx_conv = 0
        else:
            start_search = 1 if good[0] else 0

            for i in range(start_search, len(t)):
                if not good[i]:
                    continue
                if (not maintien_fin) or np.all(good[i:]):
                    t5 = float(t[i] - t[0])
                    idx_conv = i
                    break

    rmse_post = np.nan
    if idx_conv is not None and valid_toute_periode:
        post = np.arange(len(t)) >= idx_conv
        rmse_post = float(np.sqrt(np.mean((zhat[post] - zref[post]) ** 2)))

    sig = sig_all[np.isfinite(sig_all)]
    sigma2_moy = float(np.mean(sig)) if len(sig) else np.nan
    sigma2_rms = float(np.sqrt(np.mean(sig ** 2))) if len(sig) else np.nan
    frac_faible = float(np.mean(sig < (float(sfloor) ** 2))) if len(sig) else np.nan
    frac_excite = float(1.0 - frac_faible) if np.isfinite(frac_faible) else np.nan

    convergence_numerique = bool(idx_conv is not None and valid_toute_periode)
    excitation_suffisante = bool(
        np.isfinite(frac_excite) and np.isfinite(sigma2_moy)
        and (frac_excite >= float(min_frac_excite)) and (sigma2_moy > float(sfloor) ** 2)
    )
    convergence_theorique_valide = bool(convergence_numerique and excitation_suffisante)

    return {
        "validite_toute_periode": valid_toute_periode,
        "initialise_deja_converge": initialise_deja_converge,
        "erreur_relative_profondeur_moyenne_pct": float(100.0 * np.nanmean(rel)) if np.any(np.isfinite(rel)) else np.nan,
        "erreur_relative_profondeur_finale_pct": float(
            100.0 * rel[np.where(np.isfinite(rel))[0][-1]]
        ) if np.any(np.isfinite(rel)) else np.nan,
        "temps_reponse_5pct_s": t5,
        "RMSE_apres_convergence_m": rmse_post,
        "convergence_5pct_atteinte": convergence_numerique,
        "convergence_numerique": convergence_numerique,
        "excitation_suffisante": excitation_suffisante,
        "convergence_theorique_valide": convergence_theorique_valide,
        "sigma2_moyenne_s-2": sigma2_moy,
        "sigma2_RMS_s-2": sigma2_rms,
        "fraction_temps_excitation_faible": frac_faible,
    }


# ============================================================
# 6. Loi active (ch03_run.m §C) et variante centrage vz
# ============================================================

def jacobian_sigma2_vc(x, y, v_c):
    vx, vy, vz = np.asarray(v_c, dtype=float)
    om1 = x * vz - vx
    om2 = y * vz - vy
    return 2.0 * np.array([-om1, -om2, om1 * x + om2 * y], dtype=float)


def compute_active_law_step(x, y, chi_hat, v_c_state, k1=10.0, k2=10.0,
                            lc=1.0, speed_ref=0.3, centrage_vz=False,
                            kvz=1.0, vz_max=0.4, max_null_acc=None):
    v_c_arr = np.asarray(v_c_state, dtype=float)
    vx, vy, vz = v_c_arr
    Om = np.array([x * vz - vx, y * vz - vy], dtype=float)
    Jv = jacobian_sigma2_vc(x, y, v_c_arr)

    vn2 = max(float(np.dot(v_c_arr, v_c_arr)), 1e-10)
    kdes = 0.5 * (float(speed_ref) ** 2)

    dv_c = (v_c_arr / vn2) * float(k1) * (kdes - 0.5 * vn2)
    proj_null = np.eye(3) - np.outer(v_c_arr, v_c_arr) / vn2
    grad_null = proj_null @ Jv
    grad_norm = float(np.linalg.norm(grad_null))
    if grad_norm > 1e-12:
        if max_null_acc is not None and float(max_null_acc) > 0.0:
            dv_null = (min(float(k2) * grad_norm, float(max_null_acc)) / grad_norm) * grad_null
        else:
            dv_null = float(k2) * grad_null
    else:
        dv_null = np.zeros(3, dtype=float)

    dv_c = dv_c + dv_null

    Lw = np.array([
        [x * y, -(1.0 + x * x), y],
        [1.0 + y * y, -x * y, -x]
    ], dtype=float)

    rhs_center = -(float(lc) * np.array([x, y], dtype=float) + Om * float(chi_hat))
    yaw_axis_c = R_BC.T @ np.array([0.0, 0.0, 1.0], dtype=float)
    yaw_col = Lw @ yaw_axis_c
    denom = float(np.dot(yaw_col, yaw_col))
    wz_req = float(np.dot(yaw_col, rhs_center)) / denom if denom > 1e-12 else 0.0

    vz_center_cmd = float(vz)
    if centrage_vz and abs(float(chi_hat)) > 1e-6 and abs(float(y)) > 1e-2:
        om2_target = (rhs_center[1] - float(Lw[1, :] @ (yaw_axis_c * wz_req))) / float(chi_hat)
        vz_target = (om2_target + vy) / float(y)
        vz_target = float(np.clip(vz_target, -float(vz_max), float(vz_max)))
        vz_center_cmd = vz + float(kvz) * (vz_target - vz)

    return dv_c, float(wz_req), float(vz_center_cmd), Jv, float(np.dot(Om, Om))


def active_law_diagnostic(t, s_meas, v_c_meas, qhat,
                          k1=10.0, k2=10.0, lc=1.0,
                          speed_ref=0.3, v_max=0.5, wz_max=1.5,
                          t_bc=T_BC, centrage_vz=False, kvz=1.0):
    t = np.asarray(t, dtype=float)
    if len(t) < 1 or np.any(np.diff(t) <= 0):
        raise ValueError("t doit contenir des temps strictement croissants.")

    n = len(t)
    v_req_b_before_sat = np.zeros((n, 3), dtype=float)
    vnorm_before_sat = np.zeros(n, dtype=float)
    vnorm_after_sat = np.zeros(n, dtype=float)
    v_req_c = np.zeros((n, 3), dtype=float)
    v_req_b = np.zeros((n, 3), dtype=float)
    wz_req_b = np.zeros(n, dtype=float)
    wz_applied_b = np.zeros(n, dtype=float)
    saturation = np.zeros(n, dtype=bool)
    saturation_wz = np.zeros(n, dtype=bool)

    v_c_state = np.asarray(v_c_meas[0], dtype=float).copy()

    for i in range(n):
        x, y = s_meas[i]
        chi_hat = float(qhat[i, 2])

        dv_c, wz_req, vz_center_cmd, _, _ = compute_active_law_step(
            x, y, chi_hat, v_c_state, k1=k1, k2=k2, lc=lc,
            speed_ref=speed_ref, centrage_vz=centrage_vz, kvz=kvz
        )

        v_c_cmd = v_c_state.copy()
        if centrage_vz:
            v_c_cmd[2] = vz_center_cmd

        wz_req_b[i] = wz_req
        wz_app = float(np.clip(wz_req, -wz_max, wz_max))
        wz_applied_b[i] = wz_app
        saturation_wz[i] = abs(wz_req) > wz_max

        v_req_c[i] = v_c_cmd
        w_cmd_b = np.array([0.0, 0.0, wz_app], dtype=float)
        v_req_b_raw = camera_to_body_velocity(v_c_cmd, w_cmd_b, t_bc=t_bc)
        v_req_b_before_sat[i] = v_req_b_raw

        norm_raw = float(np.linalg.norm(v_req_b_raw))
        vnorm_before_sat[i] = norm_raw

        if norm_raw > v_max:
            saturation[i] = True
            v_req_b[i] = v_req_b_raw * (v_max / norm_raw)
        else:
            v_req_b[i] = v_req_b_raw

        vnorm_after_sat[i] = float(np.linalg.norm(v_req_b[i]))

        if i < n - 1:
            dt = float(t[i + 1] - t[i])
            v_c_state = v_c_state + dt * dv_c
            if centrage_vz:
                v_c_state[2] = vz_center_cmd

    return {
        "mode_execution": "diagnostic_hors_ligne_sans_commande_drone",
        "v_active_camera_m_s": v_req_c,
        "vx_active_body_m_s": v_req_b[:, 0],
        "vy_active_body_m_s": v_req_b[:, 1],
        "vz_active_body_m_s": v_req_b[:, 2],
        "norme_v_active_body_m_s": vnorm_after_sat,
        "wz_active_demande_rad_s": wz_req_b,
        "wz_active_applique_rad_s": wz_applied_b,
        "saturation_vmax": saturation,
        "saturation_wz_max": saturation_wz,
        "vx_active_body_avant_saturation_m_s": v_req_b_before_sat[:, 0],
        "vy_active_body_avant_saturation_m_s": v_req_b_before_sat[:, 1],
        "vz_active_body_avant_saturation_m_s": v_req_b_before_sat[:, 2],
        "norme_v_active_avant_saturation_m_s": vnorm_before_sat,
        "norme_v_active_apres_saturation_m_s": vnorm_after_sat,
        "depassement_vmax": vnorm_before_sat > v_max,
    }


def extraire_commandes_actives_diagnostic(dossier="resultats_p2"):
    """
    Extrait les commandes actives calculées par la loi active
    depuis tous les fichiers loi_active_diagnostic.csv.
    """
    dossier_path = Path(dossier)
    fichiers = sorted(dossier_path.rglob("loi_active_diagnostic.csv"))
    if not fichiers:
        print("Aucun fichier loi_active_diagnostic.csv trouvé.", flush=True)
        return None

    colonnes_commandes = [
        "t_s",
        "vx_active_camera_m_s",
        "vy_active_camera_m_s",
        "vz_active_camera_m_s",
        "vx_active_body_m_s",
        "vy_active_body_m_s",
        "vz_active_body_m_s",
        "norme_v_active_avant_saturation_m_s",
        "norme_v_active_apres_saturation_m_s",
        "wz_active_demande_rad_s",
        "wz_active_applique_rad_s",
        "saturation_vmax",
        "saturation_wz_max",
    ]

    resultats = []
    for fichier in fichiers:
        df_diag = pd.read_csv(fichier)
        essai_nom = fichier.parent.name
        cols_presentes = [c for c in colonnes_commandes if c in df_diag.columns]
        cols_manquantes = [c for c in colonnes_commandes if c not in df_diag.columns]
        if cols_manquantes:
            print(
                f"[Avertissement] Colonnes manquantes dans {fichier} : {cols_manquantes}",
                flush=True,
            )
        df_extrait = df_diag[cols_presentes].copy()
        df_extrait.insert(0, "essai", essai_nom)
        resultats.append(df_extrait)

    df_global = pd.concat(resultats, ignore_index=True)
    out_csv = dossier_path / "commandes_actives_extraites.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df_global.to_csv(out_csv, index=False)
    print(f"Commandes actives extraites enregistrées dans : {out_csv}", flush=True)
    return df_global


# ============================================================
# 7. Graphiques de validation hors ligne
# ============================================================

def save_observer_plots(out_dir, stem, t, zref, chiref,
                        results, sigma2, D1, theta_dot,
                        bound, eta_ideal, sigma_tilde):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
    axes[0].plot(t, zref, "k", linewidth=2, label="Référence Vicon")
    axes[1].plot(t, chiref, "k", linewidth=2, label="Référence Vicon")
    for mode, data in results.items():
        axes[0].plot(t, data["zhat"], label=mode)
        axes[1].plot(t, data["chihat"], label=mode)
    axes[0].set_ylabel("Profondeur Z (m)")
    axes[1].set_ylabel(r"$\chi$ (m$^{-1}$)")
    axes[1].set_xlabel("Temps (s)")
    axes[0].set_title(rf"{stem} — Estimation de la profondeur")
    axes[1].set_title(rf"{stem} — Estimation de l'inverse de profondeur")
    for ax in axes:
        ax.grid(True)
        ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / f"{stem}_profondeur_chi.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(12, 8), sharex=True)
    for mode, data in results.items():
        axes[0].plot(t, np.abs(data["zhat"] - zref), label=mode)
        axes[1].plot(t, np.abs(data["chihat"] - chiref), label=mode)
    axes[0].set_ylabel(r"$|Z-\hat Z|$ (m)")
    axes[1].set_ylabel(r"$|\chi-\hat\chi|$ (m$^{-1}$)")
    axes[1].set_xlabel("Temps (s)")
    axes[0].set_title(rf"{stem} — Erreur absolue sur la profondeur")
    axes[1].set_title(rf"{stem} — Erreur absolue sur l'inverse de profondeur")
    for ax in axes:
        ax.grid(True)
        ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / f"{stem}_erreurs.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)
    axes[0].plot(t, sigma2, label=r"$\sigma^2$")
    axes[0].set_ylabel(r"$\sigma^2$ (s$^{-2}$)")
    axes[0].set_title(rf"{stem} — Excitation $\sigma^2$")
    axes[0].grid(True)
    axes[0].legend()

    axes[1].plot(t, theta_dot, label=r"$|\dot{\theta}|$")
    axes[1].plot(t, bound, label=r"Borne $(1+\|s\|^2)\|v\|^2$")
    axes[1].set_ylabel("Amplitude")
    axes[1].set_title(rf"{stem} — Vitesse angulaire $|\dot{{\theta}}|$ et borne de parallaxe")
    axes[1].grid(True)
    axes[1].legend()

    axes[2].plot(t, D1, label=r"$D_1$")
    axes[2].set_ylabel(r"$D_1$")
    axes[2].set_xlabel("Temps (s)")
    axes[2].set_title(rf"{stem} — Gain d'amortissement $D_1$")
    axes[2].grid(True)
    axes[2].legend()

    fig.tight_layout()
    fig.savefig(out_dir / f"{stem}_excitation.png", dpi=180)
    plt.close(fig)

    err_chi_paper = results["paper"]["chihat"] - chiref
    fig, ax = plt.subplots(figsize=(12, 6))
    ax.plot(t, err_chi_paper, label=r"Erreur $\hat\chi - \chi$ (paper)")
    ax.plot(t, eta_ideal, "--", label=r"Réponse critique idéale $\eta_0(1+\tilde\sigma t)e^{-\tilde\sigma t}$")
    ax.set_xlabel("Temps (s)")
    ax.set_ylabel(r"Erreur (m$^{-1}$)")
    ax.set_title(rf"{stem} — Comparaison à la réponse critique idéale (sigma_tilde={sigma_tilde:.4g})")
    ax.grid(True)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / f"{stem}_reponse_ideale.png", dpi=180)
    plt.close(fig)


# ============================================================
# 8. Benchmark ch03_run.m & traitement CSV / simulation
# ============================================================

def benchmark_ch03():
    tA = np.arange(0.0, 20.0 + 0.005, 0.01)
    q_true = np.zeros((len(tA), 3), dtype=float)
    q_true[0] = [0.0, 0.0, 0.25]
    q_ref = np.zeros((len(tA), 3), dtype=float)
    q_ref[0] = [1.0, 2.0, 0.25]
    q_pap = np.zeros((len(tA), 3), dtype=float)
    q_pap[0] = [1.0, 2.0, 0.25]

    for i in range(len(tA) - 1):
        ti = float(tA[i])
        dt = float(tA[i + 1] - tA[i])
        u_t = np.array([
            0.7 * np.cos(2.0 * np.pi * ti),
            0.5 * np.cos(0.5 * np.pi * ti),
            np.cos(np.pi * ti),
            0.1 * np.cos(0.5 * np.pi * ti),
            0.0,
            0.1
        ], dtype=float)
        v_c, w_c = u_t[:3], u_t[3:]

        q_true[i + 1] = rk4_step(lambda _, q: cam_sys(q, v_c, w_c), ti, q_true[i], dt)
        s_meas = q_true[i, :2]
        q_ref[i + 1] = rk4_step(
            lambda _, q: obs_spica_rhs(q, v_c, w_c, s_meas, k=10.0, mode="reference", sfloor=SIGMA_MIN_OBS)[0],
            ti, q_ref[i], dt
        )
        q_pap[i + 1] = rk4_step(
            lambda _, q: obs_spica_rhs(q, v_c, w_c, s_meas, k=10.0, mode="paper", sfloor=SIGMA_MIN_OBS)[0],
            ti, q_pap[i], dt
        )

    err_ref_end = float(np.linalg.norm(q_true[-1] - q_ref[-1]))
    err_pap_end = float(np.linalg.norm(q_true[-1] - q_pap[-1]))
    print(f"Benchmark ch03_run (Partie A) — |e_ref(T)| = {err_ref_end:.3e}, |e_paper(T)| = {err_pap_end:.3e}", flush=True)
    return {"err_ref_end": err_ref_end, "err_pap_end": err_pap_end}


def build_inputs(df, jeu):
    if jeu == "A":
        v = df[["vx_Rb_A", "vy_Rb_A", "vz_Rb_A"]].to_numpy(float)
        w = df[["wx_Rb_A", "wy_Rb_A", "wz_Rb_A"]].to_numpy(float)
    elif jeu == "B":
        v = df[["vx_Rb_B_10hz", "vy_Rb_B_10hz", "vz_Rb_B_10hz"]].to_numpy(float)
        t = df["t_s"].to_numpy(float)
        w = np.zeros((len(df), 3), dtype=float)
        missing_axes = []
        for axis, col in enumerate(["wx_att_deriv_B_10hz", "wy_att_deriv_B_10hz", "wz_att_deriv_B_10hz"]):
            if col in df.columns:
                w[:, axis] = df[col].to_numpy(float)
            elif axis in (0, 1):
                att_col = "roll_B_10hz" if axis == 0 else "pitch_B_10hz"
                if att_col in df.columns:
                    w[:, axis] = np.gradient(np.unwrap(df[att_col].to_numpy(float)), t)
                else:
                    missing_axes.append("wx" if axis == 0 else "wy")
        if missing_axes:
            print(
                f"[Avertissement Jeu B] Composantes {missing_axes} absentes du CSV "
                f"(pas de mesure wx/wy ni roll/pitch pour B) : laissées à 0.0 sans fabrication ; "
                f"validation partielle (non complète sur les 3 axes).",
                flush=True
            )
    else:
        raise ValueError("jeu doit être A ou B")
    return v, w


def process_file(path, args):
    path = Path(path)
    print(f"[Traitement] {path.name}", flush=True)
    df = pd.read_csv(path)
    t = df["t_s"].to_numpy(float)

    s_cols = ["x_meas", "y_meas"] if {"x_meas", "y_meas"}.issubset(df.columns) else ["s_x", "s_y"]
    z_col = "Z_Vicon_m" if "Z_Vicon_m" in df.columns else "Z_ref_m"

    s_meas = df[s_cols].to_numpy(float)
    zref = df[z_col].to_numpy(float)
    chiref = 1.0 / zref
    z0 = float(args.z0) if args.z0 is not None else float(zref[0])

    output_dir = Path(args.sortie) / path.stem
    output_dir.mkdir(parents=True, exist_ok=True)

    verified_csv = Path(args.dossier_csv_verifie) / f"{path.stem}_verifie.csv"
    audit_info = validate_and_export_jeu_b_csv(df, t, verified_csv)
    pd.DataFrame([audit_info]).to_csv(output_dir / "audit_jeu_B.csv", index=False)

    metric_rows = []
    results_A = {}

    for jeu in ("A", "B"):
        v_b, w_b = build_inputs(df, jeu)
        results = {}
        for mode in ("paper", "reference", "refH", "const"):
            qhat, v_c, _, sigma2, D1 = replay_observer(
                t=t, s_meas=s_meas, v_b=v_b, w_b=w_b, z0=z0,
                k=args.k, mode=mode, d2=args.d2, ell=args.ell, sfloor=args.sfloor
            )
            chihat = qhat[:, 2]
            zhat = safe_depth(chihat)
            results[mode] = {"qhat": qhat, "zhat": zhat, "chihat": chihat, "sigma2": sigma2, "D1": D1}

            row = {"essai": path.stem, "jeu": jeu, "observateur": mode}
            row.update(metrics(t, zhat, chihat, zref, chiref))
            row.update(evaluation_four_criteria(
                t, zhat, zref, sigma2, sfloor=args.sfloor, maintien_fin=not args.t5_sans_maintien
            ))
            metric_rows.append(row)

            pd.DataFrame({
                "t_s": t, "s_x": s_meas[:, 0], "s_y": s_meas[:, 1],
                "Z_ref_m": zref, "chi_ref_m-1": chiref,
                "chi_hat_m-1": chihat, "Z_hat_m": zhat,
                "sigma2_s-2": sigma2, "D1": D1
            }).to_csv(output_dir / f"{jeu}_{mode}_resultats.csv", index=False)

        if jeu == "A":
            results_A = results

        sigma2_exc, bound, theta_dot, sigma = angular_excitation(t, s_meas, v_c, sfloor=args.sfloor)
        err0 = float(results["paper"]["chihat"][0] - chiref[0])
        eta_ideal, sigma_tilde = critical_ideal_response(t, err0, sigma[0], args.k)
        save_observer_plots(
            output_dir, jeu, t, zref, chiref, results,
            sigma2_exc, results["paper"]["D1"], theta_dot, bound, eta_ideal, sigma_tilde
        )

    v_b_A, w_b_A = build_inputs(df, "A")
    v_c_A, _ = body_to_camera(v_b_A, w_b_A)
    active = active_law_diagnostic(
        t, s_meas, v_c_A, results_A["paper"]["qhat"],
        k1=args.k1, k2=args.k2, lc=args.gain_centrage,
        speed_ref=args.vitesse_active, v_max=args.vmax, wz_max=args.wz_max,
        centrage_vz=args.centrage_vz, kvz=args.kvz
    )

    pd.DataFrame({
        "t_s": t,
        "vx_active_camera_m_s": active["v_active_camera_m_s"][:, 0],
        "vy_active_camera_m_s": active["v_active_camera_m_s"][:, 1],
        "vz_active_camera_m_s": active["v_active_camera_m_s"][:, 2],
        "vx_active_body_m_s": active["vx_active_body_m_s"],
        "vy_active_body_m_s": active["vy_active_body_m_s"],
        "vz_active_body_m_s": active["vz_active_body_m_s"],
        "norme_v_active_avant_saturation_m_s": active["norme_v_active_avant_saturation_m_s"],
        "norme_v_active_apres_saturation_m_s": active["norme_v_active_apres_saturation_m_s"],
        "wz_active_demande_rad_s": active["wz_active_demande_rad_s"],
        "wz_active_applique_rad_s": active["wz_active_applique_rad_s"],
        "saturation_vmax": active["saturation_vmax"],
        "saturation_wz_max": active["saturation_wz_max"],
    }).to_csv(output_dir / "loi_active_diagnostic.csv", index=False)

    v_before = active["norme_v_active_avant_saturation_m_s"]
    summary = {
        "essai": path.stem,
        "mode_execution": active["mode_execution"],
        "vitesse_demandee_max_m_s": float(np.nanmax(v_before)),
        "vitesse_demandee_moy_m_s": float(np.nanmean(v_before)),
        "nombre_depassements_vmax": int(np.sum(active["depassement_vmax"])),
        "fraction_echantillons_satures": float(np.mean(active["saturation_vmax"])),
        "lacet_demande_max_rad_s": float(np.nanmax(np.abs(active["wz_active_demande_rad_s"]))),
        "fraction_echantillons_lacet_satures": float(np.mean(active["saturation_wz_max"])),
    }
    pd.DataFrame([summary]).to_csv(output_dir / "resume_loi_active.csv", index=False)
    return metric_rows, summary


def simulate_closed_loop_simplified(args):
    """
    Simulation simplifiée en boucle fermée (modèle réduit, non Newton-Euler)
    couplant l'observateur SPICA, la loi active et un modèle réduit du drone
    avec dynamiques d'inclinaison/lacet et saturations physiques.
    """
    print("[Simulation] Boucle fermée simplifiée...", flush=True)
    dt = float(args.sim_dt)
    if dt <= 0.0 or not np.isfinite(dt):
        raise ValueError("sim_dt doit être strictement positif et fini.")
    if float(args.sim_duree) <= 0.0 or not np.isfinite(float(args.sim_duree)):
        raise ValueError("sim_duree doit être strictement positif et fini.")
    if float(args.sim_z0) <= 0.0 or float(args.sim_z_init) <= 0.0:
        raise ValueError("sim_z0 et sim_z_init doivent être strictement positifs.")

    t = np.arange(0.0, float(args.sim_duree) + 0.5 * dt, dt)
    n = len(t)
    if n < 2:
        raise ValueError("La durée de simulation doit produire au moins 2 échantillons.")

    speed_ref = max(float(args.vitesse_active), 1e-3)
    v_max = max(float(args.vmax), 1e-3)
    wz_max = max(float(args.wz_max), 1e-3)
    z_ref_sim = float(args.sim_z_init)

    qtrue = np.zeros((n, 3), dtype=float)
    qtrue[0] = [0.15, -0.10, float(np.clip(1.0 / z_ref_sim, CHI_MIN, CHI_MAX))]

    qhat = np.zeros((n, 3), dtype=float)
    qhat[0] = [qtrue[0, 0], qtrue[0, 1], float(np.clip(1.0 / float(args.sim_z0), CHI_MIN, CHI_MAX))]

    v_c_init = np.array([0.75 * speed_ref, 0.15 * speed_ref, 0.15 * speed_ref], dtype=float)
    v_c_init = v_c_init * (speed_ref / np.linalg.norm(v_c_init))

    v_body = np.zeros((n, 3), dtype=float)
    w_body = np.zeros((n, 3), dtype=float)
    w_body[0] = np.array([0.0, 0.0, 0.0], dtype=float)
    v_body[0] = camera_to_body_velocity(v_c_init, w_body[0])
    if np.linalg.norm(v_body[0]) > v_max:
        v_body[0] = v_body[0] * (v_max / np.linalg.norm(v_body[0]))

    sigma2 = np.zeros(n, dtype=float)
    s_meas = np.zeros((n, 2), dtype=float)

    delay_steps = max(0, int(round(max(float(args.retard_image), 0.0) / dt)))
    inclination_xy = v_body[0, :2].copy()
    yaw_rate_state = 0.0
    v_c_cmd_state = v_c_init.copy()

    for i in range(n - 1):
        ti = float(t[i])
        idx_delay = max(0, i - delay_steps)
        s_current = qtrue[idx_delay, :2].copy()
        s_meas[i] = s_current

        v_c_meas, w_c_meas = body_to_camera(v_body[i], w_body[i])
        _, sigma2[i], _ = obs_spica_rhs(
            qhat[i], v_c_meas, w_c_meas, s_current,
            k=args.k, mode=args.sim_mode, d2=args.d2, ell=args.ell, sfloor=args.sfloor
        )

        q_next = rk4_step(
            lambda tq, q: obs_spica_rhs(
                q, v_c_meas, w_c_meas, s_current,
                k=args.k, mode=args.sim_mode, d2=args.d2, ell=args.ell, sfloor=args.sfloor
            )[0],
            ti, qhat[i], dt
        )
        if not np.all(np.isfinite(q_next)):
            raise FloatingPointError(
                f"Divergence numérique de qhat en boucle fermée (mode={args.sim_mode}, pas={i})."
            )
        q_next[0] = float(np.clip(q_next[0], -S_COORD_MAX, S_COORD_MAX))
        q_next[1] = float(np.clip(q_next[1], -S_COORD_MAX, S_COORD_MAX))
        q_next[2] = float(np.clip(q_next[2], CHI_MIN, CHI_MAX))
        qhat[i + 1] = q_next

        xhat, yhat, chihat = float(qhat[i, 0]), float(qhat[i, 1]), float(qhat[i, 2])
        max_null_acc = max(0.2, 1.2 * speed_ref)
        dv_c, wz_req, vz_center_cmd, _, _ = compute_active_law_step(
            xhat, yhat, chihat, v_c_cmd_state,
            k1=args.k1, k2=args.k2, lc=args.gain_centrage,
            speed_ref=speed_ref, centrage_vz=args.centrage_vz,
            kvz=args.kvz, max_null_acc=max_null_acc
        )

        # Maintien de distance autour de z_ref_sim pour éviter Z -> 0 ou éloignement indéfini
        z_est = 1.0 / max(chihat, CHI_MIN)
        dv_c[2] = dv_c[2] + 0.25 * (z_est - z_ref_sim) - 0.30 * v_c_cmd_state[2]

        max_dv = max(0.8, 3.0 * speed_ref)
        dv_norm = float(np.linalg.norm(dv_c))
        if np.isfinite(dv_norm) and dv_norm > max_dv:
            dv_c = dv_c * (max_dv / dv_norm)

        v_c_cmd_state = v_c_cmd_state + dt * dv_c
        v_c_cap = max(1.1 * v_max, 1.5 * speed_ref, 0.45)
        vc_norm = float(np.linalg.norm(v_c_cmd_state))
        if not np.isfinite(vc_norm) or vc_norm < 1e-6:
            v_c_cmd_state = v_c_init.copy()
        elif vc_norm > v_c_cap:
            v_c_cmd_state = v_c_cmd_state * (v_c_cap / vc_norm)

        if args.centrage_vz:
            v_c_cmd_state[2] = float(np.clip(vz_center_cmd, -0.4, 0.4))

        wz_cmd = float(np.clip(wz_req, -wz_max, wz_max))
        v_cmd_b = camera_to_body_velocity(v_c_cmd_state, np.array([0.0, 0.0, wz_cmd], dtype=float))
        norm_b = float(np.linalg.norm(v_cmd_b))
        if norm_b > v_max:
            v_cmd_b = v_cmd_b * (v_max / norm_b)

        tau_inc = max(float(args.tau_inclinaison), 1e-4)
        tau_yaw = max(float(args.tau_lacet), 1e-4)
        alpha = min(dt / tau_inc, 1.0)
        beta = min(dt / tau_yaw, 1.0)

        prev_inc = inclination_xy.copy()
        inclination_xy = inclination_xy + alpha * (v_cmd_b[:2] - inclination_xy)
        yaw_rate_state = yaw_rate_state + beta * (wz_cmd - yaw_rate_state)

        g = 9.81
        ax_b = (inclination_xy[0] - prev_inc[0]) / dt
        ay_b = (inclination_xy[1] - prev_inc[1]) / dt
        v_body[i + 1] = np.array([
            float(np.clip(inclination_xy[0], -v_max, v_max)),
            float(np.clip(inclination_xy[1], -v_max, v_max)),
            float(np.clip(v_cmd_b[2], -v_max, v_max)),
        ], dtype=float)
        w_body[i + 1] = np.array([
            float(np.clip(-ay_b / g, -3.0, 3.0)),
            float(np.clip(ax_b / g, -3.0, 3.0)),
            float(np.clip(yaw_rate_state, -wz_max, wz_max)),
        ], dtype=float)

        v_c_next, w_c_next = body_to_camera(v_body[i + 1], w_body[i + 1])
        q_true_next = rk4_step(lambda tq, q: cam_sys(q, v_c_next, w_c_next), ti, qtrue[i], dt)
        if not np.all(np.isfinite(q_true_next)):
            raise FloatingPointError(
                f"Divergence numérique de qtrue en boucle fermée (mode={args.sim_mode}, pas={i})."
            )
        q_true_next[0] = float(np.clip(q_true_next[0], -S_COORD_MAX, S_COORD_MAX))
        q_true_next[1] = float(np.clip(q_true_next[1], -S_COORD_MAX, S_COORD_MAX))
        q_true_next[2] = float(np.clip(q_true_next[2], CHI_MIN, CHI_MAX))
        qtrue[i + 1] = q_true_next

    s_meas[-1] = qtrue[max(0, (n - 1) - delay_steps), :2].copy()
    v_c_last, w_c_last = body_to_camera(v_body[-1], w_body[-1])
    _, sigma2[-1], _ = obs_spica_rhs(
        qhat[-1], v_c_last, w_c_last, s_meas[-1],
        k=args.k, mode=args.sim_mode, d2=args.d2, ell=args.ell, sfloor=args.sfloor
    )

    if not (np.all(np.isfinite(qtrue)) and np.all(np.isfinite(qhat)) and np.all(np.isfinite(sigma2))):
        raise FloatingPointError("Valeurs non finies détectées à l'issue de la simulation en boucle fermée.")

    ztrue = safe_depth(qtrue[:, 2])
    zhat = safe_depth(qhat[:, 2])
    sim_metrics = metrics(t, zhat, qhat[:, 2], ztrue, qtrue[:, 2])
    sim_criteria = evaluation_four_criteria(
        t, zhat, ztrue, sigma2, sfloor=args.sfloor, maintien_fin=not args.t5_sans_maintien
    )

    output_dir = Path(args.sortie) / "simulation_simplifiee"
    output_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{**sim_metrics, **sim_criteria}]).to_csv(
        output_dir / "simulation_metriques.csv", index=False
    )

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(t, ztrue, label="Z réel")
    ax.plot(t, zhat, "--", label="Z estimé")
    ax.set_xlabel("Temps (s)")
    ax.set_ylabel("Profondeur (m)")
    ax.set_title("Simulation simplifiée (non Newton-Euler) — Profondeur")
    ax.grid(True)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "simulation_profondeur.png", dpi=180)
    plt.close(fig)

    return sim_metrics, sim_criteria


def main():
    parser = argparse.ArgumentParser(description="Projet 2 — Estimation active de la profondeur.")
    parser.add_argument("--fichiers", nargs="+", default=[])
    parser.add_argument("--sortie", default="resultats_p2")
    parser.add_argument("--dossier-csv-verifie", default="data_verifiee")
    parser.add_argument("--k", type=float, default=10.0)
    parser.add_argument("--d2", type=float, default=None)
    parser.add_argument("--ell", type=float, default=1.0)
    parser.add_argument("--sfloor", type=float, default=SIGMA_MIN_ROS)
    parser.add_argument("--z0", type=float, default=None)
    parser.add_argument("--k1", type=float, default=10.0)
    parser.add_argument("--k2", type=float, default=10.0)
    parser.add_argument("--gain-centrage", type=float, default=1.0)
    parser.add_argument("--vitesse-active", type=float, default=0.3)
    parser.add_argument("--vmax", type=float, default=0.5)
    parser.add_argument("--wz-max", type=float, default=1.5)
    parser.add_argument("--centrage-vz", action="store_true")
    parser.add_argument("--kvz", type=float, default=1.0)
    parser.add_argument("--t5-sans-maintien", action="store_true")
    parser.add_argument("--benchmark-ch03", action="store_true")
    parser.add_argument("--simulation", action="store_true")
    parser.add_argument("--sim-dt", type=float, default=0.01)
    parser.add_argument("--sim-duree", type=float, default=20.0)
    parser.add_argument("--sim-mode", choices=["paper", "reference", "refH", "const"], default="paper")
    parser.add_argument("--sim-z0", type=float, default=2.0)
    parser.add_argument("--sim-z-init", type=float, default=2.0)
    parser.add_argument("--retard-image", type=float, default=0.0)
    parser.add_argument("--tau-inclinaison", type=float, default=0.15)
    parser.add_argument("--tau-lacet", type=float, default=0.10)

    args = parser.parse_args()
    if not args.fichiers and not args.simulation and not args.benchmark_ch03:
        parser.error("Indiquez --fichiers, --simulation ou --benchmark-ch03.")

    if args.benchmark_ch03:
        benchmark_ch03()

    all_metrics, all_summaries = [], []
    for file_path in args.fichiers:
        m_rows, summ = process_file(file_path, args)
        all_metrics.extend(m_rows)
        all_summaries.append(summ)

    out = Path(args.sortie)
    out.mkdir(parents=True, exist_ok=True)
    if all_metrics:
        pd.DataFrame(all_metrics).to_csv(out / "metriques_globales.csv", index=False)
    if all_summaries:
        pd.DataFrame(all_summaries).to_csv(out / "resume_loi_active_global.csv", index=False)
    if args.simulation:
        simulate_closed_loop_simplified(args)

    extraire_commandes_actives_diagnostic(args.sortie)

    print("Terminé.", flush=True)


if __name__ == "__main__":
    main()