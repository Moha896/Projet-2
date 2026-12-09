import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


R_BC = np.array([
    [0.0, 0.0, 1.0],
    [-1.0, 0.0, 0.0],
    [0.0, -1.0, 0.0],
], dtype=float)

T_BC = np.array([0.08, 0.0, 0.01], dtype=float)

H_MAX = 0.005  # s, pas d'intégration maximal
SIGMA_MIN = 1e-3  # plancher de sigma (sigma_min de la fiche)


def cam_sys(q, v, omega):
    x, y, chi = np.asarray(q, dtype=float)
    vx, vy, vz = np.asarray(v, dtype=float)
    wx, wy, wz = np.asarray(omega, dtype=float)

    Lw = np.array([
        [x * y, -(1.0 + x * x), y],
        [1.0 + y * y, -x * y, -x]
    ])
    Om = np.array([x * vz - vx, y * vz - vy])
    ds = Lw @ np.array([wx, wy, wz]) + Om * chi
    dchi = vz * chi * chi + (y * wx - x * wy) * chi
    return np.array([ds[0], ds[1], dchi])


def obs_spica_rhs(qhat, v, omega, y_meas, k=10.0,
                  mode="paper", d2=None, ell=1.0, sfloor=SIGMA_MIN):
    qhat = np.asarray(qhat, dtype=float)
    sh = qhat[:2]
    chihat = float(qhat[2])

    if mode == "reference":
        s = sh
    elif mode == "paper":
        s = np.asarray(y_meas, dtype=float)
    else:
        raise ValueError("mode doit être 'paper' ou 'reference'")

    x, y = s
    vx, vy, vz = np.asarray(v, dtype=float)
    wx, wy, wz = np.asarray(omega, dtype=float)

    Om = np.array([x * vz - vx, y * vz - vy])
    sigma = max(float(np.linalg.norm(Om)), sfloor)

    Lw = np.array([
        [x * y, -(1.0 + x * x), y],
        [1.0 + y * y, -x * y, -x]
    ])
    fm = Lw @ np.array([wx, wy, wz])
    fu = vz * chihat * chihat + (y * wx - x * wy) * chihat

    D1 = 2.0 * np.sqrt(k) * sigma

    if mode == "paper":
        D2 = D1 if d2 is None else float(d2)
        V = np.array([
            [Om[0], -Om[1]],
            [Om[1], Om[0]]
        ]) / sigma
        H = V @ np.diag([D1, D2]) @ V.T
    else:
        H = (2.0 * np.sqrt(k) / sigma) * np.eye(2)

    xi = np.asarray(y_meas, dtype=float) - sh
    dsh = fm + Om * chihat + H @ xi
    dchi = fu + k * float(Om @ xi)

    return np.array([dsh[0], dsh[1], dchi]), float(sigma * sigma), float(D1)


def interp_vec(tq, t, arr):
    arr = np.asarray(arr, dtype=float)

    if arr.ndim == 1:
        return np.interp(tq, t, arr)

    if np.isscalar(tq):
        return np.array([
            np.interp(tq, t, arr[:, j])
            for j in range(arr.shape[1])
        ], dtype=float)

    return np.column_stack([
        np.interp(tq, t, arr[:, j])
        for j in range(arr.shape[1])
    ])


def rk4_step(fun, t, q, h):
    k1 = fun(t, q)
    k2 = fun(t + h / 2.0, q + h * k1 / 2.0)
    k3 = fun(t + h / 2.0, q + h * k2 / 2.0)
    k4 = fun(t + h, q + h * k3)

    return q + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


def body_to_camera(v_b, w_b, t_bc=T_BC):
    v_b = np.asarray(v_b, dtype=float)
    w_b = np.asarray(w_b, dtype=float)

    v_camera_origin_b = v_b + np.cross(w_b, t_bc)
    v_c = v_camera_origin_b @ R_BC
    w_c = w_b @ R_BC

    return v_c, w_c


def camera_to_body_velocity(v_c, w_b, t_bc=T_BC):
    v_at_camera_b = np.asarray(v_c, dtype=float) @ R_BC.T

    return v_at_camera_b - np.cross(
        np.asarray(w_b, dtype=float), t_bc
    )


def replay_observer(t, s_meas, v_b, w_b, z0, k, mode, d2=None,
                    t_bc=T_BC):
    v_c, w_c = body_to_camera(v_b, w_b, t_bc)

    n = len(t)
    qhat = np.full((n, 3), np.nan)
    sigma2 = np.full(n, np.nan)
    D1 = np.full(n, np.nan)

    qhat[0] = [s_meas[0, 0], s_meas[0, 1], 1.0 / z0]

    for i in range(n - 1):
        ti = float(t[i])
        tf = float(t[i + 1])
        h = tf - ti

        if h <= 0:
            raise ValueError(
                "Les temps t_s doivent être strictement croissants."
            )

        def rhs(tq, q):
            sm = interp_vec(tq, t, s_meas)
            vv = interp_vec(tq, t, v_c)
            ww = interp_vec(tq, t, w_c)

            return obs_spica_rhs(
                q, vv, ww, sm, k=k, mode=mode, d2=d2
            )[0]

        n_sub = max(1, int(np.ceil(h / H_MAX)))

        if mode == "reference":
            sig_i = np.hypot(
                s_meas[i, 0] * v_c[i, 2] - v_c[i, 0],
                s_meas[i, 1] * v_c[i, 2] - v_c[i, 1]
            )
            sig_f = np.hypot(
                s_meas[i + 1, 0] * v_c[i + 1, 2] - v_c[i + 1, 0],
                s_meas[i + 1, 1] * v_c[i + 1, 2] - v_c[i + 1, 1]
            )
            sig_m = max(min(sig_i, sig_f), SIGMA_MIN)
            n_sub = max(
                n_sub,
                int(np.ceil(h * 2.0 * np.sqrt(k) / sig_m))
            )

        hs = h / n_sub
        q = qhat[i].copy()
        for j in range(n_sub):
            q = rk4_step(rhs, ti + j * hs, q, hs)
        qhat[i + 1] = q

    for i in range(n):
        _, sigma2[i], D1[i] = obs_spica_rhs(
            qhat[i], v_c[i], w_c[i], s_meas[i],
            k=k, mode=mode, d2=d2
        )

    return qhat, v_c, w_c, sigma2, D1


def build_inputs(df, jeu):
    if jeu == "A":
        vcols = ["vx_Rb_A", "vy_Rb_A", "vz_Rb_A"]
        wcols = ["wx_Rb_A", "wy_Rb_A", "wz_Rb_A"]

        v = df[vcols].to_numpy(float)
        w = df[wcols].to_numpy(float)

    elif jeu == "B":
        vcols = [
            "vx_Rb_B_10hz",
            "vy_Rb_B_10hz",
            "vz_Rb_B_10hz"
        ]

        v = df[vcols].to_numpy(float)
        w = np.zeros((len(df), 3), dtype=float)
        w[:, 2] = df["wz_att_deriv_B_10hz"].to_numpy(float)

    else:
        raise ValueError("jeu doit être A ou B")

    return v, w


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
        "erreur_Z_finale_m": float(ez[-1]) if len(ez) else np.nan,
    }


def safe_depth(chi):
    chi = np.asarray(chi, dtype=float)
    z = np.full(chi.shape, np.nan)

    valid = np.isfinite(chi) & (chi > 1e-9)
    z[valid] = 1.0 / chi[valid]

    return z


def angular_excitation(t, s, v):
    x = s[:, 0]
    y = s[:, 1]

    vx = v[:, 0]
    vy = v[:, 1]
    vz = v[:, 2]

    Om = np.column_stack((
        x * vz - vx,
        y * vz - vy
    ))

    sigma2 = np.sum(Om ** 2, axis=1)
    vnorm2 = np.sum(v ** 2, axis=1)

    bound = (1.0 + x ** 2 + y ** 2) * vnorm2

    theta = np.unwrap(
        np.arctan2(Om[:, 1], Om[:, 0])
    )

    theta_dot = np.gradient(theta, t)

    return sigma2, bound, np.abs(theta_dot), np.sqrt(sigma2)


def critical_ideal_response(t, chi_error, sigma, k):
    eta0 = float(chi_error[0])
    sigma_tilde = float(np.sqrt(k) * sigma[0])

    tau = t - t[0]

    response = (
        eta0
        * (1.0 + sigma_tilde * tau)
        * np.exp(-sigma_tilde * tau)
    )

    return response, sigma_tilde


def active_law_diagnostic(t, s_meas, v_c_meas, w_b_meas, qhat,
                          k_obs, k1=10.0, k2=10.0, lc=1.0,
                          speed_ref=0.3, v_max=0.5, t_bc=T_BC):
    n = len(t)

    v_req_c = np.zeros((n, 3))
    v_req_b = np.zeros((n, 3))
    wz_req_b = np.zeros(n)
    vnorm_req = np.zeros(n)
    saturation = np.zeros(n, dtype=bool)

    v_state = np.asarray(v_c_meas[0], dtype=float).copy()
    vn_des = float(speed_ref)

    for i in range(n):
        x, y = s_meas[i]
        qhi = qhat[i]
        chi_hat = float(qhi[2])

        vx, vy, vz = v_state

        Om = np.array([
            x * vz - vx,
            y * vz - vy
        ])

        sigma2 = float(Om @ Om)

        Jv = 2.0 * np.array([
            -Om[0],
            -Om[1],
            Om[0] * x + Om[1] * y
        ])

        vn2 = max(float(v_state @ v_state), 1e-10)
        kdes = 0.5 * vn_des ** 2

        dv = (
            (v_state / vn2)
            * k1
            * (kdes - 0.5 * vn2)
        )

        dv += (
            k2
            * (np.eye(3) - np.outer(v_state, v_state) / vn2)
            @ Jv
        )

        Lw = np.array([
            [x * y, -(1.0 + x * x), y],
            [1.0 + y * y, -x * y, -x]
        ])

        rhs_center = -(lc * np.array([x, y]) + Om * chi_hat)

        yaw_axis_camera = np.array([0.0, 0.0, 1.0]) @ R_BC
        column = Lw @ yaw_axis_camera

        denom = float(column @ column)

        if denom > 1e-12:
            wz_req_b[i] = float(column @ rhs_center / denom)
        else:
            wz_req_b[i] = 0.0

        v_req_c[i] = v_state

        v_req_b[i] = camera_to_body_velocity(
            v_state, w_b_meas[i], t_bc
        )

        vnorm_req[i] = np.linalg.norm(v_req_b[i])

        if vnorm_req[i] > v_max:
            saturation[i] = True
            v_req_b[i] *= v_max / vnorm_req[i]
            vnorm_req[i] = v_max

        if i < n - 1:
            dt = float(t[i + 1] - t[i])
            v_state = v_state + dt * dv

            if np.linalg.norm(v_state) < 1e-5:
                v_state = np.array([1e-5, 0.0, 0.0])

    return {
        "v_active_camera_m_s": v_req_c,
        "vx_active_body_m_s": v_req_b[:, 0],
        "vy_active_body_m_s": v_req_b[:, 1],
        "vz_active_body_m_s": v_req_b[:, 2],
        "norme_v_active_body_m_s": vnorm_req,
        "wz_active_demande_rad_s": wz_req_b,
        "saturation_vmax": saturation,
    }


def save_observer_plots(outdir, t, zref, chiref, s_meas, results,
                        excitation, k):
    sigma2, bound, theta_dot, sigma = excitation

    fig, ax = plt.subplots(2, 1, figsize=(11, 8), sharex=True)

    ax[0].plot(
        t, zref, "k--", linewidth=2,
        label="Profondeur de référence"
    )

    ax[1].plot(
        t, chiref, "k--", linewidth=2,
        label="chi référence"
    )

    for key, res in results.items():
        ax[0].plot(t, res["Z_estimee_m"], label=key)
        ax[1].plot(t, res["chi_estimee_m-1"], label=key)

    ax[0].set_ylabel("Profondeur Z (m)")
    ax[1].set_ylabel("Profondeur inverse chi (m⁻¹)")
    ax[1].set_xlabel("Temps (s)")

    for a in ax:
        a.grid(True, alpha=0.3)
        a.legend()

    fig.suptitle("Observateur : comparaison à la vérité terrain")
    fig.tight_layout()
    fig.savefig(outdir / "01_profondeur_comparaison.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(2, 1, figsize=(11, 8), sharex=True)

    for key, res in results.items():
        ax[0].plot(t, res["erreur_Z_absolue_m"], label=key)
        ax[1].plot(t, res["erreur_chi_absolue_m-1"], label=key)

    ax[0].set_ylabel("|Zref - Zhat| (m)")
    ax[1].set_ylabel("|chiref - chihat| (m⁻¹)")
    ax[1].set_xlabel("Temps (s)")

    for a in ax:
        a.grid(True, alpha=0.3)
        a.legend()

    fig.suptitle("Erreurs d'estimation")
    fig.tight_layout()
    fig.savefig(outdir / "02_erreurs_estimation.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(2, 2, figsize=(13, 9), sharex=True)

    ax[0, 0].plot(t, sigma2, label="sigma² mesuré")
    ax[0, 0].plot(
        t, bound, "--",
        label="(1 + ||s||²)||v||²"
    )
    ax[0, 0].set_ylabel("Excitation (s⁻²)")

    ax[0, 1].plot(t, theta_dot)
    ax[0, 1].set_ylabel("|theta point| (rad/s)")

    for key, res in results.items():
        ax[1, 0].plot(t, res["D1"], label=f"D1 {key}")

    ax[1, 0].set_ylabel("D1")

    ax[1, 1].plot(t, sigma)
    ax[1, 1].set_ylabel("sigma")

    for a in ax.flat:
        a.grid(True, alpha=0.3)
        a.set_xlabel("Temps (s)")

    ax[0, 0].legend()
    ax[1, 0].legend()

    fig.suptitle("Excitation, rotation de la parallaxe et amortissement")
    fig.tight_layout()
    fig.savefig(outdir / "03_excitation_borne_theta_D1.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 6))

    for key, res in results.items():
        ax.plot(
            t, res["erreur_chi_absolue_m-1"],
            label=f"Erreur chi {key}"
        )
        ax.plot(
            t, np.abs(res["eta_ideal_chi"]),
            "--",
            label=f"Réponse idéale {key}"
        )

    ax.set_xlabel("Temps (s)")
    ax.set_ylabel("Erreur sur chi (m⁻¹)")
    ax.set_title("Erreur observée et réponse critique idéale")
    ax.grid(True, alpha=0.3)
    ax.legend()

    fig.tight_layout()
    fig.savefig(outdir / "04_reponse_critique_ideale.png", dpi=160)
    plt.close(fig)


def process_file(path, args):
    df = pd.read_csv(path)

    required = [
        "t_s", "Z_Vicon_m", "chi_Vicon", "x_meas", "y_meas",
        "vx_Rb_A", "vy_Rb_A", "vz_Rb_A",
        "wx_Rb_A", "wy_Rb_A", "wz_Rb_A",
        "vx_Rb_B_10hz", "vy_Rb_B_10hz", "vz_Rb_B_10hz",
        "wz_att_deriv_B_10hz"
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(
            f"{path.name} : colonnes absentes : {', '.join(missing)}"
        )

    df = (
        df.sort_values("t_s")
        .drop_duplicates("t_s")
        .reset_index(drop=True)
    )

    t = df["t_s"].to_numpy(float)

    if len(t) < 3 or np.any(np.diff(t) <= 0):
        raise ValueError(
            f"{path.name} : il faut au moins 3 temps strictement croissants."
        )

    s_meas = df[["x_meas", "y_meas"]].to_numpy(float)
    zref = df["Z_Vicon_m"].to_numpy(float)
    chiref = df["chi_Vicon"].to_numpy(float)

    if args.z0 is not None:
        z0 = args.z0
    elif args.init_vicon:
        z0 = float(zref[0])
    else:
        z0 = float(args.z0_indep)

    outdir = Path(args.sortie) / path.stem
    outdir.mkdir(parents=True, exist_ok=True)

    all_results = {}
    metric_rows = []

    for jeu in ("A", "B"):
        v_b, w_b = build_inputs(df, jeu)

        for mode in ("paper", "reference"):
            qhat, v_c, w_c, sigma2_obs, D1 = replay_observer(
                t, s_meas, v_b, w_b, z0, args.k, mode, args.d2
            )

            chi_hat = qhat[:, 2]
            z_hat = safe_depth(chi_hat)

            err_z_signed = zref - z_hat
            err_chi_signed = chiref - chi_hat

            err_z = np.abs(err_z_signed)
            err_chi = np.abs(err_chi_signed)

            sigma2, bound, theta_dot, sigma = angular_excitation(
                t, s_meas, v_c
            )

            eta_ideal, sigma_tilde = critical_ideal_response(
                t, err_chi_signed, sigma, args.k
            )

            result = pd.DataFrame({
                "t_s": t,
                "x_meas": s_meas[:, 0],
                "y_meas": s_meas[:, 1],
                "Z_reference_simulee_m": zref,
                "chi_reference_simulee_m-1": chiref,
                "Z_estimee_m": z_hat,
                "chi_estimee_m-1": chi_hat,
                "erreur_Z_signee_m": err_z_signed,
                "erreur_Z_absolue_m": err_z,
                "erreur_chi_signee_m-1": err_chi_signed,
                "erreur_chi_absolue_m-1": err_chi,
                "sigma2": sigma2,
                "borne_parallaxe": bound,
                "sigma": sigma,
                "theta_dot_abs_rad_s": theta_dot,
                "D1": D1,
                "eta_ideal_chi": eta_ideal,
                "sigma_tilde_ideal_rad_s": sigma_tilde,
                "vx_camera_m_s": v_c[:, 0],
                "vy_camera_m_s": v_c[:, 1],
                "vz_camera_m_s": v_c[:, 2],
                "wx_camera_rad_s": w_c[:, 0],
                "wy_camera_rad_s": w_c[:, 1],
                "wz_camera_rad_s": w_c[:, 2],
            })

            key = f"{jeu}_{mode}"

            result.to_csv(
                outdir / f"{key}.csv",
                index=False
            )

            all_results[key] = result

            met = metrics(t, z_hat, chi_hat, zref, chiref)

            metric_rows.append({
                "essai": path.stem,
                "jeu": jeu,
                "mode": mode,
                **met
            })

            print(f"\n{path.name} | Jeu {jeu} | mode {mode}")

            for name, value in met.items():
                if isinstance(value, float):
                    print(f"  {name}: {value:.6g}")
                else:
                    print(f"  {name}: {value}")

            if met["n_valide_Z"] < len(t):
                print(
                    "  ATTENTION : estimation non finie "
                    "sur une partie des échantillons."
                )

    for jeu in ("A", "B"):
        subset = {
            key: value
            for key, value in all_results.items()
            if key.startswith(jeu + "_")
        }

        v_b, w_b = build_inputs(df, jeu)
        v_c, _ = body_to_camera(v_b, w_b)

        excitation = angular_excitation(t, s_meas, v_c)

        jeu_outdir = outdir / jeu
        jeu_outdir.mkdir(parents=True, exist_ok=True)

        save_observer_plots(
            jeu_outdir,
            t,
            zref,
            chiref,
            s_meas,
            subset,
            excitation,
            args.k
        )

    v_b_A, w_b_A = build_inputs(df, "A")
    v_c_A, w_c_A = body_to_camera(v_b_A, w_b_A)

    qhat_active = all_results["A_paper"][
        ["x_meas", "y_meas"]
    ].to_numpy()

    chi_active = all_results["A_paper"][
        "chi_estimee_m-1"
    ].to_numpy()

    qhat_active = np.column_stack((
        qhat_active,
        chi_active
    ))

    active = active_law_diagnostic(
        t,
        s_meas,
        v_c_A,
        w_b_A,
        qhat_active,
        args.k,
        k1=args.k1,
        k2=args.k2,
        lc=args.gain_centrage,
        speed_ref=args.vitesse_active,
        v_max=args.vmax
    )

    v_cam = active["v_active_camera_m_s"]
    active_1d = {
        key_: val_ for key_, val_ in active.items()
        if key_ != "v_active_camera_m_s"
    }

    active_df = pd.DataFrame({
        "t_s": t,
        "vx_active_camera_m_s": v_cam[:, 0],
        "vy_active_camera_m_s": v_cam[:, 1],
        "vz_active_camera_m_s": v_cam[:, 2],
        **active_1d
    })

    active_df.to_csv(
        outdir / "diagnostic_loi_active_provisoire.csv",
        index=False
    )

    active_summary = {
        "essai": path.stem,
        "vitesse_demandee_max_m_s": float(
            np.nanmax(active["norme_v_active_body_m_s"])
        ),
        "vitesse_demandee_moy_m_s": float(
            np.nanmean(active["norme_v_active_body_m_s"])
        ),
        "fraction_echantillons_satures": float(
            np.mean(active["saturation_vmax"])
        ),
        "lacet_demande_max_rad_s": float(
            np.nanmax(np.abs(active["wz_active_demande_rad_s"]))
        ),
        "limite_vitesse_configuree_m_s": args.vmax,
        "vitesse_reference_configuree_m_s": args.vitesse_active,
    }

    pd.DataFrame([active_summary]).to_csv(
        outdir / "synthese_loi_active.csv",
        index=False
    )

    print("\nDiagnostic loi active provisoire (jeu A)")

    for name, value in active_summary.items():
        print(f"  {name}: {value}")

    fig, ax = plt.subplots(2, 1, figsize=(11, 7), sharex=True)

    ax[0].plot(
        t,
        active["norme_v_active_body_m_s"],
        label="Norme vitesse demandée"
    )

    ax[0].axhline(
        args.vmax,
        linestyle="--",
        label="v_max configuré"
    )

    ax[1].plot(
        t,
        active["wz_active_demande_rad_s"],
        label="Lacet demandé"
    )

    ax[0].set_ylabel("Vitesse (m/s)")
    ax[1].set_ylabel("Lacet (rad/s)")
    ax[1].set_xlabel("Temps (s)")

    for a in ax:
        a.grid(True, alpha=0.3)
        a.legend()

    fig.suptitle(
        "Diagnostic provisoire de la loi active adaptée au lacet Tello"
    )

    fig.tight_layout()
    fig.savefig(outdir / "05_diagnostic_loi_active.png", dpi=160)
    plt.close(fig)

    return metric_rows, active_summary


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Validation hors ligne de l'observateur SFM "
            "et diagnostic de loi active."
        )
    )

    parser.add_argument(
        "csv",
        nargs="+",
        help="Un ou plusieurs CSV de campagne."
    )

    parser.add_argument(
        "--z0",
        type=float,
        default=None,
        help="Profondeur initiale de l'observateur (m)."
    )

    parser.add_argument(
        "--init-vicon",
        action="store_true",
        help="Initialise à Z_Vicon_m[0] (optimiste, à signaler)."
    )

    parser.add_argument(
        "--z0-indep",
        type=float,
        default=1.92,
        help="Initialisation indépendante de Vicon (défaut 1.92 m)."
    )

    parser.add_argument("--k", type=float, default=10.0)
    parser.add_argument("--d2", type=float, default=None)

    parser.add_argument(
        "--sortie",
        default="resultats_validation_complete"
    )

    parser.add_argument(
        "--vmax",
        type=float,
        default=0.5,
        help="Saturation configurée de la demande de vitesse (m/s)."
    )

    parser.add_argument(
        "--vitesse-active",
        type=float,
        default=0.3,
        help="Norme de vitesse de référence de la loi active (m/s)."
    )

    parser.add_argument("--k1", type=float, default=10.0)
    parser.add_argument("--k2", type=float, default=10.0)

    parser.add_argument(
        "--gain-centrage",
        type=float,
        default=1.0
    )

    args = parser.parse_args()

    if args.z0 is not None and args.init_vicon:
        parser.error("Choisir --z0 ou --init-vicon, pas les deux.")

    if args.z0 is None and not args.init_vicon:
        print(
            "Initialisation indépendante de Vicon : "
            f"Z0 = {args.z0_indep:.3f} m"
        )

    if args.init_vicon:
        print(
            "ATTENTION : initialisation avec Vicon, "
            "les erreurs sont optimistes."
        )

    all_metrics = []
    all_active = []

    for filename in args.csv:
        path = Path(filename)

        if not path.is_file():
            raise FileNotFoundError(
                f"CSV introuvable : {path}"
            )

        metrics_rows, active_summary = process_file(path, args)

        all_metrics.extend(metrics_rows)
        all_active.append(active_summary)

    root_out = Path(args.sortie)
    root_out.mkdir(parents=True, exist_ok=True)

    pd.DataFrame(all_metrics).to_csv(
        root_out / "synthese_metriques_tous_essais.csv",
        index=False
    )

    pd.DataFrame(all_active).to_csv(
        root_out / "synthese_loi_active_tous_essais.csv",
        index=False
    )

    print("\nTraitement terminé.")
    print(f"Dossier de sortie : {root_out.resolve()}")
    print(
        "Les sorties comprennent les CSV d'estimation, "
        "les métriques et les figures."
    )
    print(
        "IMPORTANT : le diagnostic de loi active est provisoire "
        "tant que la loi Tello réécrite complète "
        "(centrage vertical et contraintes de lacet) n'est pas fixée."
    )


if __name__ == "__main__":
    main()