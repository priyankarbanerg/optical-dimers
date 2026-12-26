import os
import time
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from sys_params import *
from system_ops import *


class TwoPhotonState:
    def __init__(self, system_params, n_refractive_index=1.0):
        self.n = n_refractive_index
        self.system_params = system_params
        self.r1 = -self.system_params.r_vec / 2.0
        self.r2 = self.system_params.r_vec / 2.0
        self.r = np.linalg.norm(self.system_params.r_vec)
        self.r_hat = self.system_params.r_vec / self.r
        self.Gamma_12 = self._calculate_gamma12()
        self.J = self._calculate_J()

    def _calculate_gamma12(self):
        kr = self.system_params.k_q1 * self.r
        d1d2 = np.dot(self.system_params.d1_hat, self.system_params.d2_hat)
        d1r = np.dot(self.system_params.d1_hat, self.r_hat)
        d2r = np.dot(self.system_params.d2_hat, self.r_hat)

        c1 = d1d2 - d1r * d2r
        c2 = d1d2 - 3.0 * d1r * d2r
        return 1.5 * self.system_params.gamma_q1 * (
            c1 * (np.sin(kr) / kr)
            + c2 * (np.cos(kr) / (kr ** 2) - np.sin(kr) / (kr ** 3))
        )

    def _calculate_J(self):
        kr = self.system_params.k_q1 * self.r
        d1d2 = np.dot(self.system_params.d1_hat, self.system_params.d2_hat)
        d1r = np.dot(self.system_params.d1_hat, self.r_hat)
        d2r = np.dot(self.system_params.d2_hat, self.r_hat)

        c1 = d1d2 - d1r * d2r
        c2 = d1d2 - 3.0 * d1r * d2r
        return 0.75 * self.system_params.gamma_q1 * (
            -c1 * (np.cos(kr) / kr)
            + c2 * (np.sin(kr) / (kr ** 2) + np.cos(kr) / (kr ** 3))
        )

    def _khat_from_angles(self, theta, phi):
        return np.array([
            np.sin(theta) * np.cos(phi),
            np.sin(theta) * np.sin(phi),
            np.cos(theta),
        ])

    def _aligned_bases(self, n_L, n_R):
        cross = np.cross(n_L, n_R)
        cross_norm = np.linalg.norm(cross)
        if cross_norm > 1e-12:
            u0 = cross / cross_norm
            return np.array([u0, np.cross(n_L, u0)]), np.array([u0, -np.cross(n_R, u0)])

        ref = np.array([1.0, 0.0, 0.0]) if abs(n_L[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        u0 = ref - np.dot(ref, n_L) * n_L
        u0 = u0 / np.linalg.norm(u0)
        v0 = np.cross(n_L, u0)
        basis = np.array([u0, v0])
        return basis, basis

    def _trapz_weights(self, x):
        w = np.empty_like(x)
        w[0] = 0.5 * (x[1] - x[0])
        w[-1] = 0.5 * (x[-1] - x[-2])
        w[1:-1] = 0.5 * (x[2:] - x[:-2])
        return w

    def _freq_weight_2d(self, omega_k_vals, omega_kp_vals):
        omega0 = self.system_params.omega_q1
        k0 = self.system_params.k_q1
        w_k = self._trapz_weights(omega_k_vals)
        w_kp = self._trapz_weights(omega_kp_vals)
        k_mag = (omega_k_vals / omega0) * k0
        kp_mag = (omega_kp_vals / omega0) * k0
        return (w_k * k_mag ** 2)[:, None] * (w_kp * kp_mag ** 2)[None, :]

    def build_frequency_grid(self, n_per_peak=35, span_tan=0.992):
        """Non-uniform frequency grid (omega > 0) clustered around omega0 +/- V and omega0."""
        omega0 = self.system_params.omega_q1
        gamma0 = self.system_params.gamma_q1
        gamma12 = self.Gamma_12
        V = self.J

        gamma_plus = 0.5 * (gamma0 + gamma12)
        gamma_minus = 0.5 * (gamma0 - gamma12)

        u = np.linspace(-0.5 * np.pi * span_tan, 0.5 * np.pi * span_tan, n_per_peak)
        tan_u = np.tan(u)

        clusters = [
            omega0 + V + gamma_plus * tan_u,
            omega0 - V + gamma_minus * tan_u,
            omega0 + V + gamma0 * tan_u,
            omega0 - V + gamma0 * tan_u,
            omega0 + gamma0 * tan_u,
        ]
        grid = np.unique(np.concatenate(clusters))
        return grid[grid > 0.0]

    def _phi_on_freq_grid(self, k_hat, kp_hat, pols_k, pols_kp, omega_k_vals, omega_kp_vals):
        """
        Symmetric two-photon field-detection amplitude Phi_{s,s'}(omega_k, omega_kp)
        = epsilon(ks, k's') * c_{ks,k's'}^{gg}(infty) of shape (2, 2, Nk, Nkp), Eq. (8).
        """
        omega0 = self.system_params.omega_q1
        gamma0 = self.system_params.gamma_q1
        gamma12 = self.Gamma_12
        V = self.J
        k0 = self.system_params.k_q1

        k_mag = (omega_k_vals / omega0) * k0
        kp_mag = (omega_kp_vals / omega0) * k0

        d1_k = pols_k @ self.system_params.d1_hat
        d2_k = pols_k @ self.system_params.d2_hat
        d1_kp = pols_kp @ self.system_params.d1_hat
        d2_kp = pols_kp @ self.system_params.d2_hat

        pref_scale = self.system_params.constants.hbar_ps / (
            2.0 * self.system_params.constants.hbar * self.system_params.constants.eps_0 * (self.n ** 2)
        )
        pref_k = np.sqrt(omega_k_vals * pref_scale)
        pref_kp = np.sqrt(omega_kp_vals * pref_scale)

        phase1_k = np.exp(-1j * k_mag * np.dot(k_hat, self.r1))
        phase2_k = np.exp(-1j * k_mag * np.dot(k_hat, self.r2))
        phase1_kp = np.exp(-1j * kp_mag * np.dot(kp_hat, self.r1))
        phase2_kp = np.exp(-1j * kp_mag * np.dot(kp_hat, self.r2))

        g1k_star = 1j * d1_k[:, None] * (pref_k * phase1_k)[None, :]
        g2k_star = 1j * d2_k[:, None] * (pref_k * phase2_k)[None, :]
        g1kp_star = 1j * d1_kp[:, None] * (pref_kp * phase1_kp)[None, :]
        g2kp_star = 1j * d2_kp[:, None] * (pref_kp * phase2_kp)[None, :]

        gS_k = g1k_star + g2k_star
        gA_k = g1k_star - g2k_star
        gS_kp = g1kp_star + g2kp_star
        gA_kp = g1kp_star - g2kp_star

        D_k_plus = 0.5 * (gamma0 + gamma12) + 1j * (omega0 + V - omega_k_vals)
        D_k_minus = 0.5 * (gamma0 - gamma12) + 1j * (omega0 - V - omega_k_vals)
        D_kp_plus = 0.5 * (gamma0 + gamma12) + 1j * (omega0 + V - omega_kp_vals)
        D_kp_minus = 0.5 * (gamma0 - gamma12) + 1j * (omega0 - V - omega_kp_vals)
        D_0 = gamma0 + 1j * (2.0 * omega0 - omega_k_vals[:, None] - omega_kp_vals[None, :])

        F_plus = (1.0 / D_0) * (1.0 / D_k_plus[:, None] + 1.0 / D_kp_plus[None, :])
        F_minus = (1.0 / D_0) * (1.0 / D_k_minus[:, None] + 1.0 / D_kp_minus[None, :])

        return 0.5 * (
            -gS_k[:, None, :, None] * gS_kp[None, :, None, :] * F_plus[None, None, :, :]
            + gA_k[:, None, :, None] * gA_kp[None, :, None, :] * F_minus[None, None, :, :]
        )

    def cgg_amplitude(self, theta, phi, omega_k, theta_p, phi_p, omega_kp):
        """
        Steady-state two-photon probability amplitude c_{ks,k's'}^{gg}(infty)
        for all four polarization pairs (s, s') in {0, 1}^2, shape (2, 2).
        """
        k_hat = self._khat_from_angles(theta, phi)
        kp_hat = self._khat_from_angles(theta_p, phi_p)
        pols_k, pols_kp = self._aligned_bases(k_hat, kp_hat)

        phi_amp = self._phi_on_freq_grid(
            k_hat, kp_hat, pols_k, pols_kp,
            np.array([omega_k], dtype=float),
            np.array([omega_kp], dtype=float),
        )[:, :, 0, 0]

        k_vec = (omega_k / self.system_params.omega_q1) * self.system_params.k_q1 * k_hat
        kp_vec = (omega_kp / self.system_params.omega_q1) * self.system_params.k_q1 * kp_hat

        eps_mat = np.ones((2, 2), dtype=float)
        if np.allclose(k_vec, kp_vec):
            eps_mat[0, 0] = 2.0
            eps_mat[1, 1] = 2.0

        return phi_amp / eps_mat

    def probability_density(self, theta, phi, omega_k, theta_p, phi_p, omega_kp):
        """Unpolarized two-photon emission probability density P(k; k'), Eq. (17)."""
        k_mag = (omega_k / self.system_params.omega_q1) * self.system_params.k_q1
        kp_mag = (omega_kp / self.system_params.omega_q1) * self.system_params.k_q1
        amp = self.cgg_amplitude(theta, phi, omega_k, theta_p, phi_p, omega_kp)
        return ((k_mag ** 2) * (kp_mag ** 2) / ((2.0 * np.pi) ** 6)) * np.sum(np.abs(amp) ** 2)

    def integrate_amplitudes(self, theta1, phi1, theta_p1, phi_p1,
                             theta2, phi2, theta_p2, phi_p2,
                             omega_k_vals, omega_kp_vals):
        """
        Polarization-traced 2D frequency integral:
        sum_{s,s'} int d(omega_k) d(omega_kp) k^2 k'^2 Phi_1(s,s') Phi_2^*(s,s').
        """
        weight_2d = self._freq_weight_2d(omega_k_vals, omega_kp_vals)

        k_hat1 = self._khat_from_angles(theta1, phi1)
        k_hat2 = self._khat_from_angles(theta2, phi2)
        kp_hat1 = self._khat_from_angles(theta_p1, phi_p1)
        kp_hat2 = self._khat_from_angles(theta_p2, phi_p2)

        pols_1, pols_2 = self._aligned_bases(k_hat1, k_hat2)
        pols_p1, pols_p2 = self._aligned_bases(kp_hat1, kp_hat2)

        amp1 = self._phi_on_freq_grid(k_hat1, kp_hat1, pols_1, pols_p1, omega_k_vals, omega_kp_vals)
        amp2 = self._phi_on_freq_grid(k_hat2, kp_hat2, pols_2, pols_p2, omega_k_vals, omega_kp_vals)

        return np.sum(amp1 * np.conj(amp2) * weight_2d[None, None, :, :])

    def get_4x4_density_matrix(self, theta_Le, phi_Le, theta_Re, phi_Re,
                               theta_Ll, phi_Ll, theta_Rl, phi_Rl,
                               omega_k_vals, omega_kp_vals):
        """
        Unnormalized 4x4 two-photon path density matrix in basis
        {|Le,Ll>, |Le,Rl>, |Re,Ll>, |Re,Rl>} with polarization traced out.
        """
        weight_2d = self._freq_weight_2d(omega_k_vals, omega_kp_vals)

        k_Le = self._khat_from_angles(theta_Le, phi_Le)
        k_Re = self._khat_from_angles(theta_Re, phi_Re)
        k_Ll = self._khat_from_angles(theta_Ll, phi_Ll)
        k_Rl = self._khat_from_angles(theta_Rl, phi_Rl)

        pols_Le, pols_Re = self._aligned_bases(k_Le, k_Re)
        pols_Ll, pols_Rl = self._aligned_bases(k_Ll, k_Rl)

        early = ((k_Le, pols_Le), (k_Re, pols_Re))
        late = ((k_Ll, pols_Ll), (k_Rl, pols_Rl))

        amps = np.stack([
            self._phi_on_freq_grid(k_W, k_Y, pols_W, pols_Y, omega_k_vals, omega_kp_vals)
            for k_W, pols_W in early
            for k_Y, pols_Y in late
        ], axis=0)

        return np.einsum("asrij,bsrij,ij->ab", amps, np.conj(amps), weight_2d, optimize=True)


# =====================================================================
# WORKER FUNCTIONS
# =====================================================================

def _compute_16_state_batch(args):
    batch, solver_ss, w_k_vals, w_kp_vals = args
    local_results = []
    for i, j, ph_L, th_L in batch:
        th_R = np.pi - th_L
        ph_R = (ph_L + np.pi) % (2.0 * np.pi)
        rho_local = solver_ss.get_4x4_density_matrix(
            th_L, ph_L, th_R, ph_R,
            th_L, ph_L, th_R, ph_R,
            w_k_vals, w_kp_vals,
        )
        local_results.append((i, j, rho_local))
    return local_results


def _compute_rhod(args):
    d_nm, config_params, E_q1_eV, E_q2_eV, perp = args
    constants = Constants()
    system_params = SystemParameters(
        constants=constants,
        config_params=config_params,
        E_q1_eV=E_q1_eV,
        E_q2_eV=E_q2_eV,
        r_nm=d_nm,
    )
    system_params.calculate_parameters()

    solver_ss = TwoPhotonState(system_params)
    omega_vals = solver_ss.build_frequency_grid(n_per_peak=35)

    perp = np.asarray(perp, dtype=float)
    perp = perp / np.linalg.norm(perp)
    th_L = np.arccos(np.clip(perp[2], -1.0, 1.0))
    ph_L = np.arctan2(perp[1], perp[0])
    th_R = np.pi - th_L
    ph_R = (ph_L + np.pi) % (2.0 * np.pi)

    rho_mat = solver_ss.get_4x4_density_matrix(
        th_L, ph_L, th_R, ph_R,
        th_L, ph_L, th_R, ph_R,
        omega_vals, omega_vals,
    )
    return rho_mat


def compute_antipodal_rho_grid(solver_ss, theta_vals, phi_vals, chunk_size=10):
    """Compute complex 4x4 antipodal density matrices of shape (n_phi, n_theta, 4, 4)."""
    n_phi, n_theta = len(phi_vals), len(theta_vals)
    rho_grid = np.zeros((n_phi, n_theta, 4, 4), dtype=complex)
    omega_vals = solver_ss.build_frequency_grid(n_per_peak=35)

    tasks = [(i, j, phi_vals[i], theta_vals[j]) for i in range(n_phi) for j in range(n_theta)]
    chunks = [
        (tasks[k:k + chunk_size], solver_ss, omega_vals, omega_vals)
        for k in range(0, len(tasks), chunk_size)
    ]

    num_workers = max(1, os.cpu_count() - 1)
    print(f"Calculating antipodal 4x4 density matrix over {n_phi}x{n_theta} grid...")
    with ProcessPoolExecutor(max_workers=num_workers) as executor:
        for batch_res in executor.map(_compute_16_state_batch, chunks):
            for i, j, rho_mat in batch_res:
                rho_grid[i, j] = rho_mat

    return rho_grid


# =====================================================================
# PLOTTING ROUTINES
# =====================================================================

def plot_concurrence_sphere(rho_grid, solver_ss, theta_vals, phi_vals):
    n_phi, n_theta = len(phi_vals), len(theta_vals)
    C_map = np.zeros((n_phi, n_theta))

    for i in range(n_phi):
        for j in range(n_theta):
            rho = rho_grid[i, j]
            tr = np.real(np.trace(rho))
            C_map[i, j] = concurrence(rho / tr) if tr > 1e-12 else 0.0

    phi_grid, theta_grid = np.meshgrid(phi_vals, theta_vals, indexing="ij")
    X = np.sin(theta_grid) * np.cos(phi_grid)
    Y = np.sin(theta_grid) * np.sin(phi_grid)
    Z = np.cos(theta_grid)

    cmap = plt.cm.afmhot
    fig = plt.figure(figsize=(10, 8))
    ax = fig.add_subplot(111, projection="3d")
    ax.plot_surface(
        X, Y, Z, facecolors=cmap(C_map),
        rstride=1, cstride=1, antialiased=True, shade=False,
    )

    d = 1.3
    ax.quiver(0, 0, 0, d, 0, 0, color="red", linewidth=2.5, arrow_length_ratio=0.12)
    ax.quiver(0, 0, 0, 0, d, 0, color="green", linewidth=2.5, arrow_length_ratio=0.12)
    ax.quiver(0, 0, 0, 0, 0, d, color="blue", linewidth=2.5, arrow_length_ratio=0.12)
    ax.text(d + 0.1, 0, 0, "x", color="red", fontsize=14, weight="bold")
    ax.text(0, d + 0.1, 0, "y", color="green", fontsize=14, weight="bold")
    ax.text(0, 0, d + 0.1, "z", color="blue", fontsize=14, weight="bold")

    ax.set_axis_off()
    ax.set_box_aspect([1, 1, 1])
    ax.view_init(elev=40, azim=45)

    sm = plt.cm.ScalarMappable(cmap=cmap)
    sm.set_array([])
    sm.set_clim(0.0, 1.0)
    plt.colorbar(sm, ax=ax, shrink=0.5, aspect=15, label="Concurrence")

    r_over_lam = solver_ss.r * solver_ss.system_params.k_q1 / (2.0 * np.pi)
    plt.title(rf"Two-Photon Concurrence (WW) | d = {r_over_lam:.2f}$\lambda$", fontsize=14, pad=20)
    plt.show()


def plot_density_matrix_grid(rho_grid, perp, theta_vals, phi_vals):
    print("Generating Plotly 4x4 density matrix grid...")
    n_phi, n_theta = len(phi_vals), len(theta_vals)
    rho_grid_data = np.moveaxis(np.abs(rho_grid).reshape(n_phi, n_theta, 16), -1, 0)

    phi_grid, theta_grid = np.meshgrid(phi_vals, theta_vals, indexing="ij")
    X = np.sin(theta_grid) * np.cos(phi_grid)
    Y = np.sin(theta_grid) * np.sin(phi_grid)
    Z = np.cos(theta_grid)

    titles = [rf"$\rho_{{{i // 4},{i % 4}}}$" for i in range(16)]
    fig = make_subplots(
        rows=4, cols=4,
        specs=[[{"type": "surface"}] * 4] * 4,
        subplot_titles=titles,
        horizontal_spacing=0.01, vertical_spacing=0.04,
    )

    d = 1.3
    perp_hat = perp / np.linalg.norm(perp)
    static_traces = [
        go.Scatter3d(x=[0, d], y=[0, 0], z=[0, 0], mode="lines", line=dict(color="red", width=3), showlegend=False, hoverinfo="skip"),
        go.Scatter3d(x=[0, 0], y=[0, d], z=[0, 0], mode="lines", line=dict(color="green", width=3), showlegend=False, hoverinfo="skip"),
        go.Scatter3d(x=[0, 0], y=[0, 0], z=[0, d], mode="lines", line=dict(color="blue", width=3), showlegend=False, hoverinfo="skip"),
        go.Scatter3d(
            x=[0, 1.1 * perp_hat[0]],
            y=[0, 1.1 * perp_hat[1]],
            z=[0, 1.1 * perp_hat[2]],
            mode="lines+markers", line=dict(color="cyan", width=4), marker=dict(size=4),
            showlegend=False, hoverinfo="skip",
        ),
        go.Scatter3d(
            x=[0, -1.1 * perp_hat[0]],
            y=[0, -1.1 * perp_hat[1]],
            z=[0, -1.1 * perp_hat[2]],
            mode="lines+markers", line=dict(color="magenta", width=4), marker=dict(size=4),
            showlegend=False, hoverinfo="skip",
        ),
    ]

    for i in range(16):
        r, c = i // 4 + 1, i % 4 + 1
        max_val = np.max(rho_grid_data[i])
        val_surface = rho_grid_data[i] / max_val if max_val > 1e-15 else rho_grid_data[i]

        fig.add_trace(
            go.Surface(
                x=X, y=Y, z=Z,
                surfacecolor=val_surface,
                colorscale="Solar",
                cmin=0.0, cmax=1.0,
                showscale=(i == 3),
                colorbar=dict(thickness=15, len=0.5, x=1.05, y=0.8, title="Norm Amp") if i == 3 else None,
                lighting=dict(ambient=1), hoverinfo="none",
            ),
            row=r, col=c,
        )
        for trace in static_traces:
            fig.add_trace(trace, row=r, col=c)

    fig.update_layout(
        height=1000, width=1000,
        margin=dict(l=20, r=100, t=50, b=30),
        title_text=f"Normalized Antipodal Density Matrix Map (k_R = -k_L) | Ref = +/-{np.round(perp_hat, 2)}",
        title_x=0.5,
    )

    common_scene = dict(
        xaxis=dict(visible=False, range=[-1.4, 1.4]),
        yaxis=dict(visible=False, range=[-1.4, 1.4]),
        zaxis=dict(visible=False, range=[-1.4, 1.4]),
        aspectratio=dict(x=1, y=1, z=1),
        camera=dict(eye=dict(x=0.8, y=0.8, z=0.8)),
    )
    for i in range(1, 17):
        scene_id = f"scene{i}" if i > 1 else "scene"
        fig.layout[scene_id].update(common_scene)

    fig.show()


def plot_concurrence_vs_distance(config_params, E_q1_eV, E_q2_eV, perp,
                                 distances_nm=np.linspace(2, 2000, 100)):
    print(f"Calculating distance sweep across {len(distances_nm)} points...")
    args_list = [
        (d_nm, config_params, E_q1_eV, E_q2_eV, perp)
        for d_nm in distances_nm
    ]

    num_workers = max(1, os.cpu_count() - 1)
    with ProcessPoolExecutor(max_workers=num_workers) as executor:
        results = list(executor.map(_compute_rhod, args_list))

    concurrences = np.empty(len(distances_nm), dtype=float)
    for idx, rho in enumerate(results):
        rho_norm = rho / np.real(np.trace(rho))
        concurrences[idx] = concurrence(rho_norm)

    # distances_m = distances_nm * 1e-9
    # uncoupled_ww_curve = (np.sin(k_wavevector * distances_m) ** 2) / (
    #     1.0 + np.cos(k_wavevector * distances_m) ** 2
    # )
    # user_ref_curve = (1.0 - np.cos(2.0 * k_wavevector * distances_m)) / 2.0

    plt.figure(figsize=(8, 6))
    plt.plot(distances_nm, concurrences, label="Simulated Concurrence",
             color="blue", marker="o", markersize=5, linestyle="-", linewidth=1.5, markevery=5)
    # plt.plot(distances_nm, uncoupled_ww_curve,
    #          label=r"Uncoupled WW limit: $\sin^2(kr) / (1 + \cos^2(kr))$",
    #          color="green", linestyle="-.", linewidth=2)
    # plt.plot(distances_nm, user_ref_curve,
    #          label=r"Reference: $(1 - \cos[2kr]) / 2$",
    #          color="red", linestyle="--", linewidth=2)

    plt.title("Steady-State Concurrence vs. Emitter Distance (antipodal detection)")
    plt.xlabel("Distance (nm)", fontsize=12)
    plt.ylabel(r"Concurrence $\mathcal{C}$", fontsize=12)
    plt.ylim(-0.05, 1.05)
    plt.grid(True, linestyle=":", alpha=0.7)
    plt.legend(loc="best", fontsize=11)
    plt.tight_layout()
    # plt.savefig('two-photon-state-concurrence.jpg', dpi=300)
    plt.show()


if __name__ == "__main__":
    t0 = time.time()
    config_name = "J"
    E_q1_eV = 1.6
    E_q2_eV = 1.6
    n_quarter_waves = 1  # separation r = n_quarter_waves * (lambda / 4)

    PERP_VECTORS = {
        "H": np.array([0.0, 0.0, 1.0]),
        "J": np.array([1.0, 0.0, 1.0]),
        "ortho": np.array([0.0, 0.0, 1.0]),
        "45": np.array([0.0, 0.0, 1.0]),
    }
    perp = PERP_VECTORS[config_name]

    config_params = ConfigParameters(
        config_name=config_name,
        mode="weak",
        pump="none",
        data_dir="files/dipole_positions/",
    )
    constants = Constants()

    ref_params = SystemParameters(
        constants=constants,
        config_params=config_params,
        E_q1_eV=E_q1_eV,
        E_q2_eV=E_q2_eV,
        r_nm=1.0,
    )
    ref_params.calculate_parameters()
    wavelength_nm = (2.0 * np.pi / ref_params.k_q1) * 1e9
    r_nm = n_quarter_waves * (wavelength_nm / 4.0)

    system_params = SystemParameters(
        constants=constants,
        config_params=config_params,
        E_q1_eV=E_q1_eV,
        E_q2_eV=E_q2_eV,
        r_nm=r_nm,
    )
    system_params.calculate_parameters()

    n_phi, n_theta = 25, 25
    theta_vals = np.linspace(0.0, np.pi, n_theta)
    phi_vals = np.linspace(0.0, 2.0 * np.pi, n_phi)

    solver_ss = TwoPhotonState(system_params)
    rho_grid = compute_antipodal_rho_grid(solver_ss, theta_vals, phi_vals)

    # plot_single_sphere(solver_ss, perp, theta_vals, phi_vals, calc_mode="integrate")

    # 1. 3D antipodal concurrence distribution
    plot_concurrence_sphere(rho_grid, solver_ss, theta_vals, phi_vals)

    # 2. Full 4x4 antipodal density matrix mapped onto 16 unit spheres
    plot_density_matrix_grid(rho_grid, perp, theta_vals, phi_vals)

    # 3. Concurrence vs. interemitter distance sweep
    plot_concurrence_vs_distance(
        config_params,
        E_q1_eV,
        E_q2_eV,
        perp,
        distances_nm=np.linspace(2, 1000, 200),
    )

    print(time.time() - t0, "seconds")
