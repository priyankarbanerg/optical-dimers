import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm, null_space, eig, eigh
from scipy.integrate import cumulative_trapezoid

from system_ops import SystemOperators, orthogonal_vectors

class CoreAnalysis:
    """
    Shared dynamical and operator data for optical-dimer analyses.

    Builds the Liouvillian and propagator, initializes the density matrix, and
    prepares state projections and directional emission operators in the
    Hamiltonian eigenbasis.

    Parameters
    ----------
    system_params : object
        System configuration and dipole parameters.
    BR_calculator : object
        Bloch-Redfield calculator providing ``H``, ``ekets``, and
        ``total_BR_tensor()``.
    rates : object
        Rate calculator providing ``kappa()``.
    final_time : float
        Final time for propagation.
    steps : int
        Number of time points and propagation steps.
    rho_init : np.ndarray
        Initial density matrix in the Hamiltonian eigenbasis.
    ss_method : str, optional
        Steady-state method: ``'null_space'`` or ``'propagate'``. If omitted,
        ``rho_init`` is used.

    Attributes
    ----------
    L : np.ndarray
        Total Bloch-Redfield Liouvillian.
    P : np.ndarray
        One-step propagator.
    rho : np.ndarray
        Starting density matrix for subsequent analyses.
    times : np.ndarray
        Propagation time grid.
    dim : int
        Hilbert-space dimension inferred from the Hamiltonian.
    """
    def __init__(self, system_params, BR_calculator, rates, final_time: float, steps: int, rho_init: np.ndarray, ss_method: str = None):
        self.system_params = system_params
        self.BR_calculator = BR_calculator
        self.rates = rates
        self.H = BR_calculator.H
        self.dim = len(self.H)
        self.ekets = BR_calculator.ekets

        self.tf = final_time
        self.steps = steps
        self.dt = self.tf / (self.steps - 1) if self.steps > 1 else 0.0
        self.times = np.linspace(0, self.tf, self.steps)

        self.L = self.BR_calculator.total_BR_tensor() 
        self.P = expm(self.L * self.dt) if self.steps > 1 else np.eye(self.dim**2, dtype=complex)
        self.kappa = self.rates.kappa()
 
        if ss_method is not None:
            self.rho = self._compute_steady_state(rho_init, method=ss_method)
        else:
            self.rho = rho_init.copy()

        self._initialize_projections()

    def _compute_steady_state(self, rho_init: np.ndarray, method: str) -> np.ndarray:
        """
        Evaluate the steady-state density matrix.
        This method calculates a stationary state of the system by either finding the null space of the Liouvillian or by propagating the initial state over a long time.
        
        Parameters
        ----------
        rho_init : np.ndarray
            The initial density matrix.
        method : str
            The method to compute the steady state. Options are 'null_space' or 'propagate'.
            - 'null_space': Computes the null space of the Liouvillian to find the steady state.
            - 'propagate': Propagates the initial state over a long time to reach the steady state.
        
        Returns
        -------
        np.ndarray
            The steady-state density matrix.
            
        Raises
        ------
        ValueError
            If the specified method is not recognized or if the null space evaluation fails to return a valid steady state.
        """
        if method == 'null_space':
            ns = null_space(self.L, rcond=1e-12)
            if ns.size > 0:
                rho_ss = np.reshape(ns[:, 0], (self.dim, self.dim))
                rho_ss = 0.5 * (rho_ss + rho_ss.conj().T)
                tr = np.trace(rho_ss)
                if not np.isclose(tr, 0.0):
                    return rho_ss / tr
            raise ValueError("Null space evaluation failed to return a valid steady state.")

        elif method == 'propagate':
            t_long = 1.0e5 * self.tf if self.tf > 0 else 1.0e5
            P_long = expm(self.L * t_long)
            
            rho_init_vec = np.reshape(rho_init, (self.dim**2, 1))
            rho_ss_vec = P_long @ rho_init_vec
            
            rho_ss = np.reshape(rho_ss_vec, (self.dim, self.dim))
            rho_ss = 0.5 * (rho_ss + rho_ss.conj().T)
            return rho_ss / np.trace(rho_ss)

        else:
            raise ValueError(f"Unknown steady state method: {method}. Expected 'null_space' or 'propagate'.")
    
    def _initialize_projections(self):
        """
        Initialize projection operators for key states in the Hamiltonian eigenbasis.
        
        This method defines the projection operators for the ground state, singly excited states, doubly excited state, bright state, and dark state. These projections are used for calculating populations and intensities in the system.
        """
        
        J_scaled = self.system_params.J * self.kappa**2 + 1.0e-8
        detun = 0.0 # Evaluate relative detuning parameter here
        eta = np.sqrt(detun**2 + J_scaled**2)
        chi = np.arcsin(J_scaled / eta)

        self.psi_g1g2 = np.array([0, 0, 0, 1], dtype=complex)
        self.psi_e1g2 = np.array([0, 0, 1, 0], dtype=complex)
        self.psi_e2g1 = np.array([0, 1, 0, 0], dtype=complex)
        self.psi_e1e2 = np.array([1, 0, 0, 0], dtype=complex)

        if self.system_params.J >= 0:
            self.psi_bright = np.cos(chi / 2) * self.psi_e1g2 + np.sin(chi / 2) * self.psi_e2g1
            self.psi_dark = -np.sin(chi / 2) * self.psi_e1g2 + np.cos(chi / 2) * self.psi_e2g1
        else:
            self.psi_bright = -np.sin(chi / 2) * self.psi_e1g2 + np.cos(chi / 2) * self.psi_e2g1
            self.psi_dark = np.cos(chi / 2) * self.psi_e1g2 + np.sin(chi / 2) * self.psi_e2g1

        def to_eigenbasis(psi_a, psi_b=None):
            if psi_b is None:
                psi_b = psi_a
            proj_site = np.outer(psi_a, psi_b.conj())
            return self.ekets.conj().T @ proj_site @ self.ekets

        self.proj_g1g2 = to_eigenbasis(self.psi_g1g2)
        self.proj_e1g2 = to_eigenbasis(self.psi_e1g2)
        self.proj_e2g1 = to_eigenbasis(self.psi_e2g1)
        self.proj_e1e2 = to_eigenbasis(self.psi_e1e2)
        self.proj_bright = to_eigenbasis(self.psi_bright)
        self.proj_dark = to_eigenbasis(self.psi_dark)

        self.proj_e2g1e1g2 = to_eigenbasis(self.psi_e2g1, self.psi_e1g2)
        self.proj_e1g2e2g1 = to_eigenbasis(self.psi_e1g2, self.psi_e2g1)
        
        
    def calculate_population(self, state: str) -> np.ndarray:
        """
        Calculate the population of a specified state over time.
        
        This method evaluates the population of a given state (ground, singly excited, doubly excited, bright, or dark) at each time step by propagating the density matrix and applying the corresponding projection operator.
        
        Parameters
        ----------
        state : str
            The state for which to calculate the population. Options are 'ground', 'doubly excited', 'bright', or 'dark'.
        
        Returns
        ------- 
        np.ndarray
            An array of populations for the specified state at each time step.
            
        Raises
        ------
        ValueError
            If the specified state is not recognized.
        """
        
        proj_dict = {
            'ground': self.proj_g1g2,
            'doubly excited': self.proj_e1e2,
            'bright': self.proj_bright,
            'dark': self.proj_dark
        }
        if state not in proj_dict:
            raise ValueError(f"Unknown state parameter: {state}")

        proj = proj_dict[state]
        population = np.zeros(self.steps)
        rho_current = self.rho.copy()

        for i in range(self.steps):
            population[i] = np.real(np.trace(proj @ rho_current))
            rho_vec = np.reshape(rho_current, (self.dim**2, 1))
            rho_current = np.reshape(self.P @ rho_vec, (self.dim, self.dim))

        return population

    def calculate_intensity(self) -> np.ndarray:
        norm_intensity = np.zeros(self.steps)
        rho_current = self.rho.copy()

        cross_weight = np.dot(self.system_params.d1_hat, self.system_params.d2_hat)

        for i in range(self.steps):
            int_e1g2 = np.real(np.trace(self.proj_e1g2 @ rho_current))
            int_e2g1 = np.real(np.trace(self.proj_e2g1 @ rho_current))
            int_cross1 = np.real(np.trace(self.proj_e2g1e1g2 @ rho_current)) * cross_weight
            int_cross2 = np.real(np.trace(self.proj_e1g2e2g1 @ rho_current)) * cross_weight
            int_e1e2 = 2.0 * np.real(np.trace(self.proj_e1e2 @ rho_current))

            norm_intensity[i] = int_e1g2 + int_e2g1 + int_cross1 + int_cross2 + int_e1e2

            rho_vec = np.reshape(rho_current, (self.dim**2, 1))
            rho_current = np.reshape(self.P @ rho_vec, (self.dim, self.dim))

        return norm_intensity
    
    def _directional_projection(
        self,
        theta: float | np.ndarray,
        phi: float | np.ndarray,
        aperture_basis: tuple[np.ndarray, np.ndarray, np.ndarray] = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Evaluate wavevectors and signed transverse dipole projections for emission directions."""
        theta = np.atleast_1d(theta)
        phi = np.atleast_1d(phi)

        k_hat = np.array([
            np.cos(phi) * np.sin(theta),
            np.sin(phi) * np.sin(theta),
            np.cos(theta)
        ])
        k_vec = self.system_params.k_q1 * k_hat

        if aperture_basis is None:
            e_1 = np.array([
                np.cos(theta) * np.cos(phi),
                np.cos(theta) * np.sin(phi),
                -np.sin(theta)
            ])
            e_2 = np.array([
                -np.sin(phi),
                np.cos(phi),
                np.zeros_like(theta)
            ])
        else:
            n_hat, u0, v0 = aperture_basis
            denom = 1.0 + n_hat @ k_hat
            nk = n_hat[:, None] + k_hat
            e_1 = u0[:, None] - ((u0 @ k_hat) / denom)[None, :] * nk
            e_2 = v0[:, None] - ((v0 @ k_hat) / denom)[None, :] * nk

        d1 = self.system_params.d1_hat
        d2 = self.system_params.d2_hat

        c1_pol = np.stack([d1 @ e_1, d1 @ e_2], axis=1)
        c2_pol = np.stack([d2 @ e_1, d2 @ e_2], axis=1)

        return k_vec, c1_pol, c2_pol

    def make_sigma_ops(
        self,
        theta: float | np.ndarray,
        phi: float | np.ndarray,
        vectorised: bool = False,
        aperture_basis: tuple[np.ndarray, np.ndarray, np.ndarray] = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        is_scalar = np.isscalar(theta)
        theta = np.atleast_1d(theta)
        phi = np.atleast_1d(phi)

        k_vec, c1_pol, c2_pol = self._directional_projection(theta, phi, aperture_basis=aperture_basis)
        phase = np.dot(self.system_params.r_vec, k_vec)

        sm1_bare = np.outer(self.psi_g1g2, self.psi_e1g2.conj()) + np.outer(self.psi_e2g1, self.psi_e1e2.conj())
        sm2_bare = np.outer(self.psi_g1g2, self.psi_e2g1.conj()) + np.outer(self.psi_e1g2, self.psi_e1e2.conj())

        sm1_trans = self.ekets.conj().T @ sm1_bare @ self.ekets
        sm2_trans = self.ekets.conj().T @ sm2_bare @ self.ekets

        c1 = c1_pol * np.exp(1j * phase[:, None] / 2)
        c2 = c2_pol * np.exp(-1j * phase[:, None] / 2)

        N = len(theta)

        if vectorised:
            sm = np.zeros((N, 2, 2, self.dim, self.dim), dtype=complex)
            sm[:, :, 0, :, :] = c1[:, :, None, None] * sm1_trans
            sm[:, :, 1, :, :] = c2[:, :, None, None] * sm2_trans
            sp = sm.conj().transpose(0, 1, 2, 4, 3)
        else:
            sm = c1[:, :, None, None] * sm1_trans + c2[:, :, None, None] * sm2_trans
            sp = sm.conj().transpose(0, 1, 3, 2)

        if is_scalar:
            return sm[0], sp[0]

        return sm, sp


class OpticalDimerAnalysis:
    """
    Calculate directional emission and photon correlations for an optical dimer.

    Uses a :class:`CoreAnalysis` instance for the system state and propagation.
    """
    def __init__(self, core_analysis):
        """Store the shared analysis engine."""
        self.core = core_analysis
        self.system_ops = SystemOperators(core_analysis.system_params, core_analysis.rates)

    def intensity_distribution(self, theta: float, phi: float) -> np.ndarray:
        """
        Calculate the time-dependent emission intensity in one direction.

        Parameters
        ----------
        theta, phi : float
            Polar and azimuthal emission angles.

        Returns
        -------
        np.ndarray
            Normalized directional intensity over the time grid stored by ``CoreAnalysis``.
        """
        sm, sp = self.core.make_sigma_ops(theta, phi, vectorised=False)
        pol_op = np.sum(sp @ sm, axis=0)

        rho_current = self.core.rho.copy()
        rho_vec = np.reshape(rho_current, (self.core.dim**2, 1))

        intensity = np.zeros(self.core.steps)

        k_vec, c1_pol, c2_pol = self.core._directional_projection(theta, phi)

        delta = self.system_ops.laser_detuning
        k_vec = k_vec[:, 0]
        c1_pol = c1_pol[0]
        c2_pol = c2_pol[0]
        c1_sq = np.dot(c1_pol, c1_pol)
        c2_sq = np.dot(c2_pol, c2_pol)
        c12 = np.dot(c1_pol, c2_pol)

        dipole_norm_sq = self.core.system_params.d_1**2 + self.core.system_params.d_2**2

        for i in range(self.core.steps):
            phase = np.dot(self.core.system_params.r_vec, k_vec)
            I_12 = (
                c1_sq * self.system_ops.Omega_2**2
                + c2_sq * self.system_ops.Omega_1**2
                + 2 * c12 * self.system_ops.Omega_1 * self.system_ops.Omega_2 * np.cos(phase)
            )

            intensity[i] = (dipole_norm_sq - 6 * I_12 / delta**2) * delta**3 * np.real(np.trace(pol_op @ rho_current))

            rho_vec = self.core.P @ rho_vec
            rho_current = np.reshape(rho_vec, (self.core.dim, self.core.dim))

        return intensity / intensity[-1]

    def G2_delay(self, theta: float, phi: float, theta_p: float, phi_p: float) -> np.ndarray:
        """
        Calculate the unnormalized time-delayed second-order correlation.

        Parameters
        ----------
        theta, phi : float
            Angles of the first photon detection direction.
        theta_p, phi_p : float
            Angles of the second photon detection direction.

        Returns
        -------
        np.ndarray
            Correlation values over the time grid stored by ``CoreAnalysis``.
        """
        sm_k, sp_k = self.core.make_sigma_ops(theta, phi, vectorised=False)
        sm_kp, sp_kp = self.core.make_sigma_ops(theta_p, phi_p, vectorised=False)

        G2_tau = np.zeros(self.core.steps)

        rho_qr = np.sum(sm_k @ self.core.rho @ sp_k, axis=0)
        late_op = np.sum(sp_kp @ sm_kp, axis=0)
        rho_current = rho_qr.copy()
        rho_vec = np.reshape(rho_current, (self.core.dim**2, 1))

        for i in range(self.core.steps):
            G2_tau[i] = np.real(np.trace(late_op @ rho_current))

            rho_vec = self.core.P @ rho_vec
            rho_current = np.reshape(rho_vec, (self.core.dim, self.core.dim))

        return G2_tau

class EntanglementAnalysis:
    """
    Calculate bipartite two-photon density matrices.

    Uses a :class:`CoreAnalysis` instance for the system dynamics and
    propagation between photon emissions.
    """
    def __init__(self, core_analysis, tau_final: float, tau_steps: int):
        """Store the analysis engine and configure the photon-delay grid."""
        self.core = core_analysis
        self.tauf = tau_final
        self.tau_steps = tau_steps
        self.dtau = self.tauf / (self.tau_steps - 1) if self.tau_steps > 1 else 0.0
        self.tau_times = np.linspace(0, self.tauf, self.tau_steps)
         
        self.P_tau = expm(self.core.L * self.dtau) if self.tau_steps > 1 else np.eye(self.core.dim**2, dtype=complex)

    def two_photon_density_matrix(self, theta_L1, phi_L1, theta_R1, phi_R1,
                                  theta_L2=None, phi_L2=None, theta_R2=None, phi_R2=None):
        """
        Calculate the unintegrated two-photon density matrix over time and delay.

        The second set of directions defaults to the first set when omitted.

        Parameters
        ----------
        theta_L1, phi_L1, theta_R1, phi_R1 : float or np.ndarray
            Early-photon directions for the left and right detectors.
        theta_L2, phi_L2, theta_R2, phi_R2 : float or np.ndarray, optional
            Late-photon directions. Each defaults to its corresponding early
            direction.

        Returns
        -------
        np.ndarray
            Two-photon density matrices with shape
            ``(N_batch, N_t, N_tau, 4, 4)``; the batch dimension is removed
            when ``N_batch == 1``.
        """
        def aligned_bases(th_L, ph_L, th_R, ph_R):
            # Approximate aperture axes via unweighted mean (exact for N=1 or symmetric cones;
            # replace with solid-angle weighted mean for asymmetric apertures).
            n_L = np.mean([np.cos(ph_L) * np.sin(th_L), np.sin(ph_L) * np.sin(th_L), np.cos(th_L)], axis=1)
            n_L = n_L / np.linalg.norm(n_L)
            n_R = np.mean([np.cos(ph_R) * np.sin(th_R), np.sin(ph_R) * np.sin(th_R), np.cos(th_R)], axis=1)
            n_R = n_R / np.linalg.norm(n_R)

            cross = np.cross(n_L, n_R)
            cross_norm = np.linalg.norm(cross)
            if cross_norm > 1e-12:
                u0 = cross / cross_norm 
                return (n_L, u0, np.cross(n_L, u0)), (n_R, u0, -np.cross(n_R, u0))

            ref = np.array([1.0, 0.0, 0.0]) if abs(n_L[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
            u0 = ref - np.dot(ref, n_L) * n_L
            u0 = u0 / np.linalg.norm(u0)
            v0 = np.cross(n_L, u0)
            return (n_L, u0, v0), (n_R, u0, v0)

        same_late = theta_L2 is None and phi_L2 is None and theta_R2 is None and phi_R2 is None

        theta_L1, phi_L1 = np.atleast_1d(theta_L1), np.atleast_1d(phi_L1)
        theta_R1, phi_R1 = np.atleast_1d(theta_R1), np.atleast_1d(phi_R1)

        basis_L1, basis_R1 = aligned_bases(theta_L1, phi_L1, theta_R1, phi_R1)
        sm_L1, sp_L1 = self.core.make_sigma_ops(theta_L1, phi_L1, vectorised=True, aperture_basis=basis_L1)
        sm_R1, sp_R1 = self.core.make_sigma_ops(theta_R1, phi_R1, vectorised=True, aperture_basis=basis_R1)

        sm_early = np.stack([sm_L1, sm_R1], axis=1)
        sp_early = np.stack([sp_L1, sp_R1], axis=1)

        if same_late:
            sm_late, sp_late = sm_early, sp_early
        else:
            theta_L2 = theta_L1 if theta_L2 is None else np.atleast_1d(theta_L2)
            phi_L2   = phi_L1   if phi_L2   is None else np.atleast_1d(phi_L2)
            theta_R2 = theta_R1 if theta_R2 is None else np.atleast_1d(theta_R2)
            phi_R2   = phi_R1   if phi_R2   is None else np.atleast_1d(phi_R2)

            basis_L2, basis_R2 = aligned_bases(theta_L2, phi_L2, theta_R2, phi_R2)
            sm_L2, sp_L2 = self.core.make_sigma_ops(theta_L2, phi_L2, vectorised=True, aperture_basis=basis_L2)
            sm_R2, sp_R2 = self.core.make_sigma_ops(theta_R2, phi_R2, vectorised=True, aperture_basis=basis_R2)

            sm_late = np.stack([sm_L2, sm_R2], axis=1)
            sp_late = np.stack([sp_L2, sp_R2], axis=1)

        N_batch = len(theta_L1)
        dim = self.core.dim
        rho_t = self.core.rho.copy()

        kappa2 = self.core.kappa**2
        site_mask = np.array([[1.0, kappa2],
                              [kappa2, 1.0]], dtype=complex)

        late_op = np.einsum('nypiab, nzpjbc -> nyzijac', sp_late, sm_late) * site_mask[None, None, None, :, :, None, None]
        rho_t_tau = np.zeros((N_batch, self.core.steps, self.tau_steps, 4, 4), dtype=complex)

        for it in range(self.core.steps):
            if it > 0:
                rho_t = (self.core.P @ rho_t.reshape(dim**2, 1)).reshape(dim, dim)

            rho_qr_t = np.einsum('nxpkab, bc, nwplcd -> nxwklad', sm_early, rho_t, sp_early) * site_mask[None, None, None, :, :, None, None]
            rho_tau_flat = rho_qr_t.reshape(N_batch, 16, dim, dim)

            for itau in range(self.tau_steps):
                rho_tau = rho_tau_flat.reshape(N_batch, 2, 2, 2, 2, dim, dim)
                rho_t_tau[:, it, itau] = np.einsum('nyzijab, nxwklba -> nwyxz', late_op, rho_tau).reshape(N_batch, 4, 4)

                rho_vec = rho_tau_flat.reshape(N_batch, 16, dim**2)
                rho_tau_flat = np.einsum('ab, ncb -> nca', self.P_tau, rho_vec).reshape(N_batch, 16, dim, dim)

        if N_batch == 1:
            return np.squeeze(rho_t_tau, axis=0)
        return rho_t_tau


# =============================================================================
# ALTERNATIVE LOOP FORMULATION (RETAINED FOR REFERENCE)
# =============================================================================
#
# def _g2_matrix_nested_loops_approach(self, theta_L1, phi_L1, theta_R1, phi_R1):
#     """
#     Constructs the two-photon density matrix via nested loops, applying the 
#     exact non-Markovian suppression of coherence explicitly per pathway.
#     Returns the unintegrated tensor rho_t_tau of shape (Nt, Ntau, 4, 4).
#     """
#     basis_early = ["Le", "Re"]
#     basis_late  = ["Ll", "Rl"]
#     
#     modes = {
#         "Le": (theta_L1, phi_L1), "Re": (theta_R1, phi_R1),
#         "Ll": (theta_L1, phi_L1), "Rl": (theta_R1, phi_R1)
#     }
#     
#     def _g2_element(X_e, W_e, Z_l, Y_l):
#         kappa4 = self.core.kappa**4
#         rho_ss = self.core.rho.copy()
#         
#         sm_X, sp_X = self.core.make_sigma_ops(*modes[X_e], site_resolved=True)
#         sm_W, sp_W = self.core.make_sigma_ops(*modes[W_e], site_resolved=True)
#         sm_Z, sp_Z = self.core.make_sigma_ops(*modes[Z_l], site_resolved=True)
#         sm_Y, sp_Y = self.core.make_sigma_ops(*modes[Y_l], site_resolved=True)
#         
#         late_op = [[sp_Y[i] @ sm_Z[j] for j in (0, 1)] for i in (0, 1)]
#         G2_t_tau = np.zeros((self.core.steps, self.tau_steps), dtype=complex)
#         
#         for it, t in enumerate(self.core.times):
#             rho_early = [[sm_X[k] @ rho_ss @ sp_W[l] for l in (0, 1)] for k in (0, 1)]
#             rho_tau = [[rho_early[k][l].copy() for l in (0, 1)] for k in (0, 1)]
#             
#             for itau, tau in enumerate(self.tau_times):
#                 G_tau = 0.0
#                 for i in (0, 1):
#                     for j in (0, 1):
#                         for k in (0, 1):
#                             for l in (0, 1):
#                                 tr_val = np.trace(late_op[i][j] @ rho_tau[k][l])
#                                 
#                                 if k == l and i == j:
#                                     mask = 1.0
#                                 elif (k == l and i != j) or (k != l and i == j):
#                                     mask = self.core.kappa**2
#                                 else:
#                                     mask = kappa4
#                                     
#                                 G_tau += mask * tr_val
#                                 
#                 G2_t_tau[it, itau] = G_tau
#                 
#                 for k in (0, 1):
#                     for l in (0, 1):
#                         vec = rho_tau[k][l].reshape(self.core.dim**2, 1)
#                         vec = self.P_tau @ vec
#                         rho_tau[k][l] = vec.reshape(self.core.dim, self.core.dim)
#                         
#             rho_vec = rho_ss.reshape(self.core.dim**2, 1)
#             rho_ss = (self.core.P @ rho_vec).reshape(self.core.dim, self.core.dim)
#             
#         return G2_t_tau
#
#     rho_t_tau_full = np.zeros((self.core.steps, self.tau_steps, 4, 4), dtype=complex)
#     for iw, W in enumerate(basis_early):
#         for iy, Y in enumerate(basis_late):
#             row = 2*iw + iy
#             for ix, X in enumerate(basis_early):
#                 for iz, Z in enumerate(basis_late):
#                     col = 2*ix + iz
#                     rho_t_tau_full[:, :, row, col] = _g2_element(X, W, Z, Y)
#                     
#     return rho_t_tau_full
 
class QuantumMetrologyAnalysis:
    """
    Evaluates classical and quantum Fisher information for two-photon states
    under the variation of a specified physical parameter.

    ``tau_steps`` is the number of grid points, including both 0 and
    ``tau_final``. Increasing the integration range without increasing the
    number of points reduces the temporal resolution.
    """
    def __init__(self, tau_final: float, tau_steps: int, cores: list,
                 theta_L1: float, phi_L1: float, theta_R1: float, phi_R1: float,
                 theta_L2: float = None, phi_L2: float = None, theta_R2: float = None, phi_R2: float = None,
                 lambda_array: np.ndarray = None,
                 lambda_matrix: np.ndarray = None, deltas: np.ndarray = None, core_builder = None):
        self.tau_final = tau_final
        self.tau_steps = tau_steps
        self.tau_times = np.linspace(0.0, tau_final, tau_steps)
        self.dt = cores[0].dt
        self.dtau = self.tau_times[1] - self.tau_times[0]
        
        def _eval_cum_rho(core):
            rho_raw = EntanglementAnalysis(core, self.tau_final, self.tau_steps).two_photon_density_matrix(
                theta_L1, phi_L1, theta_R1, phi_R1,
                theta_L2, phi_L2, theta_R2, phi_R2
            )
            cum_rho = rho_raw[0]
            
            # cum_rho = cumulative_trapezoid(cum_rho, self.tau_times, axis=0, initial=0.0)
            # cum_rho[0] = rho_raw[0, 0]

            traces = np.trace(cum_rho, axis1=-2, axis2=-1)
            return cum_rho / traces[..., None, None]

        self.density_matrices = np.stack([_eval_cum_rho(core) for core in cores], axis=0)

        if lambda_array is not None:
            self.probabilities_1d = np.real(np.diagonal(self.density_matrices, axis1=-2, axis2=-1))
            P_total = np.sum(self.probabilities_1d, axis=2, keepdims=True)
            self.probabilities_1d = self.probabilities_1d #/ P_total

            # self.dprobabilities_1d = np.gradient(self.probabilities_1d, lambda_array, axis=0)
            # self.drho_1d = np.gradient(self.density_matrices, lambda_array, axis=0)

            cores_plus, _, _ = core_builder(lambda_array + deltas)
            cores_minus, _, _ = core_builder(lambda_array - deltas)

            rho_plus = np.stack([_eval_cum_rho(core) for core in cores_plus], axis=0)
            rho_minus = np.stack([_eval_cum_rho(core) for core in cores_minus], axis=0)

            self.drho_1d = (rho_plus - rho_minus) / (2.0 * deltas)
            self.dprobabilities_1d = np.real(np.diagonal(self.drho_1d, axis1=-2, axis2=-1))

        if lambda_matrix is not None:
            n_points, n_params = lambda_matrix.shape
            dim = self.density_matrices.shape[-1]

            shift = np.diag(deltas)
            lambda_plus = (lambda_matrix[:, None, :] + shift[None, :, :]).reshape(-1, n_params)
            lambda_minus = (lambda_matrix[:, None, :] - shift[None, :, :]).reshape(-1, n_params)

            cores_plus, _, _ = core_builder(lambda_plus)
            cores_minus, _, _ = core_builder(lambda_minus)

            rho_plus = np.stack(
                [_eval_cum_rho(core) for core in cores_plus],
                axis=0,
            ).reshape(n_points, n_params, self.tau_steps, dim, dim)
            rho_minus = np.stack(
                [_eval_cum_rho(core) for core in cores_minus],
                axis=0,
            ).reshape(n_points, n_params, self.tau_steps, dim, dim)

            self.drho = np.swapaxes(
                (rho_plus - rho_minus) / (2.0 * deltas[None, :, None, None, None]),
                1,
                2,
            )
            self.probabilities = np.real(np.diagonal(self.density_matrices, axis1=-2, axis2=-1))
            self.dprobabilities = np.real(np.diagonal(self.drho, axis1=-2, axis2=-1))
 
    def classical_fisher_information(self) -> np.ndarray:
         
        probabilities = self.probabilities_1d
        dprobabilities = self.dprobabilities_1d
        
        epsilon = 1e-8
        F_components = np.zeros_like(probabilities)
        valid = probabilities > epsilon
        F_components[valid] = (dprobabilities[valid] ** 2) / probabilities[valid]

        cfi = np.sum(F_components, axis=2)  
        return cfi
 
 
    def quantum_fisher_information(self) -> np.ndarray: 

        epsilon = 1e-8 
        rho = 0.5 * (self.density_matrices + self.density_matrices.conj().swapaxes(-1, -2))
        drho_herm = 0.5 * (self.drho_1d + self.drho_1d.conj().swapaxes(-1, -2))

        eigenvalues, eigenvectors = np.linalg.eigh(rho)
        eigenvalues[eigenvalues < epsilon * eigenvalues[..., -1:]] = 0.0
        drho_eigenbasis = eigenvectors.conj().swapaxes(-1, -2) @ drho_herm @ eigenvectors

        denominator = eigenvalues[..., :, None] + eigenvalues[..., None, :]

        qfi_components = np.zeros_like(denominator, dtype=float)
        valid = denominator > 0.0
        qfi_components[valid] = (np.abs(drho_eigenbasis[valid]) ** 2) / denominator[valid]

        qfi = 2.0 * np.sum(qfi_components, axis=(-2, -1)).real

        return qfi
 
    def classical_fisher_information_matrix(self) -> np.ndarray: 
        probabilities = self.probabilities
        dprobabilities = self.dprobabilities

        epsilon = 1e-8
        inv_probabilities = np.zeros_like(probabilities, dtype=float)
        valid = probabilities > epsilon
        inv_probabilities[valid] = 1.0 / probabilities[valid]

        cfim = np.einsum(
            'ltk, ltik, ltjk -> ltij',
            inv_probabilities,
            dprobabilities,
            dprobabilities
        )

        return cfim
 
    def quantum_fisher_information_matrix(self) -> np.ndarray:
         
        epsilon = 1e-8

        rho = 0.5 * (self.density_matrices + self.density_matrices.conj().swapaxes(-1, -2))
        drho_herm = 0.5 * (self.drho + self.drho.conj().swapaxes(-1, -2))

        eigenvalues, eigenvectors = np.linalg.eigh(rho)
        eigenvalues[eigenvalues < epsilon * eigenvalues[..., -1:]] = 0.0

        U = eigenvectors[:, :, None, :, :]
        drho_eigenbasis = U.conj().swapaxes(-1, -2) @ drho_herm @ U

        denominator = eigenvalues[..., :, None] + eigenvalues[..., None, :]
        inv_denominator = np.zeros_like(denominator, dtype=float)
        valid = denominator > 0.0
        inv_denominator[valid] = 1.0 / denominator[valid]
 
        qfim = 2.0 * np.einsum(
            'ntkl, ntikl, ntjkl -> ntij',
            inv_denominator,
            drho_eigenbasis,
            drho_eigenbasis.conj()
        ).real

        return qfim
    
    # def quantum_fisher_information(self, lambda_array: np.ndarray, cores: list, theta_L1: float, phi_L1: float, theta_R1: float, phi_R1: float, 
    #                                    theta_L2: float = None, phi_L2: float = None, theta_R2: float = None, phi_R2: float = None) -> np.ndarray:
            
    #         density_matrices = np.stack([
    #             EntanglementAnalysis(core, self.tau_final, self.tau_steps).two_photon_density_matrix(
    #                 theta_L1, phi_L1, theta_R1, phi_R1,
    #                 theta_L2, phi_L2, theta_R2, phi_R2
    #             )
    #             for core in cores
    #         ])
    
    #         dt = cores[0].tf / cores[0].steps
    #         dtau = self.tau_times[1] - self.tau_times[0] if self.tau_steps > 1 else 0.0
            
    #         integrated_t = np.sum(density_matrices, axis=1) * dt
    #         density_matrices = integrated_t #np.cumsum(integrated_t, axis=1) * dtau
            
    #         # traces = np.trace(density_matrices, axis1=-2, axis2=-1)
    #         # density_matrices = density_matrices / traces[..., None, None]
            
    #         drho = np.gradient(density_matrices, lambda_array, axis=0)
    #         qfi = np.zeros(density_matrices.shape[:2], dtype=float)
    #         epsilon = 1e-14
    
    #         for ilam, rho_by_delay in enumerate(density_matrices):
    #             for itau, rho in enumerate(rho_by_delay):
    #                 rho = 0.5 * (rho + rho.conj().T)
    #                 drho_point = 0.5 * (drho[ilam, itau] + drho[ilam, itau].conj().T)
                    
    #                 eigenvalues, eigenvectors = eigh(rho)
    #                 drho_eigenbasis = eigenvectors.conj().T @ drho_point @ eigenvectors
                    
    #                 denominator = eigenvalues[:, None] + eigenvalues[None, :]
                    
    #                 qfi_components = np.zeros_like(denominator, dtype=float)
    #                 valid = denominator > epsilon
    #                 qfi_components[valid] = (np.abs(drho_eigenbasis[valid]) ** 2) / denominator[valid]
                    
    #                 qfi[ilam, itau] = 2.0 * np.sum(qfi_components).real
    
    #         return qfi
     
 
    # def fisher_information(self, lambda_array: np.ndarray, cores: list,
    #                        theta_L1: float, phi_L1: float, theta_R1: float, phi_R1: float,
    #                        theta_L2: float = None, phi_L2: float = None, 
    #                        theta_R2: float = None, phi_R2: float = None) -> tuple[np.ndarray, np.ndarray]:
    #     """
    #     Compute the parameterized two-photon probabilities and the associated 
    #     Classical Fisher Information across specified temporal integration limits.
    #     """ 
        
    #     if theta_L2 is None: theta_L2 = theta_L1
    #     if phi_L2 is None:   phi_L2 = phi_L1
    #     if theta_R2 is None: theta_R2 = theta_R1
    #     if phi_R2 is None:   phi_R2 = phi_R1

    #     N_lambda = len(lambda_array)
    #     N_t = cores[0].steps
    #     N_tau = self.tau_steps
        
    #     P_ij = np.zeros((N_lambda, 4, N_tau), dtype=float) 
        
    #     dtau = self.tau_times[1] - self.tau_times[0] if N_tau > 1 else 0.0

    #     for ilam in range(N_lambda):
    #         core = cores[ilam]
    #         dt = core.tf / core.steps if core.steps > 0 else 0
    #         P_tau = expm(core.L * dtau)

    #         sm_L1, sp_L1 = core.make_sigma_ops(theta_L1, phi_L1, vectorised=False)
    #         sm_R1, sp_R1 = core.make_sigma_ops(theta_R1, phi_R1, vectorised=False)
    #         sm_L2, sp_L2 = core.make_sigma_ops(theta_L2, phi_L2, vectorised=False)
    #         sm_R2, sp_R2 = core.make_sigma_ops(theta_R2, phi_R2, vectorised=False)

    #         sm_early = [sm_L1, sm_L1, sm_R1, sm_R1]
    #         sp_early = [sp_L1, sp_L1, sp_R1, sp_R1]
    #         sm_late  = [sm_L2, sm_R2, sm_L2, sm_R2]
    #         sp_late  = [sp_L2, sp_R2, sp_L2, sp_R2]

    #         G2_t_tau = np.zeros((4, N_t, N_tau), dtype=float)
    #         dim2 = core.dim ** 2
    #         rho_t_vec = np.reshape(core.rho, (dim2, 1))

    #         for it in range(N_t):
    #             if it > 0:
    #                 rho_t_vec = core.P @ rho_t_vec
                
    #             rho_current = np.reshape(rho_t_vec, (core.dim, core.dim))

    #             for c in range(4):

    #                 rho_A = sm_early[c] @ rho_current @ sp_early[c] 
    #                 rho_tau_vec = np.reshape(rho_A, (dim2, 1))

    #                 for itau in range(N_tau):
    #                     if itau > 0:
    #                         rho_tau_vec = P_tau @ rho_tau_vec
                        
    #                     rho_tau = np.reshape(rho_tau_vec, (core.dim, core.dim))
    #                     expectation_matrix = sp_late[c] @ sm_late[c] @ rho_tau
                        
    #                     G2_t_tau[c, it, itau] = np.real(np.trace(expectation_matrix))

    #         P_raw = np.sum(G2_t_tau, axis=1) * dt  #/ core.tf
    #         P_cum = np.cumsum(P_raw, axis=1) * dtau #/ self.tau_final

    #         # dim2 = core.dim ** 2
    #         # rho_t_vec = np.reshape(core.rho, (dim2, 1))

    #         # # 1. Integrate the system state over absolute time t FIRST
    #         # rho_int_vec = np.zeros_like(rho_t_vec)
    #         # for it in range(N_t):
    #         #     if it > 0:
    #         #         rho_t_vec = core.P @ rho_t_vec
    #         #     rho_int_vec += rho_t_vec * dt
            
    #         # rho_int = np.reshape(rho_int_vec, (core.dim, core.dim))

    #         # # 2. Prepare the 4 early channels acting on the time-integrated state
    #         # init_tau_states = np.zeros((dim2, 4), dtype=complex)
    #         # M_late = np.zeros((4, dim2), dtype=complex)

    #         # for c in range(4):
    #         #     # Apply early detection operators to the time-integrated state
    #         #     rho_A = sm_early[c] @ rho_int @ sp_early[c]
    #         #     init_tau_states[:, c] = np.reshape(rho_A, dim2)
                
    #         #     # Precompute the late measurement observable vectors.
    #         #     # Since Tr(O @ rho) = sum_ij O_ij rho_ji = dot(O.T.ravel(), rho.ravel()),
    #         #     # we flatten the transpose of the late measurement operator.
    #         #     O_late = sp_late[c] @ sm_late[c]
    #         #     M_late[c, :] = O_late.T.ravel()

    #         # # 3. Propagate all 4 channels simultaneously over delay time tau
    #         # P_raw = np.zeros((4, N_tau), dtype=float)
    #         # current_tau_states = init_tau_states

    #         # for itau in range(N_tau):
    #         #     if itau > 0:
    #         #         # Propagates a (dim2, 4) matrix instead of 4 separate vectors
    #         #         current_tau_states = P_tau @ current_tau_states
                
    #         #     # Compute trace expectation for all 4 channels at once using einsum
    #         #     # 'ci' (4, dim2) for M_late, 'ic' (dim2, 4) for states -> 'c' (4,)
    #         #     P_raw[:, itau] = np.real(np.einsum('ci,ic->c', M_late, current_tau_states))

    #         # 4. Cumulatively integrate over delay time tau
    #         P_cum = np.cumsum(P_raw, axis=1) * dtau
            
    #         P_total = np.sum(P_cum, axis=0, keepdims=True)
    #         P_ij[ilam, :, :] = P_cum #/ P_total
            
    #     dP_dlambda = np.gradient(P_ij, lambda_array, axis=0)
             
    #     epsilon = 1e-14
    #     F_components = np.zeros_like(P_ij)
        
    #     valid_indices = P_ij > epsilon
    #     F_components[valid_indices] = (dP_dlambda[valid_indices] ** 2) / P_ij[valid_indices]
        
    #     F_lambda = np.sum(F_components, axis=1)

    #     return F_lambda

    
        
        # def make_sigma_ops(self, theta: float | np.ndarray, phi: float | np.ndarray, vectorised: bool = False) -> tuple[np.ndarray, np.ndarray]:
        #     """
        #     Evaluate the directional lowering and raising operators in the Hamiltonian eigenbasis.
            
        #     Parameters
        #     ----------
        #     theta : float or ndarray
        #         Polar angle(s) of emission.
        #     phi : float or ndarray
        #         Azimuthal angle(s) of emission.
        #     vectorised : bool
        #         If False, returns the spatially summed operators (N, dim, dim).
        #         If True, retains operators for N 'k' vectors (N, 2, dim, dim) for localized phonon masking.
        #     """
        #     is_scalar = np.isscalar(theta)
        #     theta = np.atleast_1d(theta)
        #     phi = np.atleast_1d(phi)
            
        #     # Evaluate spatial phase vectors
        #     k_vec = self.system_params.k_q1 * np.array([
        #         np.cos(phi) * np.sin(theta),
        #         np.sin(phi) * np.sin(theta),
        #         np.cos(theta)
        #     ])
        #     phase = np.dot(self.system_params.r_vec, k_vec)
            
        #     # Evaluate total analytical projection magnitude for the specified dipole geometry
        #     dipole_proj = np.sqrt(np.sin(theta)**2 * np.sin(phi)**2 + np.cos(theta)**2)
            
        #     # Define bare site-lowering operators
        #     sm1_bare = np.outer(self.psi_g1g2, self.psi_e1g2.conj()) + np.outer(self.psi_e2g1, self.psi_e1e2.conj())
        #     sm2_bare = np.outer(self.psi_g1g2, self.psi_e2g1.conj()) + np.outer(self.psi_e1g2, self.psi_e1e2.conj())
            
        #     # Apply basis transformation
        #     sm1_trans = self.ekets.conj().T @ sm1_bare @ self.ekets
        #     sm2_trans = self.ekets.conj().T @ sm2_bare @ self.ekets
            
        #     # Compute phase-shifted coefficients
        #     c1 = dipole_proj * np.exp( 1j * phase / 2)
        #     c2 = dipole_proj * np.exp(-1j * phase / 2)
             
        #     N = len(theta)
        #     zero_mask = np.isclose(dipole_proj, 0.0)
            
        #     if vectorised:
        #         # Metrology: retain physical site segregation
        #         sm = np.zeros((N, 2, self.dim, self.dim), dtype=complex)
        #         sm[:, 0, :, :] = c1[:, None, None] * sm1_trans
        #         sm[:, 1, :, :] = c2[:, None, None] * sm2_trans
                
        #         sm[zero_mask] = 0.0
        #         sp = sm.conj().transpose(0, 1, 3, 2)
                
        #     else:
        #         # Optical Dimers: evaluate the macroscopic spatial sum
        #         sm = c1[:, None, None] * sm1_trans + c2[:, None, None] * sm2_trans
                
        #         sm[zero_mask] = 0.0
        #         sp = sm.conj().transpose(0, 2, 1)
                
        #     if is_scalar:
        #         return sm[0], sp[0]
                
        #     return sm, sp
        
    
    
        # def make_sigma_ops(self, theta: float, phi: float, vectorised: bool = False) -> tuple[np.ndarray, np.ndarray]:    
        #     """
        #     Construct the directional lowering and raising operators summed over orthogonal polarizations.
        #     """
        #     e1, e2 = orthogonal_vectors(theta, phi)
        #     k_vec = self.system_params.k_q1 * np.array([
        #         np.cos(phi) * np.sin(theta),
        #         np.sin(phi) * np.sin(theta),
        #         np.cos(theta)
        #     ])
        #     phase = np.dot(self.system_params.r_vec, k_vec)
            
        #     sm_total = np.zeros((self.dim, self.dim), dtype=complex)
            
        #     for e in [e1, e2]:
        #         d1_pol = np.dot(self.system_params.d1_hat, e)
        #         d2_pol = np.dot(self.system_params.d2_hat, e)
                
        #         if np.isclose(d1_pol, 0.0) and np.isclose(d2_pol, 0.0):
        #             continue
                    
        #         psi_k1 = d1_pol * np.exp(-1j * phase / 2) * self.psi_e1g2 + \
        #                  d2_pol * np.exp( 1j * phase / 2) * self.psi_e2g1
                         
        #         psi_k2 = d1_pol * np.exp( 1j * phase / 2) * self.psi_e2g1 + \
        #                  d2_pol * np.exp(-1j * phase / 2) * self.psi_e1g2
                         
        #         sm_bare = np.outer(self.psi_g1g2, psi_k1.conj()) + np.outer(psi_k2, self.psi_e1e2)
        #         sm_total += self.ekets.conj().T @ sm_bare @ self.ekets
        #     if vectorised:    
        #         sp_total = sm_total.conj().T
        #     else:
        #         sp_total = sm_total.conj().T
                
        #     return sm_total, sp_total