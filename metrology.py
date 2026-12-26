import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.animation import FuncAnimation
from matplotlib.lines import Line2D 
import time
from matplotlib.animation import FuncAnimation, FFMpegWriter

    
from sys_params import Constants, ConfigParameters, SystemParameters
from system_ops import SystemOperators, cart2sph
from rates import CombinedRates
from br_tensor import BlochRedfieldCalculator
from analysis import CoreAnalysis, OpticalDimerAnalysis, QuantumMetrologyAnalysis
t0 = time.time()


# # Define parametric array for lambda
# lambda_array =  np.linspace(2, 800, 200) # np.array([20]) #
# cores_list = []

# config = ConfigParameters(
#     config_name="H",
#     mode="weak", 
#     pump="coh", # "none", #"sym", # "site",# 
#     integration_method="vectorised",
#     data_dir="files/dipole_positions/",
# )

# psi0 = np.array([1, 0, 0, 0], dtype=complex)

# for lam in lambda_array:
#     # 1. Update primary parameters
#     sys_params = SystemParameters(
#         constants=Constants(),
#         config_params=config,
#         E_q1_eV=1.6,
#         E_q2_eV=1.6,
#         E_L_eV=1.6,
#         T_opt=0.0,
#         T_vib=0.0
#     )
     
#     sys_params.r_nm = lam 
     
#     sys_params.calculate_parameters()
#     sys_params.gamma_p_1 = sys_params.gamma_q1
#     sys_params.gamma_p_2 = sys_params.gamma_q2

#     rates = CombinedRates(sys_params)
#     sys_ops = SystemOperators(sys_params, rates)
    
#     _, rho0 = sys_ops.initial_state(psi0)

#     a_ops_opt = [sys_ops.sp1, sys_ops.sm1, sys_ops.sp2, sys_ops.sm2]
#     a_ops_vib = [sys_ops.sz1, sys_ops.sz2]
#     a_ops_coup = [sys_ops.sp1 @ sys_ops.sm2, sys_ops.sm1 @ sys_ops.sp2]
     
#     br_calc = BlochRedfieldCalculator(
#         system_params=sys_params,
#         rates=rates,
#         H=sys_ops.H,
#         a_ops_opt=a_ops_opt,
#         Gamma_opt=rates.Opt_rate(),
#         a_ops_vib=a_ops_vib,
#         Gamma_vib=rates.Vib_rate(),
#         a_ops_coup=a_ops_coup,
#         Gamma_coup=rates.Coup_rate(),
#         P_vib=rates.P_weight(),
#     )
 
#     core = CoreAnalysis(
#         system_params=sys_params,
#         BR_calculator=br_calc,
#         rates=rates,
#         final_time=1,
#         steps=1,
#         rho_init=rho0,
#         ss_method= None, #"null_space", #
#     )
#     cores_list.append(core)

# metrology = QuantumMetrologyAnalysis(tau_final=10, tau_steps=100)  # total time is in ps

# theta_L1, phi_L1 = 0.0,  np.pi / 2  #,  0.0# 
# theta_R1, phi_R1 = np.pi, np.pi / 2  # np.pi ## 

# fisher_info, probabilities = metrology.fisher_information(
#     lambda_array=lambda_array,
#     cores=cores_list,
#     theta_L1=theta_L1, phi_L1=phi_L1,
#     theta_R1=theta_R1, phi_R1=phi_R1
# )




# tau_times = metrology.tau_times

# # F_1D = fisher_info[:, -1]

# # F_2D = fisher_info 

# # lambda_0 = 1239.84193 / 1.6
# # normalized_distance = lambda_array / lambda_0

# # fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))
 
# # ax1.plot(normalized_distance, F_1D, color='black', linewidth=1.5)
# # ax1.set_xlabel(r"Normalized Inter-Emitter Distance $r / \lambda_0$")
# # ax1.set_ylabel(r"Classical Fisher Information $F(r)$")
# # ax1.set_title(r"Asymptotic limit ($t \to \infty, \tau \to \infty$)")
# # ax1.grid(True, linestyle='--', alpha=0.6)
 
# # X, Y = np.meshgrid(tau_times, normalized_distance)
# # c = ax2.pcolormesh(X, Y, F_2D, shading='auto', cmap='viridis')
# # ax2.set_xlabel(r"Delay Integration Upper Bound $\tau_{limit}$")
# # ax2.set_ylabel(r"Normalized Inter-Emitter Distance $r / \lambda_0$")
# # ax2.set_title(r"$F(r, \tau_{limit})$ at $t = t_{max}$")

# # cbar = fig.colorbar(c, ax=ax2)
# # cbar.set_label(r"Classical Fisher Information")

# # plt.tight_layout()
# # plt.show()



# # Extract the maximum Fisher Information across the integration limit tau
# F_max = np.max(fisher_info, axis=-1)

# # Compute relative uncertainty epsilon = sqrt(2 / F)
# # Suppress divide-by-zero warnings for interference nodes where F -> 0
# with np.errstate(divide='ignore', invalid='ignore'):
#     epsilon_1D = np.sqrt(2.0 / F_max)
#     epsilon_2D = np.sqrt(2.0 / fisher_info)

# lambda_0 = 1239.84193 / 1.6
# normalized_distance = lambda_array / lambda_0

# fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# # 1D Minimum Relative Uncertainty Projection
# ax1.plot(normalized_distance, epsilon_1D, color='black', linewidth=1.5)
# ax1.axhline(1.0, color='gray', linestyle='-', alpha=0.6, label='Shot-noise limit')
# ax1.axhline(1.0 / np.sqrt(2.0), color='gray', linestyle='--', alpha=0.6, label='Heisenberg limit')
# ax1.set_xlabel(r"Normalized Inter-Emitter Distance $r / \lambda_0$")
# ax1.set_ylabel(r"Relative Uncertainty $\epsilon$")
# # ax1.set_title(r"Optimal Integration Limit ($t = t_{max}, \tau = \tau_{opt}$)")
# # ax1.set_ylim(0.6, 2.0)  
# ax1.legend(loc='upper right')
# ax1.grid(True, linestyle='--', alpha=0.6)

# # 2D Bivariate Integration Sensitivity Map
# X, Y = np.meshgrid(tau_times, normalized_distance)
# # Invert colormap so higher sensitivity (lower epsilon) is visually weighted, 
# # and constrain vmax to exclude singularities
# c = ax2.pcolormesh(X, Y, epsilon_2D, shading='auto', cmap='viridis_r', vmin=1/np.sqrt(2), vmax=10000.0)
# ax2.set_xlabel(r"Delay Integration Upper Bound $\tau_{limit}$")
# ax2.set_ylabel(r"Normalized Inter-Emitter Distance $r / \lambda_0$")
# # ax2.set_title(r"Relative Uncertainty $\epsilon(r, \tau_{limit})$ at $t = t_{max}$")

# cbar = fig.colorbar(c, ax=ax2)
# cbar.set_label(r"Relative Uncertainty $\epsilon$")

# plt.tight_layout()
# plt.show()





def build_metrology_core(lambda_matrix: np.ndarray) -> tuple:
    """
    Builds a list of CoreAnalysis objects for all rows of ``lambda_matrix``.
    Columns are ordered as ``[d_over_lambda, rot_angle, d2_rot_angle]``.
    - `rot_angle`: rigidly rotates the inter-emitter distance axis.
    - `d2_rot_angle`: rotates the second emitter's dipole moment in the XY plane.
    """
    config = ConfigParameters(
        config_name="H",
        mode="weak",
        pump="none",
        integration_method="vectorised",
        data_dir="files/dipole_positions/",
    )

    constants = Constants()
    psi0 = np.array([1, 0, 0, 0], dtype=complex)

    ref_params = SystemParameters(
        constants=constants,
        config_params=config,
        E_q1_eV=1.6,
        E_q2_eV=1.6,
        T_opt=0.0,
        T_vib=0.0,
    )
    ref_params.calculate_parameters()

    lambda_0_nm = 2.0 * np.pi / (ref_params.k_q1 * ref_params.constants.nm)
    gamma_q1 = ref_params.gamma_q1

    def _build_single_core(d_over_lambda: float, rot_angle: float = None, d2_rot_angle: float = None):
        sys_params = SystemParameters(
            constants=constants,
            config_params=config,
            E_q1_eV=1.6,
            E_q2_eV=1.6,
            T_opt=0.0,
            T_vib=0.0,
        )
        sys_params.r_nm = d_over_lambda * lambda_0_nm
        sys_params.calculate_parameters()

        r_hat_ref = sys_params.r_hat.copy()
        if rot_angle is not None: 
            c, s = np.cos(rot_angle), np.sin(rot_angle)
            # R_x = np.array([
            #     [1.0, 0.0, 0.0],
            #     [0.0,  c, -s],
            #     [0.0,  s,  c],
            # ])
            # sys_params.r_hat = R_x @ r_hat_ref
            R_y = np.array([
                [ c, 0.0, s],
                [0.0, 1.0, 0.0],
                [-s, 0.0, c],
            ])
            sys_params.r_hat = R_y @ r_hat_ref
            sys_params.r_vec = sys_params.r * sys_params.r_hat


        # Rotate the second dipole in the XY plane
        if d2_rot_angle is not None:
            # --- XY Plane (Standard H-dimer geometry with dipoles in XY) ---
            sys_params.d2_hat = np.array([np.cos(d2_rot_angle), np.sin(d2_rot_angle), 0.0])

            # # --- XZ Plane (J-dimer geometry rotating from X-axis to Z-axis) ---
            # sys_params.d2_hat = np.array([np.cos(d2_rot_angle), 0.0, np.sin(d2_rot_angle)])

            # --- YZ Plane (H-dimer geometry rotating from Y-axis to Z-axis) ---
            # sys_params.d2_hat = np.array([0.0, np.cos(d2_rot_angle), np.sin(d2_rot_angle)])

            sys_params.d_2_vec = sys_params.d_2 * sys_params.d2_hat
 
        sys_params.kappa_0 = (np.dot(sys_params.d1_hat, sys_params.d2_hat) -
                              3.0 * np.dot(sys_params.d1_hat, sys_params.r_hat) * np.dot(sys_params.d2_hat, sys_params.r_hat))
        sys_params.J = (
            sys_params.kappa_0 * np.abs(sys_params.d_1) * np.abs(sys_params.d_2)
            / (4.0 * np.pi * sys_params.constants.eps_0 * sys_params.r**3)
        ) / sys_params.constants.hbar_ps
        sys_params.Rabi_2 = sys_params.Rabi_mag * np.sqrt(1.0 - np.dot(sys_params.d2_hat, sys_params.k_L_hat) ** 2)


        # sys_params.calculate_parameters()

        rates = CombinedRates(sys_params)
        sys_ops = SystemOperators(sys_params, rates)
        _, rho0 = sys_ops.initial_state(psi0)

        a_ops_opt = [sys_ops.sp1, sys_ops.sm1, sys_ops.sp2, sys_ops.sm2]
        a_ops_vib = [sys_ops.sz1, sys_ops.sz2]
        a_ops_coup = [sys_ops.sp1 @ sys_ops.sm2, sys_ops.sm1 @ sys_ops.sp2]

        br_calc = BlochRedfieldCalculator(
            system_params=sys_params,
            rates=rates,
            H=sys_ops.H,
            a_ops_opt=a_ops_opt,
            Gamma_opt=rates.Opt_rate(),
            a_ops_vib=a_ops_vib,
            Gamma_vib=rates.Vib_rate(),
            a_ops_coup=a_ops_coup,
            Gamma_coup=rates.Coup_rate(),
            P_vib=rates.P_weight(),
        )

        core = CoreAnalysis(
            system_params=sys_params,
            BR_calculator=br_calc,
            rates=rates,
            final_time=1.0 / sys_params.gamma_q1,
            steps=1,
            rho_init=rho0,
            ss_method=None,
        )

        return core

    cores = [_build_single_core(*lam) for lam in lambda_matrix]
    return cores, gamma_q1, lambda_0_nm


'''
Uses plain FI
'''
d_over_lambda_fixed = 1.0 / (2.0 * np.pi)

theta_L1, phi_L1 = 0.0, np.pi / 2
theta_R1, phi_R1 = np.pi, np.pi / 2

angle_array = np.linspace(0.0, np.pi / 2.0, 150)
lambda_matrix_angle_1d = np.column_stack([
    np.full_like(angle_array, d_over_lambda_fixed),
    angle_array,
])
cores_list_angle, Gamma, lambda_0_nm = build_metrology_core(lambda_matrix_angle_1d)

n_tau_steps = 200
tau_end = 5 / Gamma

metrology_angle = QuantumMetrologyAnalysis(
    tau_final=tau_end,
    tau_steps=n_tau_steps,
    cores=cores_list_angle,
    theta_L1=theta_L1, phi_L1=phi_L1,
    theta_R1=theta_R1, phi_R1=phi_R1,
    lambda_array=angle_array,
    deltas=1e-5,
    core_builder=lambda a: build_metrology_core(np.column_stack([
        np.full_like(a, d_over_lambda_fixed),
        a,
    ])),
)

fisher_info_angle = metrology_angle.classical_fisher_information()

cumulative_windows_angle = metrology_angle.tau_times.copy()
cumulative_windows_angle[0] = np.inf  # Prevent division by zero at tau=0

F_over_D_angle = fisher_info_angle #/ (cumulative_windows_angle[None, :])

qfi_angle = metrology_angle.quantum_fisher_information()

QFI_over_D_angle = qfi_angle #/ (cumulative_windows_angle[None, :])

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

gamma_tau_grid = Gamma * metrology_angle.tau_times

# Plot 1: Angle variation
X_angle, Y_angle = np.meshgrid(angle_array, Gamma * metrology_angle.tau_times)
c1 = ax1.pcolormesh(X_angle, Y_angle, F_over_D_angle.T, shading='auto', cmap='viridis')

ax1.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
ax1.set_ylabel(r'Cumulative Delay Window $\Gamma \tau$', fontsize=14)
ax1.set_title(fr'F vs Angle ($d/\lambda_0 \approx 0.16$)', fontsize=15)
ax1.set_xlim([0.0, np.pi/2.0])
ax1.tick_params(axis='both', labelsize=12)
cbar1 = fig.colorbar(c1, ax=ax1)

cbar1.set_label(r'$F$', fontsize=14)
slice_gamma_taus = [0.25, 0.5, 0.75, 1.0]
linestyles = ['-', '--', '-.', ':']

for gt_val, ls in zip(slice_gamma_taus, linestyles):
    idx = int(np.argmin(np.abs(gamma_tau_grid - gt_val)))
    ax2.plot(
        angle_array,
        F_over_D_angle[:, idx],
        linestyle=ls,
        linewidth=2.0,
        label=fr'$\Gamma \tau = {gamma_tau_grid[idx]:.2f}$',
    )

ax2.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
ax2.set_ylabel(r'$F$', fontsize=14)
ax2.set_title(r'Slices across Integration Windows ($\Gamma \tau_0 = 0.0$)', fontsize=15)
ax2.set_xlim([0.0, np.pi/2.0])
ax2.tick_params(axis='both', labelsize=12)
ax2.legend(fontsize=11, frameon=False)
plt.savefig('distance_vector_rot.png')

fig_qfi_angle, (ax1_q, ax2_q) = plt.subplots(1, 2, figsize=(13, 5))

c1_q = ax1_q.pcolormesh(X_angle, Y_angle, QFI_over_D_angle.T, shading='auto', cmap='plasma')

ax1_q.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
ax1_q.set_ylabel(r'Cumulative Delay Window $\Gamma \tau$', fontsize=14)
ax1_q.set_title(fr'QFI vs Angle ($d/\lambda_0 \approx 0.16$)', fontsize=15)
ax1_q.set_xlim([0.0, np.pi/2.0])
ax1_q.tick_params(axis='both', labelsize=12)
cbar1_q = fig_qfi_angle.colorbar(c1_q, ax=ax1_q)
cbar1_q.set_label(r'$F_Q$', fontsize=14)

for gt_val, ls in zip(slice_gamma_taus, linestyles):
    idx = int(np.argmin(np.abs(gamma_tau_grid - gt_val)))
    ax2_q.plot(
        angle_array,
        QFI_over_D_angle[:, idx],
        linestyle=ls,
        linewidth=2.0,
        label=fr'$\Gamma \tau = {gamma_tau_grid[idx]:.2f}$',
    )

ax2_q.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
ax2_q.set_ylabel(r'$F_Q$', fontsize=14)
ax2_q.set_title(r'QFI Slices across Integration Windows ($\Gamma \tau_0 = 0.0$)', fontsize=15)
ax2_q.set_xlim([0.0, np.pi/2.0])
ax2_q.tick_params(axis='both', labelsize=12)
ax2_q.legend(fontsize=11, frameon=False)

fig_qfi_angle.tight_layout()
# fig_qfi_angle.savefig('qfi_vector_rot.png')

d_over_lambda_array = np.linspace(0.2, 0.7, 500)
lambda_matrix_dist_1d = d_over_lambda_array[:, None]
cores_list_dist, _, _ = build_metrology_core(lambda_matrix_dist_1d)

_, theta_det, phi_det = cart2sph(cores_list_dist[-1].system_params.r_hat)
theta_L1, phi_L1 = 0.0, np.pi / 2
theta_R1, phi_R1 = np.pi, np.pi / 2

r_nm_array = d_over_lambda_array * lambda_0_nm

metrology_dist = QuantumMetrologyAnalysis(
    tau_final=tau_end,
    tau_steps=n_tau_steps,
    cores=cores_list_dist,
    theta_L1=theta_L1, phi_L1=phi_L1,
    theta_R1=theta_R1, phi_R1=phi_R1,
    lambda_array=r_nm_array,
    deltas=1e-5 * lambda_0_nm,
    core_builder=lambda r: build_metrology_core((r / lambda_0_nm)[:, None]),
)


fisher_info_dist = metrology_dist.classical_fisher_information()

cumulative_windows_dist = metrology_dist.tau_times.copy()
cumulative_windows_dist[0] = np.inf  # Prevent division by zero at tau=0

F_over_D_dist = fisher_info_dist #/ (cumulative_windows_dist[None, :])  # Add /2.0 if only having symmetric time integration window

qfi_dist = metrology_dist.quantum_fisher_information()

QFI_over_D_dist = qfi_dist #/ (cumulative_windows_dist[None, :])

fig, ax = plt.subplots()

X_dist, Y_dist = np.meshgrid(d_over_lambda_array, Gamma * metrology_dist.tau_times)

c2 = ax.pcolormesh(X_dist, Y_dist, F_over_D_dist.T, shading='auto', cmap='viridis')

ax.set_xlabel(r'Inter-Emitter Separation $d/\lambda_0$', fontsize=14)
ax.set_ylabel(r'Time ($\Gamma \tau$)')
# ax.set_title(r'F vs Separation (Fixed Z-Axis)', fontsize=15)
ax.tick_params(axis='both', labelsize=12)
cbar2 = fig.colorbar(c2, ax=ax)
cbar2.set_label(r'$F_C$', fontsize=14)
# plt.savefig('distance_dep_2.png')

fig_qfi_dist, ax_q_dist = plt.subplots(figsize=(7, 5))

X_dist, Y_dist = np.meshgrid(d_over_lambda_array, Gamma * metrology_dist.tau_times)

c2_q = ax_q_dist.pcolormesh(X_dist, Y_dist, QFI_over_D_dist.T, shading='auto', cmap='plasma')

ax_q_dist.set_xlabel(r'Inter-Emitter Separation $d/\lambda_0$', fontsize=14)
ax_q_dist.set_ylabel(r'Time ($\Gamma \tau$)', fontsize=14)
# ax_q_dist.set_title(r'QFI vs Separation', fontsize=15)
ax_q_dist.tick_params(axis='both', labelsize=12)
cbar2_q = fig_qfi_dist.colorbar(c2_q, ax=ax_q_dist)
cbar2_q.set_label(r'$F_Q$', fontsize=14)

fig_qfi_dist.tight_layout()
# fig_qfi_dist.savefig('qfi_distance_dep_2.png')

plt.tight_layout()
plt.show()


# '''
# Uses FI Matrx
# '''
# d_over_lambda_fixed = 1.0 / (2.0 * np.pi)

# angle_array = np.linspace(0.0, np.pi / 2.0, 150)
# d_over_lambda_array = np.linspace(0.1, 0.5, 500)
# n_angle = len(angle_array)

# lambda_matrix_angle = np.column_stack([
#     np.full_like(angle_array, d_over_lambda_fixed),
#     angle_array,
# ])
# lambda_matrix_dist = np.column_stack([
#     d_over_lambda_array,
#     np.zeros_like(d_over_lambda_array),
# ])

# lambda_matrix = np.vstack([lambda_matrix_angle, lambda_matrix_dist])
# deltas = np.array([1e-5, 1e-5])

# cores_list, Gamma, lambda_0_nm = build_metrology_core(lambda_matrix)

# n_tau_steps = 100
# tau_end = 5 / Gamma

# _, theta_det, phi_det = cart2sph(cores_list[-1].system_params.r_hat)
# theta_L1, phi_L1 = 0.0, np.pi / 2
# theta_R1, phi_R1 = np.pi, np.pi / 2

# r_nm_array = d_over_lambda_array * lambda_0_nm

# metrology = QuantumMetrologyAnalysis(
#     tau_final=tau_end,
#     tau_steps=n_tau_steps,
#     cores=cores_list,
#     theta_L1=theta_L1, phi_L1=phi_L1,
#     theta_R1=theta_R1, phi_R1=phi_R1,
#     lambda_matrix=lambda_matrix,
#     deltas=deltas,
#     core_builder=build_metrology_core,
# )

# cfim = metrology.classical_fisher_information_matrix()
# qfim = metrology.quantum_fisher_information_matrix()

# cumulative_windows = metrology.tau_times.copy()
# cumulative_windows[0] = np.inf  # Prevent division by zero at tau=0

# cfim_over_D = cfim #/ cumulative_windows[None, :, None, None]
# qfim_over_D = qfim #/ cumulative_windows[None, :, None, None]

# # Extract matrix elements for angle scan (rows 0:n_angle, parameter 1 = rot_angle)
# F_over_D_angle = cfim_over_D[:n_angle, :, 1, 1]
# QFI_over_D_angle = qfim_over_D[:n_angle, :, 1, 1]

# # Extract matrix elements for distance scan (rows n_angle:, parameter 0 = d_over_lambda -> r_nm)
# F_over_D_dist = cfim_over_D[n_angle:, :, 0, 0] / (lambda_0_nm ** 2)
# QFI_over_D_dist = qfim_over_D[n_angle:, :, 0, 0] / (lambda_0_nm ** 2)

# gamma_tau_grid = Gamma * metrology.tau_times

# # --- Angle plots ---
# fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))

# X_angle, Y_angle = np.meshgrid(angle_array, gamma_tau_grid)
# c1 = ax1.pcolormesh(X_angle, Y_angle, F_over_D_angle.T, shading='auto', cmap='viridis')

# ax1.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
# ax1.set_ylabel(r'Cumulative Delay Window $\Gamma \tau$', fontsize=14)
# ax1.set_title(fr'F vs Angle ($d/\lambda_0 \approx 0.16$)', fontsize=15)
# ax1.set_xlim([0.0, np.pi/2.0])
# ax1.tick_params(axis='both', labelsize=12)
# cbar1 = fig.colorbar(c1, ax=ax1)
# cbar1.set_label(r'$F$', fontsize=14)

# slice_gamma_taus = [0.25, 0.5, 0.75, 1.0]
# linestyles = ['-', '--', '-.', ':']

# for gt_val, ls in zip(slice_gamma_taus, linestyles):
#     idx = int(np.argmin(np.abs(gamma_tau_grid - gt_val)))
#     ax2.plot(
#         angle_array,
#         F_over_D_angle[:, idx],
#         linestyle=ls,
#         linewidth=2.0,
#         label=fr'$\Gamma \tau = {gamma_tau_grid[idx]:.2f}$',
#     )

# ax2.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
# ax2.set_ylabel(r'$F$', fontsize=14)
# ax2.set_title(r'Slices across Integration Windows ($\Gamma \tau_0 = 0.0$)', fontsize=15)
# ax2.set_xlim([0.0, np.pi/2.0])
# ax2.tick_params(axis='both', labelsize=12)
# ax2.legend(fontsize=11, frameon=False)
# # plt.savefig('distance_vector_rot.png')

# fig_qfi_angle, (ax1_q, ax2_q) = plt.subplots(1, 2, figsize=(13, 5))

# c1_q = ax1_q.pcolormesh(X_angle, Y_angle, QFI_over_D_angle.T, shading='auto', cmap='plasma')

# ax1_q.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
# ax1_q.set_ylabel(r'Cumulative Delay Window $\Gamma \tau$', fontsize=14)
# ax1_q.set_title(fr'QFI vs Angle ($d/\lambda_0 \approx 0.16$)', fontsize=15)
# ax1_q.set_xlim([0.0, np.pi/2.0])
# ax1_q.tick_params(axis='both', labelsize=12)
# cbar1_q = fig_qfi_angle.colorbar(c1_q, ax=ax1_q)
# cbar1_q.set_label(r'$F_Q$', fontsize=14)

# for gt_val, ls in zip(slice_gamma_taus, linestyles):
#     idx = int(np.argmin(np.abs(gamma_tau_grid - gt_val)))
#     ax2_q.plot(
#         angle_array,
#         QFI_over_D_angle[:, idx],
#         linestyle=ls,
#         linewidth=2.0,
#         label=fr'$\Gamma \tau = {gamma_tau_grid[idx]:.2f}$',
#     )

# ax2_q.set_xlabel(r'Rotation Angle $\phi$', fontsize=14)
# ax2_q.set_ylabel(r'$F_Q$', fontsize=14)
# ax2_q.set_title(r'QFI Slices across Integration Windows ($\Gamma \tau_0 = 0.0$)', fontsize=15)
# ax2_q.set_xlim([0.0, np.pi/2.0])
# ax2_q.tick_params(axis='both', labelsize=12)
# ax2_q.legend(fontsize=11, frameon=False)

# fig_qfi_angle.tight_layout()
# # fig_qfi_angle.savefig('qfi_vector_rot.png')

# # --- Distance plots ---
# fig_dist, ax = plt.subplots()

# X_dist, Y_dist = np.meshgrid(d_over_lambda_array, gamma_tau_grid)

# c2 = ax.pcolormesh(X_dist, Y_dist, F_over_D_dist.T, shading='auto', cmap='viridis')

# ax.set_xlabel(r'Inter-Emitter Separation $d/\lambda_0$', fontsize=14)
# ax.set_ylabel(r'Time ($\Gamma \tau$)')
# # ax.set_title(r'F vs Separation (Fixed Z-Axis)', fontsize=15)
# ax.tick_params(axis='both', labelsize=12)
# cbar2 = fig_dist.colorbar(c2, ax=ax)
# cbar2.set_label(r'$F_C$', fontsize=14)
# # plt.savefig('distance_dep_2.png')

# fig_qfi_dist, ax_q_dist = plt.subplots(figsize=(7, 5))

# c2_q = ax_q_dist.pcolormesh(X_dist, Y_dist, QFI_over_D_dist.T, shading='auto', cmap='plasma')

# ax_q_dist.set_xlabel(r'Inter-Emitter Separation $d/\lambda_0$', fontsize=14)
# ax_q_dist.set_ylabel(r'Time ($\Gamma \tau$)', fontsize=14)
# # ax_q_dist.set_title(r'QFI vs Separation', fontsize=15)
# ax_q_dist.tick_params(axis='both', labelsize=12)
# cbar2_q = fig_qfi_dist.colorbar(c2_q, ax=ax_q_dist)
# cbar2_q.set_label(r'$F_Q$', fontsize=14)

# fig_qfi_dist.tight_layout()
# # fig_qfi_dist.savefig('qfi_distance_dep_2.png')

# plt.tight_layout()
# plt.show()



def plot_fisher_information_by_distance(
    distances_set1=(0.01, 0.05, 0.1),
    distances_set2=(0.2, 0.25, 0.3),
    n_angle_steps=200,
    save_path='fisher_information_distance_panels.png',
):
    distances_set1 = np.asarray(distances_set1, dtype=float)
    distances_set2 = np.asarray(distances_set2, dtype=float)
    
    if len(distances_set1) != 3 or len(distances_set2) != 3:
        raise ValueError("Each distance set must contain exactly 3 values to form 6 panels.")

    all_distances = np.concatenate([distances_set1, distances_set2])
    angle_array = np.linspace(0.0, np.pi, n_angle_steps)
    
    theta_L1, phi_L1 = 0, np.pi/2
    theta_R1, phi_R1 = np.pi, np.pi/2
    
    classical_maps = []
    quantum_maps = []
    gamma_tau = None

    for distance in all_distances:
    
        lambda_matrix = np.column_stack([
            np.full_like(angle_array, distance),
            np.zeros_like(angle_array),
            angle_array,
        ])
        cores, _, _ = build_metrology_core(lambda_matrix)

        metrology = QuantumMetrologyAnalysis(
            tau_final=tau_end,
            tau_steps=n_tau_steps,
            cores=cores,
            theta_L1=theta_L1, phi_L1=phi_L1,
            theta_R1=theta_R1, phi_R1=phi_R1,
            lambda_array=angle_array,
            deltas=1e-5,
            core_builder=lambda a: build_metrology_core(np.column_stack([
                np.full_like(a, distance),
                np.zeros_like(a),
                a,
            ])),
        )
        cfi = metrology.classical_fisher_information()
        qfi = metrology.quantum_fisher_information()

        tau_window = metrology.tau_times.copy()
        tau_window[0] = np.inf
        classical_maps.append(cfi)# / tau_window[None, :])
        quantum_maps.append(qfi)# / tau_window[None, :])
        gamma_tau = Gamma * metrology.tau_times

    classical_maps = np.asarray(classical_maps)
    quantum_maps = np.asarray(quantum_maps)
    angle_grid, tau_grid = np.meshgrid(angle_array, gamma_tau)

    # Set up the figure with 2 independent subfigures
    fig = plt.figure(figsize=(15, 7.5), constrained_layout=True)
    subfigs = fig.subfigures(1, 2, wspace=0.04)

    # Group the evaluated data into their respective sections
    sets = [
        (distances_set1, classical_maps[:3], quantum_maps[:3]),
        (distances_set2, classical_maps[3:], quantum_maps[3:])
    ]

    for i, (subfig, (dists, c_maps, q_maps)) in enumerate(zip(subfigs, sets)):
        # 2 rows (CFI, QFI) x 3 columns within each subfigure
        axs = subfig.subplots(2, 3, sharex=True, sharey=True)

        # Independent local color scales for this 3-panel section
        c_norm = mpl.colors.Normalize(vmin=np.nanmin(c_maps), vmax=np.nanmax(c_maps))
        q_norm = mpl.colors.Normalize(vmin=np.nanmin(q_maps), vmax=np.nanmax(q_maps))

        for col, distance in enumerate(dists):
            im_c = axs[0, col].pcolormesh(
                angle_grid, tau_grid, c_maps[col].T,
                shading='auto', cmap='viridis', norm=c_norm,
            )
            im_q = axs[1, col].pcolormesh(
                angle_grid, tau_grid, q_maps[col].T,
                shading='auto', cmap='plasma', norm=q_norm,
            )

            # Labeling and styling 
            for row in range(2):
                axs[row, col].text(
                    0.05, 0.93, rf'$d/\lambda_0={distance:.2g}$',
                    transform=axs[row, col].transAxes,
                    color='white', fontsize=11, ha='left', va='top',
                    bbox=dict(facecolor='black', alpha=0.35, edgecolor='none'),
                )
                axs[row, col].tick_params(labelsize=10)

            axs[1, col].set_xlabel(r'$\phi_{d_2}$', fontsize=13)

        # Y-axis labels only apply to the absolute leftmost column of the first section
        if i == 0:
            axs[0, 0].set_ylabel(r'$\Gamma\tau$', fontsize=13)
            axs[1, 0].set_ylabel(r'$\Gamma\tau$', fontsize=13)

        # Bind horizontal colorbars to the top of their respective row block
        subfig.colorbar(im_c, ax=axs[0, :].tolist(), location='top', pad=0.02, label=r'$F_C/\tau$')
        subfig.colorbar(im_q, ax=axs[1, :].tolist(), location='top', pad=0.02, label=r'$F_Q/\tau$')

    if save_path is not None:
        fig.savefig(save_path, dpi=300, bbox_inches='tight')

    return fig, subfigs, classical_maps, quantum_maps


# plot_fisher_information_by_distance()
# plt.show()







# d_over_lambda_array = np.linspace(0.1, 0.5, 500)
# lambda_matrix_dist_1d = d_over_lambda_array[:, None]
# cores_list_dist, _, _ = build_metrology_core(lambda_matrix_dist_1d)

# _, theta_det, phi_det = cart2sph(cores_list_dist[-1].system_params.r_hat)
# theta_L1, phi_L1 = 0.0, np.pi / 2
# theta_R1, phi_R1 = np.pi, np.pi / 2

# r_nm_array = d_over_lambda_array * lambda_0_nm

# metrology_dist = QuantumMetrologyAnalysis(
#     tau_final=tau_end,
#     tau_steps=n_tau_steps,
#     cores=cores_list_dist,
#     theta_L1=theta_L1, phi_L1=phi_L1,
#     theta_R1=theta_R1, phi_R1=phi_R1,
#     lambda_array=r_nm_array,
# )

# fisher_info_dist = metrology_dist.classical_fisher_information()

# cumulative_windows_dist = metrology_dist.tau_times.copy()
# cumulative_windows_dist[0] = np.inf  # Prevent division by zero at tau=0

# F_over_D_dist = fisher_info_dist #/ (cumulative_windows_dist[None, :])  # Add /2.0 if only having symmetric time integration window


# # 1. Define the specific distances (d/lambda_0) you want to plot as curves
# target_distances = [0.1, 0.25, 0.5, 0.75, 1.0]

# # 2. Set up the figure for the time-evolution plot
# fig2, ax2 = plt.subplots(figsize=(8, 6))
# tau_axis = Gamma * metrology_dist.tau_times

# # 3. Loop through the target distances, find the closest index, and plot the 1D slice
# for d_target in target_distances:
#     # Find the index in d_over_lambda_array closest to our target distance
#     idx = np.argmin(np.abs(d_over_lambda_array - d_target))
#     actual_d = d_over_lambda_array[idx]
    
#     # Extract the temporal evolution of Fisher Info for this specific distance
#     fisher_info_time_slice = F_over_D_dist[idx, :]
    
#     # Plot the curve
#     ax2.plot(tau_axis, fisher_info_time_slice, label=rf'$d/\lambda_0 = {actual_d:.2f}$')
    

# tau_end_inset = 0.05 / Gamma
# n_tau_steps_inset = 150  # Lots of steps for a very short time

# metrology_dist_inset = QuantumMetrologyAnalysis(
#     tau_final=tau_end_inset,
#     tau_steps=n_tau_steps_inset,
#     cores=cores_list_dist,
#     theta_L1=theta_L1, phi_L1=phi_L1,
#     theta_R1=theta_R1, phi_R1=phi_R1,
#     lambda_array=r_nm_array,
# )

# # 2. Compute Fisher Info for this specific time window
# fisher_info_inset= metrology_dist_inset.classical_fisher_information()

# F_over_D_inset = fisher_info_inset  # Add /2.0 if only having symmetric time integration window
# tau_axis_inset = Gamma * metrology_dist_inset.tau_times

# # ========================================================
# # PLOT THE INSET WITH NEW DATA
# # ========================================================
# ax_inset = ax2.inset_axes([0.50, 0.45, 0.4, 0.4]) 

# # Plot the same curves on the inset, but using the high-res data
# for d_target in target_distances:
#     idx = np.argmin(np.abs(d_over_lambda_array - d_target))
#     ax_inset.plot(tau_axis_inset, F_over_D_inset[idx, :])

# # Set x-limits exactly to your simulated window
# ax_inset.set_xlim(0, 0.05)

# # Dynamically set y-limits based on the max value in the inset data directly
# max_val_in_inset = np.max([
#     F_over_D_inset[np.argmin(np.abs(d_over_lambda_array - d)), :].max() 
#     for d in target_distances
# ])
# ax_inset.set_ylim(bottom=0, top=max_val_in_inset * 1.1)

# ax_inset.grid(True, linestyle='--', alpha=0.5)
# ax_inset.tick_params(labelsize=10)

# # 4. Format the main plot (unchanged from your code)
# ax2.set_xlabel(r'Time ($\Gamma \tau$)', fontsize=14)
# ax2.set_ylabel(r'Fisher Information ($F/D$)', fontsize=14)
# ax2.tick_params(axis='both', labelsize=12)
# ax2.grid(True, linestyle='--', alpha=0.6)
# ax2.legend(fontsize=12)

# plt.tight_layout()
# # plt.savefig('distance_dep_2.png', dpi=300) # Moved tight_layout before savefig
# plt.show()




 
# n_dist = 25
# n_angle = 25
# d_over_lambda_array = np.linspace(0.1, 0.5, n_dist)
# angle_array = np.linspace(0.0, np.pi / 2.0, n_angle)

# D_grid, Phi_grid = np.meshgrid(d_over_lambda_array, angle_array)
# lambda_matrix = np.column_stack([D_grid.ravel(), Phi_grid.ravel()])
# deltas = np.array([1e-5, 1e-5])

# cores_list, Gamma, lambda_0_nm = build_metrology_core(lambda_matrix)

# n_tau_steps = 100
# tau_end = 5 / Gamma

# theta_L1, phi_L1 = 0.0, np.pi / 2
# theta_R1, phi_R1 = np.pi, np.pi / 2

# metrology = QuantumMetrologyAnalysis(
#     tau_final=tau_end,
#     tau_steps=n_tau_steps,
#     cores=cores_list,
#     theta_L1=theta_L1, phi_L1=phi_L1,
#     theta_R1=theta_R1, phi_R1=phi_R1,
#     lambda_matrix=lambda_matrix,
#     deltas=deltas,
#     core_builder=build_metrology_core,
# )

# cfim = metrology.classical_fisher_information_matrix()
# qfim = metrology.quantum_fisher_information_matrix()

# cumulative_windows = metrology.tau_times.copy()
# cumulative_windows[0] = np.inf

# cfim_grid = (cfim #/ cumulative_windows[None, :, None, None]).reshape(n_angle, n_dist, n_tau_steps, 2, 2)
# qfim_grid = (qfim #/ cumulative_windows[None, :, None, None]).reshape(n_angle, n_dist, n_tau_steps, 2, 2)

# # Select scalar quantity to animate: shape (n_angle, n_dist, n_tau_steps)
# Z_grid = qfim_grid[:, :, :, 0, 0] / (lambda_0_nm ** 2)
# cbar_label = r'$F_{Q,dd} / \tau$ ($\mathrm{nm}^{-2}$)'
# # Z_grid = qfim_grid[:, :, :, 1, 1]
# # cbar_label = r'$F_{Q,\phi\phi} / \tau$'
# # Z_grid = qfim_grid[:, :, :, 0, 1] / lambda_0_nm
# # cbar_label = r'$F_{Q, d \phi} / \tau$ ($\mathrm{nm}^{-1}$)'

# gamma_tau_grid = Gamma * metrology.tau_times
# vmin = np.min(Z_grid[:, :, 1:])
# vmax = np.max(Z_grid[:, :, 1:])

# fig, ax = plt.subplots(figsize=(7, 5))
# mesh = ax.pcolormesh(D_grid, Phi_grid, Z_grid[:, :, 1], shading='auto', cmap='plasma', vmin=vmin, vmax=vmax)
# cbar = fig.colorbar(mesh, ax=ax)
# cbar.set_label(cbar_label, fontsize=14)

# ax.set_xlabel(r'Inter-Emitter Separation $d/\lambda_0$', fontsize=14)
# ax.set_ylabel(r'Rotation Angle $\phi$', fontsize=14)
# ax.tick_params(axis='both', labelsize=12)
# title = ax.set_title(fr'$\Gamma \tau = {gamma_tau_grid[1]:.2f}$', fontsize=15)
# fig.tight_layout()


# def update(frame):
#     mesh.set_array(Z_grid[:, :, frame])
#     title.set_text(fr'$\Gamma \tau = {gamma_tau_grid[frame]:.2f}$')
#     return mesh, title


# ani = FuncAnimation(fig, update, frames=range(1, n_tau_steps), blit=False)
# writer = FFMpegWriter(fps=15, bitrate=1800)
# ani.save('qfim_dd_heatmap_evolution.mp4', writer=writer, dpi=150)
# plt.close(fig)






































# def build_coherent_core(E_L_eV: float, rabi_mag: float, psi0: np.ndarray,
#                         tf: float, steps: int,
#                         r_nm: float = 10000.0, T_opt: float = 0.0, 
#                         T_vib: float = 4.0) -> CoreAnalysis:
    
#     config = ConfigParameters(
#         config_name="H",
#         mode="weak",
#         pump="coh",
#         integration_method="vectorised",
#         data_dir="files/dipole_positions/",
#     )
#     constants = Constants()
#     sys_params = SystemParameters(
#         constants=constants,
#         config_params=config,
#         E_q1_eV=1.6,
#         E_q2_eV=1.6,
#         E_L_eV=E_L_eV,
#         T_opt=T_opt,
#         T_vib=T_vib,
#         r_nm=r_nm,
#         rabi_mag=rabi_mag,
#     )
#     sys_params.calculate_parameters()
    
#     rates = CombinedRates(sys_params)
#     sys_ops = SystemOperators(sys_params, rates)
#     _, rho0 = sys_ops.initial_state(psi0)

#     a_ops_opt = [sys_ops.sp1, sys_ops.sm1, sys_ops.sp2, sys_ops.sm2]
#     a_ops_vib = [sys_ops.sz1, sys_ops.sz2]
#     a_ops_coup = [sys_ops.sp1 @ sys_ops.sm2, sys_ops.sm1 @ sys_ops.sp2]
    
#     br_calc = BlochRedfieldCalculator(
#         system_params=sys_params,
#         rates=rates,
#         H=sys_ops.H,
#         a_ops_opt=a_ops_opt,
#         Gamma_opt=rates.Opt_rate(),
#         a_ops_vib=a_ops_vib,
#         Gamma_vib=rates.Vib_rate(),
#         a_ops_coup=a_ops_coup,
#         Gamma_coup=rates.Coup_rate(),
#         P_vib=rates.P_weight(),
#     )

#     return CoreAnalysis(
#         system_params=sys_params,
#         BR_calculator=br_calc,
#         rates=rates,
#         final_time=tf,
#         steps=steps,
#         rho_init=rho0,
#     )


# def plot_all_populations(ax, core, ls, alpha=1.0):
#     gt = core.times * Gamma
#     ax.plot(gt, core.calculate_population('ground'), color='k', ls=ls, lw=2.5, alpha=alpha)
#     ax.plot(gt, core.calculate_population('bright'), color='r', ls=ls, lw=2.5, alpha=alpha)
#     ax.plot(gt, core.calculate_population('dark'), color='g', ls=ls, lw=2.5, alpha=alpha)
#     ax.plot(gt, core.calculate_population('doubly excited'), color='b', ls=ls, lw=2.5, alpha=alpha)


# psi_ee = np.array([1, 0, 0, 0], dtype=complex)
# psi_gg = np.array([0, 0, 0, 1], dtype=complex)
# constants = Constants()
# hbar_eV_ps = constants.hbar_ps / constants.eV

# # Reference radiative decay rate gamma_q1 (ps^-1)
# probe_core = build_coherent_core(
#     E_L_eV=1.6, rabi_mag=0.0, 
#     psi0=psi_gg, tf=1.0, steps=1
# )
# Gamma = probe_core.system_params.gamma_q1
# tf_diss = 5.0 / Gamma
# steps_diss = 400

# # Physical Parameters Control
# rabi_drive = 2 * Gamma
# dimer_r_nm = 50.0 
# t_opt_val = 0.0
# t_vib_val = 4.0

# # # 1. Build Cores for Initial State: Doubly Excited
# # core_ee_driven = build_coherent_core(
# #     E_L_eV=1.6, rabi_mag=rabi_drive,
# #     psi0=psi_ee, tf=tf_diss, steps=steps_diss, r_nm=dimer_r_nm,
# #     T_opt=t_opt_val, T_vib=t_vib_val
# # )
# # core_ee_undriven = build_coherent_core(
# #     E_L_eV=1.6, rabi_mag=0.0,
# #     psi0=psi_ee, tf=tf_diss, steps=steps_diss, r_nm=dimer_r_nm,
# #     T_opt=t_opt_val, T_vib=t_vib_val
# # )

# # # 2. Build Cores for Initial State: Ground State
# # core_gg_driven = build_coherent_core(
# #     E_L_eV=1.6, rabi_mag=rabi_drive,
# #     psi0=psi_gg, tf=tf_diss, steps=steps_diss, r_nm=dimer_r_nm,
# #     T_opt=t_opt_val, T_vib=t_vib_val
# # )
# # core_gg_undriven = build_coherent_core(
# #     E_L_eV=1.6, rabi_mag=0.0,
# #     psi0=psi_gg, tf=tf_diss, steps=steps_diss, r_nm=dimer_r_nm,
# #     T_opt=t_opt_val, T_vib=t_vib_val
# # )

# # fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# # # Subplot 1: From Doubly Excited State
# # plot_populations(axes[0], core_ee_driven, is_driven=True)
# # plot_populations(axes[0], core_ee_undriven, is_driven=False)
# # axes[0].set_title(r"H-Dimer Dynamics from $|e_1 e_2\rangle$ ($r = 50.0$ nm and $\gamma_{drive} = 2 \gamma_{opt}$)")
# # axes[0].set_xlabel(r"$\gamma t$", fontsize=12)
# # axes[0].set_ylabel("Population", fontsize=12)
# # axes[0].set_ylim([-0.05, 1.05])
# # axes[0].grid(True, linestyle=':', alpha=0.7)

# # # Subplot 2: From Ground State
# # plot_populations(axes[1], core_gg_driven, is_driven=True)
# # plot_populations(axes[1], core_gg_undriven, is_driven=False)
# # axes[1].set_title(r"H-Dimer Dynamics from $|g_1 g_2\rangle$ ($r = 50.0$ nm and $\gamma_{drive} = 2 \gamma_{opt}$)")
# # axes[1].set_xlabel(r"$\gamma t$", fontsize=12)
# # axes[1].set_ylim([-0.05, 1.05])
# # axes[1].grid(True, linestyle=':', alpha=0.7)

# # # Deduplicate legends and place outside
# # handles, labels = axes[1].get_legend_handles_labels()
# # fig.legend(handles, labels, loc='right', bbox_to_anchor=(0.7, 0.65), frameon=False, fontsize=11)

# # plt.tight_layout(rect=[0, 0, 0.85, 1])
# # plt.savefig('H_dimer_dynamics.png')
# # plt.show()


# fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# # --- Subplot 1: Varying distance (50 nm vs 10 nm) at fixed drive (2 Gamma) ---
# rabi_fixed = 2.0 * Gamma
# dist_1, dist_2 = 50.0, 10.0

# core_dist_1 = build_coherent_core(
#     E_L_eV=1.6, rabi_mag=rabi_fixed,
#     psi0=psi_gg, tf=tf_diss, steps=steps_diss, r_nm=dist_1,
#     T_opt=t_opt_val, T_vib=t_vib_val
# )
# core_dist_2 = build_coherent_core(
#     E_L_eV=1.6, rabi_mag=rabi_fixed,
#     psi0=psi_gg, tf=tf_diss, steps=steps_diss, r_nm=dist_2,
#     T_opt=t_opt_val, T_vib=t_vib_val
# )

# plot_all_populations(axes[0], core_dist_1, ls='-')
# plot_all_populations(axes[0], core_dist_2, ls='--')

# axes[0].set_title(r"H-Dimer Dynamics from $|g_1 g_2\rangle$ ($\Omega = 2 \gamma_{opt}$)")
# axes[0].set_xlabel(r"$\gamma t$", fontsize=12)
# axes[0].set_ylabel("Population", fontsize=12)
# axes[0].set_ylim([-0.05, 1.05])
# axes[0].grid(True, linestyle=':', alpha=0.7)

# legend_elements_1 = [
#     Line2D([0], [0], color='k', lw=2.5, label=r'$P_{gg}$'),
#     Line2D([0], [0], color='r', lw=2.5, label=r'$P_{bright}$'),
#     Line2D([0], [0], color='g', lw=2.5, label=r'$P_{dark}$'),
#     Line2D([0], [0], color='b', lw=2.5, label=r'$P_{ee}$'),
#     Line2D([0], [0], color='gray', lw=2.5, ls='-', label=fr'$r = {dist_1}$ nm'),
#     Line2D([0], [0], color='gray', lw=2.5, ls='--', label=fr'$r = {dist_2}$ nm')
# ]
# axes[0].legend(handles=legend_elements_1, loc='right', bbox_to_anchor=(0.95, 0.65), frameon=False, fontsize=11)

# # --- Subplot 2: Varying drive (5 Gamma vs 50 Gamma) at fixed distance (5 nm) ---
# dist_fixed = 5.0
# drive_1, drive_2 = 5.0, 50.0

# core_drive_1 = build_coherent_core(
#     E_L_eV=1.6, rabi_mag=drive_1 * Gamma,
#     psi0=psi_gg, tf=tf_diss, steps=steps_diss, r_nm=dist_fixed,
#     T_opt=t_opt_val, T_vib=t_vib_val
# )
# core_drive_2 = build_coherent_core(
#     E_L_eV=1.6, rabi_mag=drive_2 * Gamma,
#     psi0=psi_gg, tf=tf_diss, steps=steps_diss, r_nm=dist_fixed,
#     T_opt=t_opt_val, T_vib=t_vib_val
# )

# plot_all_populations(axes[1], core_drive_1, ls='-')
# plot_all_populations(axes[1], core_drive_2, ls='--')

# axes[1].set_title(fr"H-Dimer Dynamics from $|g_1 g_2\rangle$ ($r = {dist_fixed}$ nm)")
# axes[1].set_xlabel(r"$\gamma t$", fontsize=12)
# axes[1].set_ylim([-0.05, 1.05])
# axes[1].grid(True, linestyle=':', alpha=0.7)

# legend_elements_2 = [
#     Line2D([0], [0], color='k', lw=2.5, label=r'$P_{gg}$'),
#     Line2D([0], [0], color='r', lw=2.5, label=r'$P_{bright}$'),
#     Line2D([0], [0], color='g', lw=2.5, label=r'$P_{dark}$'),
#     Line2D([0], [0], color='b', lw=2.5, label=r'$P_{ee}$'),
#     Line2D([0], [0], color='gray', lw=2.5, ls='-', label=fr'$\Omega = {drive_1} \gamma_{{opt}}$'),
#     Line2D([0], [0], color='gray', lw=2.5, ls='--', label=fr'$\Omega = {drive_2} \gamma_{{opt}}$')
# ]
# axes[1].legend(handles=legend_elements_2, loc='right', bbox_to_anchor=(0.95, 0.65), frameon=False, fontsize=11)

# plt.tight_layout()
# plt.savefig('H_dimer_strong_drive.png')
# plt.show()












# # fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# # # --- Panel (a): Ground-State Stability with Laser Off (Omega = 0, T_opt = 0 K, psi0 = |g1, g2>) ---
# # core_a = build_coherent_core(
# #     E_L_eV=1.6, rabi_mag=0.0, J_val=0.0,
# #     psi0=psi_gg, tf=tf_diss, steps=steps_diss
# # )
# # gt_a = core_a.times * Gamma
# # axes[0, 0].plot(gt_a, core_a.calculate_population('ground'), color='darkblue', lw=2.5, label=r'Code $P_{gg}(t)$')
# # axes[0, 0].plot(gt_a, core_a.calculate_population('doubly excited'), color='crimson', lw=2.5, label=r'Code $P_{ee}(t)$')
# # axes[0, 0].axhline(1.0, color='darkblue', ls='--', alpha=0.6, label=r'Exact $P_{gg} = 1.0$')
# # axes[0, 0].axhline(0.0, color='crimson', ls='--', alpha=0.6, label=r'Exact $P_{ee} = 0.0$')
# # axes[0, 0].set_ylim([-0.05, 1.08])
# # axes[0, 0].set_title(r'(a) Vacuum Ground-State Stability ($\Omega_{\mathrm{mag}}=0, T_{\mathrm{opt}}=0\ \mathrm{K}, \psi_0=|g_1g_2\rangle$)')
# # axes[0, 0].set_xlabel(r'$\gamma t$')
# # axes[0, 0].set_ylabel('Population')
# # axes[0, 0].legend(frameon=False, loc='center right')
# # axes[0, 0].grid(True, linestyle=':', alpha=0.6)

# # # --- Panel (b): Spontaneous Decay from |e1, e2> in Rotating Frame (Omega = 0, E_L = 1.6 eV) ---
# # core_b = build_coherent_core(
# #     E_L_eV=1.6, rabi_mag=0.0, J_val=0.0,
# #     psi0=psi_ee, tf=tf_diss, steps=steps_diss
# # )
# # gt_b = core_b.times * Gamma
# # axes[0, 1].plot(gt_b, core_b.calculate_population('doubly excited'), color='crimson', lw=2.5, label=r'Code $P_{ee}(t)$')
# # axes[0, 1].plot(gt_b, core_b.calculate_population('ground'), color='darkblue', lw=2.5, label=r'Code $P_{gg}(t)$')
# # axes[0, 1].plot(gt_b, np.exp(-2.0 * gt_b), color='black', ls='--', lw=1.8, label=r'Exact $e^{-2\gamma t}$')
# # axes[0, 1].plot(gt_b, (1.0 - np.exp(-gt_b))**2, color='gray', ls='--', lw=1.8, label=r'Exact $(1 - e^{-\gamma t})^2$')
# # axes[0, 1].set_ylim([-0.05, 1.08])
# # axes[0, 1].set_title(r'(b) Spontaneous Decay in Rotating Frame ($\Omega_{\mathrm{mag}}=0, \psi_0=|e_1e_2\rangle$)')
# # axes[0, 1].set_xlabel(r'$\gamma t$')
# # axes[0, 1].set_ylabel('Population')
# # axes[0, 1].legend(frameon=False, loc='center right')
# # axes[0, 1].grid(True, linestyle=':', alpha=0.6)

# # # --- Panel (c): Weak Resonant Drive Saturation (Omega = 0.5 * gamma, Delta = 0) ---
# # rabi_c = 10 * Gamma
# # core_c = build_coherent_core(
# #     E_L_eV=1.6, rabi_mag=rabi_c, J_val=0.0,
# #     psi0=psi_gg, tf=8.0 / Gamma, steps=500
# # )
# # gt_c = core_c.times * Gamma
# # pe_ss_c = (4.0 * rabi_c**2) / (Gamma**2 + 8.0 * rabi_c**2)  # = 1/3
# # axes[1, 0].plot(gt_c, core_c.calculate_population('ground'), color='darkblue', lw=2.5, label=r'Code $P_{gg}(t)$')
# # axes[1, 0].plot(gt_c, core_c.calculate_population('doubly excited'), color='crimson', lw=2.5, label=r'Code $P_{ee}(t)$')
# # axes[1, 0].axhline((1.0 - pe_ss_c)**2, color='darkblue', ls='--', lw=1.8,
# #                    label=fr'Exact Bloch $P_{{gg,\mathrm{{ss}}}} \approx {(1.0-pe_ss_c)**2:.3f}$')
# # axes[1, 0].axhline(pe_ss_c**2, color='crimson', ls='--', lw=1.8,
# #                    label=fr'Exact Bloch $P_{{ee,\mathrm{{ss}}}} \approx {pe_ss_c**2:.3f}$')
# # axes[1, 0].set_ylim([-0.05, 1.08])
# # axes[1, 0].set_title(r'(c) Weak Resonant Drive ($\Omega_{\mathrm{mag}} = 2\gamma, \Delta = 0$)')
# # axes[1, 0].set_xlabel(r'$\gamma t$')
# # axes[1, 0].set_ylabel('Population')
# # axes[1, 0].legend(frameon=False, loc='upper right')
# # axes[1, 0].grid(True, linestyle=':', alpha=0.6)

# # # --- Panel (d): Steady-State Lorentzian Spectrum vs. Detuning Delta / gamma ---
# # detun_grid = np.linspace(-6.0 * Gamma, 6.0 * Gamma, 61)
# # P_gg_ss_list = np.zeros_like(detun_grid)
# # P_ee_ss_list = np.zeros_like(detun_grid)

# # for idx, det in enumerate(detun_grid):
# #     E_L_val = 1.6 - det * hbar_eV_ps
# #     core_d = build_coherent_core(
# #         E_L_eV=E_L_val, rabi_mag=rabi_c, J_val=0.0,
# #         psi0=psi_gg, tf=1.0, steps=1, ss_method="null_space"
# #     )
# #     P_gg_ss_list[idx] = np.real(np.trace(core_d.proj_g1g2 @ core_d.rho))
# #     P_ee_ss_list[idx] = np.real(np.trace(core_d.proj_e1e2 @ core_d.rho))

# # pe_lorentz = (4.0 * rabi_c**2) / (Gamma**2 + 4.0 * detun_grid**2 + 8.0 * rabi_c**2)
# # axes[1, 1].plot(detun_grid / Gamma, P_gg_ss_list, color='darkblue', lw=2.5, label=r'Code $P_{gg,\mathrm{ss}}(\Delta)$')
# # axes[1, 1].plot(detun_grid / Gamma, P_ee_ss_list, color='crimson', lw=2.5, label=r'Code $P_{ee,\mathrm{ss}}(\Delta)$')
# # axes[1, 1].plot(detun_grid / Gamma, (1.0 - pe_lorentz)**2, color='black', ls='--', lw=1.8, label=r'Exact $(1 - p_{e,\mathrm{ss}}(\Delta))^2$')
# # axes[1, 1].plot(detun_grid / Gamma, pe_lorentz**2, color='gray', ls='--', lw=1.8, label=r'Exact $p_{e,\mathrm{ss}}(\Delta)^2$')
# # axes[1, 1].set_ylim([-0.05, 1.08])
# # axes[1, 1].set_title(r'(d) Steady-State Resonance Spectrum vs. Detuning ($\Omega_{\mathrm{mag}} = 0.5\gamma$)')
# # axes[1, 1].set_xlabel(r'Laser Detuning $\Delta / \gamma = (\omega_q - \omega_L) / \gamma$')
# # axes[1, 1].set_ylabel('Steady-State Population')
# # axes[1, 1].legend(frameon=False, loc='center right')
# # axes[1, 1].grid(True, linestyle=':', alpha=0.6)

# # plt.tight_layout()
# # plt.show()


















print(time.time() - t0, "seconds")








