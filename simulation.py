import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

# ---------------------------------------------------------
# 1. Physical Constants and Initial Parameters
# ---------------------------------------------------------
HALF_LIFE_A = 2.5  
HALF_LIFE_B = 10.0 

LAMBDA_A = np.log(2) / HALF_LIFE_A
LAMBDA_B = np.log(2) / HALF_LIFE_B

INITIAL_POPULATIONS = [10000.0, 0.0, 0.0] 

# ---------------------------------------------------------
# 2. Time Domain Setup
# ---------------------------------------------------------
T_START = 0.0
T_END = 50.0  
NUM_TIME_POINTS = 500

t_eval = np.linspace(T_START, T_END, NUM_TIME_POINTS)

# ---------------------------------------------------------
# 3. Differential Equation System Definition
# ---------------------------------------------------------
def compute_decay_derivatives(t, y, lambda_a, lambda_b):
    N_A, N_B, N_C = y
    dN_A_dt = -lambda_a * N_A
    dN_B_dt = (lambda_a * N_A) - (lambda_b * N_B)
    dN_C_dt = lambda_b * N_B
    return [dN_A_dt, dN_B_dt, dN_C_dt]

# ---------------------------------------------------------
# 4. Numerical Integration Execution
# ---------------------------------------------------------
integration_result = solve_ivp(
    fun=lambda t, y: compute_decay_derivatives(t, y, LAMBDA_A, LAMBDA_B),
    t_span=(T_START, T_END),
    y0=INITIAL_POPULATIONS,
    t_eval=t_eval,
    method='RK45', 
    rtol=1e-6,
    atol=1e-9
)

populations_A = integration_result.y[0]
populations_B = integration_result.y[1]
populations_C = integration_result.y[2]

# ---------------------------------------------------------
# 5. Quantitative Visualization
# ---------------------------------------------------------
plt.figure(figsize=(10, 6))

plt.plot(t_eval, populations_A, label='Isotope A (Parent)', color='blue', linewidth=2)
plt.plot(t_eval, populations_B, label='Isotope B (Daughter)', color='orange', linewidth=2)
plt.plot(t_eval, populations_C, label='Isotope C (Stable)', color='green', linewidth=2)

if LAMBDA_B != LAMBDA_A:
    t_max_theoretical = np.log(LAMBDA_B / LAMBDA_A) / (LAMBDA_B - LAMBDA_A)
    max_B_index = np.argmax(populations_B)
    max_B_value = populations_B[max_B_index]
    plt.plot(t_max_theoretical, max_B_value, 'ko', label=f'Peak B ($t_{{max}} \\approx {t_max_theoretical:.2f}$)')

plt.title('Kinematics of a Three-Stage Radioactive Decay Chain', fontsize=14)
plt.xlabel('Time (Arbitrary Units)', fontsize=12)
plt.ylabel('Number of Nuclei', fontsize=12)

plt.grid(True, which='both', linestyle='--', alpha=0.6)
plt.legend(loc='center right', fontsize=11)

plt.savefig('decay_simulation_plot.png', dpi=300, bbox_inches='tight')
plt.show()