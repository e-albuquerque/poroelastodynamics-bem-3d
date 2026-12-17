import numpy as np


def stehfest_nodes(t_val: float, n_terms: int = 8) -> np.ndarray:
    """Retorna os nós reais de Laplace s_k = k * ln(2) / t do algoritmo de Stehfest."""
    k = np.arange(1, n_terms + 1, dtype=float)
    return (k * np.log(2.0) / float(t_val)).astype(np.complex128)


def durbin_laplace_nodes(t_max: float, n_modes: int = 32, alpha_t_max: float = 5.0) -> np.ndarray:
    """
    Gera os nós complexos s_k = sigma + i * k * pi / T (k = 0..n_modes) para
    inversão numérica de Laplace pelo algoritmo de Durbin (série de Fourier
    exponencialmente amortecida com meio-período T = 1.2 * t_max).
    """
    half_period = 1.2 * float(t_max)
    sigma = float(alpha_t_max) / half_period
    k = np.arange(0, n_modes + 1, dtype=float)
    omega_k = k * (np.pi / half_period)
    return sigma + 1j * omega_k


def input_data():
    """
    Define os dados de entrada do problema padrão de validação de Poroelastodinâmica
    Linear 3D Acoplada de Biot nos domínios da Frequência (exp(+i*omega*t), s = +i*omega)
    e de Laplace (s = sigma + i*omega, Re(s) >= 0) pelo MEC 3D (POROBEM3D):

    Cubo poroelástico saturado [0, L]^3 (L = 3.0) em arenito de Berea (Berea Sandstone),
    confinado lateralmente (faces laterais e base lisas e impermeáveis) submetido a
    tração normal uniforme no topo drenado p = 0 (benchmark clássico de Cheng, Badmus
    & Beskos, 1991; Domínguez, 1993, Seção 9.8, Figura 9.4; e Schanz & Cheng, 2000
    para o regime transiente em Laplace sob degrau de Heaviside).
    """
    title = 'COUPLED 3D BIOT POROELASTIC CUBE: HARMONIC TRACTION ON DRAINED TOP (QUAD9)'
    file_name = 'cubo'
    dat_file = 'poro3d.dat'

    # Modo espectral unificado:
    #   - 'frequency' : regime harmônico exp(+i*omega*t), s = +i*omega (usa 'frequencies')
    #   - 'laplace'   : domínio de Laplace Re(s) >= 0 (usa 'laplace_s', ex.: Durbin/Stehfest)
    domain_type = 'frequency'

    L = 3.0
    P0 = 100.0
    P_top = 0.0  # Poropressão prescrita no topo (0.0 = superfície livremente drenada)

    # Condições de contorno poroelásticas 3D (4 graus de liberdade por nó):
    #   type_x / type_y / type_z : 0 = deslocamento (u1, u2, u3), 1 = tração total (t1, t2, t3)
    #   type_p                   : 0 = poropressão (p),           1 = fluxo normal de Darcy (q_n)
    #
    # Problema clássico da coluna poroelástica saturada confinada no cubo [0, L]^3:
    #   Base   (z = 0):  t1 = 0, t2 = 0, u3 = 0,   q_n = 0  (apoio liso e impermeável)
    #   Topo   (z = L):  t1 = 0, t2 = 0, t3 = -P0, p   = 0  (carga normal e superfície drenada)
    #   Left   (x = 0):  u1 = 0, t2 = 0, t3 = 0,   q_n = 0  (confinamento liso e impermeável)
    #   Right  (x = L):  u1 = 0, t2 = 0, t3 = 0,   q_n = 0  (confinamento liso e impermeável)
    #   Front  (y = 0):  t1 = 0, u2 = 0, t3 = 0,   q_n = 0  (confinamento liso e impermeável)
    #   Back   (y = L):  t1 = 0, u2 = 0, t3 = 0,   q_n = 0  (confinamento liso e impermeável)
    bound_cond = {
        'botton': {
            'type_x': 1, 'value_x': [0.0, 0.0],
            'type_y': 1, 'value_y': [0.0, 0.0],
            'type_z': 0, 'value_z': [0.0, 0.0],
            'type_p': 1, 'value_p': [0.0, 0.0],
        },
        'top': {
            'type_x': 1, 'value_x': [0.0, 0.0],
            'type_y': 1, 'value_y': [0.0, 0.0],
            'type_z': 1, 'value_z': [-P0, 0.0],
            'type_p': 0, 'value_p': [P_top, 0.0],
        },
        'left': {
            'type_x': 0, 'value_x': [0.0, 0.0],
            'type_y': 1, 'value_y': [0.0, 0.0],
            'type_z': 1, 'value_z': [0.0, 0.0],
            'type_p': 1, 'value_p': [0.0, 0.0],
        },
        'right': {
            'type_x': 0, 'value_x': [0.0, 0.0],
            'type_y': 1, 'value_y': [0.0, 0.0],
            'type_z': 1, 'value_z': [0.0, 0.0],
            'type_p': 1, 'value_p': [0.0, 0.0],
        },
        'front': {
            'type_x': 1, 'value_x': [0.0, 0.0],
            'type_y': 0, 'value_y': [0.0, 0.0],
            'type_z': 1, 'value_z': [0.0, 0.0],
            'type_p': 1, 'value_p': [0.0, 0.0],
        },
        'back': {
            'type_x': 1, 'value_x': [0.0, 0.0],
            'type_y': 0, 'value_y': [0.0, 0.0],
            'type_z': 1, 'value_z': [0.0, 0.0],
            'type_p': 1, 'value_p': [0.0, 0.0],
        },
    }

    # 9 propriedades físicas de Biot do Arenito de Berea (Berea Sandstone)
    # Unidades consistentes: GPa (ou 10^9 N/m^2), m, ton/m^3, ms (Domínguez 1993, Sec. 9.8)
    G = 6.0                   # Módulo de cisalhamento drenado G (mu)
    nu = 0.2                  # Coeficiente de Poisson drenado (nu)
    rhos = 2.8                # Massa específica dos grãos sólidos (rho_s)
    rhof = 1.0                # Massa específica do fluido nos poros (rho_f)
    rhoad = 0.15              # Densidade de massa adicional (rho_a)
    poro = 0.19               # Porosidade (phi)
    b = 190.0                 # Constante de dissipação viscosa de Biot (b = phi^2 / kappa)
    Q = 1.399                 # Constante elástica de acoplamento Q de Biot
    R = 0.444                 # Constante elástica fluida R de Biot

    # Constantes constitutivas 3D derivadas de Biot
    E = 2.0 * G * (1.0 + nu)
    lam = 2.0 * G * nu / (1.0 - 2.0 * nu)
    M_d = lam + 2.0 * G                                    # Módulo edométrico drenado (lambda + 2G)
    ro11 = (1.0 - poro) * rhos + rhoad
    ro12 = -rhoad
    ro22 = poro * rhof + rhoad
    rho = (1.0 - poro) * rhos + poro * rhof                # Massa específica total da mistura
    alpha = poro * (1.0 + Q / R)                           # Coeficiente de tensão efetiva de Biot
    M_biot = R / (poro ** 2)                               # Módulo de armazenamento M de Biot
    kappa = (poro ** 2) / b                                # Permeabilidade hidráulica estática de Darcy
    beta_p = alpha / M_d                                   # Fator estático de contorno alpha / M_d
    M_u = M_d + (alpha ** 2) * M_biot                      # Módulo edométrico não-drenado M_u
    nu_u = (M_u - 2.0 * G) / (2.0 * (M_u - G))             # Coeficiente de Poisson não-drenado
    cf0 = R / b                                            # Difusividade hidráulica estática c_{f,0}
    eps_p0 = (alpha ** 2) * M_biot / M_d                   # Acoplamento adimensional estático

    # Primeira frequência natural longitudinal não-drenada da coluna confinada (quarto de onda)
    w1 = (np.pi / (2.0 * L)) * np.sqrt(M_u / rho)

    # 51 frequências de 0 (limite estático drenado exato!) até 4 * w1 (evitando os polos 1*w1 e 3*w1)
    frequencies = np.linspace(0.0, 4.0 * w1, 51)

    # Parâmetros opcionais para o modo Laplace ('domain_type': 'laplace'):
    # Por padrão define nós complexos de Durbin para inversão transiente sob degrau de Heaviside
    # (benchmark de Schanz & Cheng, 2000: ~2,5 ciclos completos de propagação da onda P1)
    t_max = 10.0
    laplace_half_period = 1.2 * t_max
    laplace_s = durbin_laplace_nodes(t_max=t_max, n_modes=24, alpha_t_max=4.5)
    laplace_inversion = True
    time_grid = np.linspace(0.05, t_max, 240)

    # Ponto interno central do cubo [0, L]^3 (z = L/2 = 1.5 m)
    int_points = [[0.5 * L, 0.5 * L, 0.5 * L]]

    # Superfície física (e coordenada opcional) cujo nó central será monitorado em disptra_bound.dat
    target_surface = 'top'
    target_coord = None

    # Ativa/desativa comparação com a solução analítica 1D acoplada de Biot no pós-processamento
    compare_analytical = True

    return {
        'title': title,
        'file_name': file_name,
        'dat_file': dat_file,
        'domain_type': domain_type,
        'bound_cond': bound_cond,
        'L': L,
        'P0': P0,
        'P_top': P_top,
        'E': E,
        'G': G,
        'nu': nu,
        'rhos': rhos,
        'rhof': rhof,
        'rhoad': rhoad,
        'poro': poro,
        'b': b,
        'Q': Q,
        'R': R,
        'lam': lam,
        'M_d': M_d,
        'M_u': M_u,
        'nu_u': nu_u,
        'ro11': ro11,
        'ro12': ro12,
        'ro22': ro22,
        'rho': rho,
        'alpha': alpha,
        'M_biot': M_biot,
        'kappa': kappa,
        'beta_p': beta_p,
        'cf0': cf0,
        'eps_p0': eps_p0,
        'w1': w1,
        'frequencies': frequencies,
        'laplace_s': laplace_s,
        'laplace_half_period': laplace_half_period,
        'laplace_inversion': laplace_inversion,
        'time_grid': time_grid,
        'int_points': int_points,
        'target_surface': target_surface,
        'target_coord': target_coord,
        'compare_analytical': compare_analytical,
    }


if __name__ == "__main__":
    d = input_data()
    print(f"Título               : {d['title']}")
    print(f"Domínio espectral    : {d['domain_type']}")
    print(f"Arquivo de malha     : {d['file_name']}.msh -> Entrada BEM: {d['dat_file']}")
    print(f"Superfícies físicas  : {list(d['bound_cond'].keys())}")
    print(
        f"Constantes de Biot   : alpha = {d['alpha']:.5f} | M = {d['M_biot']:.4f} | "
        f"kappa = {d['kappa']:.3e} | eps_P0 = {d['eps_p0']:.4f}"
    )
    print(
        f"Módulos 1D (dren/nd) : M_d = {d['M_d']:.4f} | M_u = {d['M_u']:.4f} | "
        f"nu_u = {d['nu_u']:.5f} | rho = {d['rho']:.4f} | w1 = {d['w1']:.6f}"
    )
    if d['domain_type'].lower() == 'laplace':
        print(f"Parâmetros Laplace s : {len(d['laplace_s'])} pontos | Superfície monitorada: '{d['target_surface']}'")
    else:
        print(f"Frequências omega    : {len(d['frequencies'])} pontos (0 a {d['frequencies'][-1]:.4f}) | Superfície monitorada: '{d['target_surface']}'")
