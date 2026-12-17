"""
Pós-processador didático e validação analítica para o solver POROBEM3D
(MEC 3D Poroelastodinâmico Linear Acoplado de Biot nos domínios da Frequência e
de Laplace — elementos superficiais isoparamétricos quadráticos quad9 e tri6).

Funções principais:
  1. Lê 'disptra_bound.dat' (18 colunas: Re/Im de s, u_1..u_3, t_1..t_3, p, q_n).
  2. Gera o painel geral 2x2 'disptra_bound.png' válido para qualquer geometria 3D.
  3. Calcula a solução analítica exata 1D acoplada de Biot no parâmetro complexo
     unificado s (Frequência s = +i*omega ou Laplace s = sigma + i*omega), imprime
     erros relativos L2 e salva 'validacao_poro_1d.png' (reproduzindo a Figura 9.4
     de Domínguez, 1993 + fluxo normal de drenagem de Darcy).
  4. No modo Laplace com inversão transiente habilitada (Durbin / Stehfest),
     reconstrói e valida a resposta transiente no tempo u_3(L, t), q_n(L, t) e
     (quando disponível em saidaPoro3D.dat) a poropressão interna p(z, t) sob
     carga em degrau de Heaviside (benchmark de Schanz & Cheng, 2000), salvando
     'validacao_laplace_transiente.png'.
"""

import math
import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import input_data


def _complex_tanh_stable(w: complex) -> complex:
    """
    Calcula tanh(w) de forma numericamente estável em todo o plano complexo
    evitando overflow exponencial quando |Re(w)| >> 1.
    """
    if np.real(w) < 0.0:
        w = -w
        sign = -1.0
    else:
        sign = 1.0
    e2w = np.exp(-2.0 * w)
    return sign * (1.0 - e2w) / (1.0 + e2w)


def _enforce_radiation_zeta(z: complex) -> complex:
    """Impõe Re(zeta) > 0, ou Re(zeta) == 0 e Im(zeta) >= 0 (Sommerfeld)."""
    if np.real(z) < 0.0 or (np.real(z) == 0.0 and np.imag(z) < 0.0):
        return -z
    return z


def analytical_poroelastic_column(s_array, params, z_eval=None):
    """
    Solução analítica exata unidimensional acoplada de Biot (1956) / Cheng, Badmus
    & Beskos (1991) / Domínguez (1993, Fig. 9.4) / Schanz & Cheng (2000) no
    parâmetro complexo unificado s in C (Re(s) >= 0):
      - Frequência harmônica exp(+i*omega*t): passe s_array = 1j * omega_array
      - Domínio de Laplace Re(s) >= 0       : passe s_array = sigma + 1j * omega

    Problema de validação na coluna poroelástica saturada confinada (0 <= z <= L):
      - Base (z = 0): u_3(0) = 0 e contorno impermeável q_n(0) = 0 => p'(0) = 0
      - Topo (z = L): tração total t_3(L) = M_d*u_3'(L) - alpha*p(L) = -P0
                      e poropressão prescrita p(L) = P_top (0.0 = topo drenado)

    Usa tanh(zeta_l * L) estável (livre de overflow) e razão modal livre de
    singularidade inclusive nos limites desacoplados (alpha_tilde = 0) e s -> 0.
    Retorna dicionário com vetores complexos 'u3_top' e 'qn_top' (e, se z_eval
    for fornecido, também 'u3_z' e 'p_z' na coordenada z = z_eval).
    """
    G = float(params['G'])
    nu = float(params['nu'])
    rhos = float(params['rhos'])
    rhof = float(params['rhof'])
    rhoad = float(params['rhoad'])
    phi = float(params['poro'])
    b = float(params['b'])
    Q = float(params['Q'])
    R = float(params['R'])
    L = float(params['L'])
    P0 = complex(params.get('P0', 0.0))
    P_top = complex(params.get('P_top', 0.0))

    lam = 2.0 * G * nu / (1.0 - 2.0 * nu)
    M_d = lam + 2.0 * G
    ro11 = (1.0 - phi) * rhos + rhoad
    ro12 = -rhoad
    ro22 = phi * rhof + rhoad
    rho = (1.0 - phi) * rhos + phi * rhof
    alpha = phi * (1.0 + Q / R)
    M_biot = R / (phi * phi)

    s_arr = np.asarray(s_array, dtype=np.complex128)
    u3_top = np.zeros(s_arr.shape, dtype=np.complex128)
    qn_top = np.zeros(s_arr.shape, dtype=np.complex128)
    u3_z = np.zeros(s_arr.shape, dtype=np.complex128) if z_eval is not None else None
    p_z = np.zeros(s_arr.shape, dtype=np.complex128) if z_eval is not None else None

    for idx, s in enumerate(s_arr):
        if abs(s) <= 1e-13:
            # Limite estático drenado exato (s -> 0 em domínio finito L)
            u3_top[idx] = (-P0 + alpha * P_top) * L / M_d
            qn_top[idx] = 0.0 + 0.0j
            if z_eval is not None:
                u3_z[idx] = (-P0 + alpha * P_top) * float(z_eval) / M_d
                p_z[idx] = P_top
            continue

        denom_s = b + s * ro22
        kappa_dyn = (phi * phi) / denom_s
        beta_dyn = s * rhof * kappa_dyn
        rho_dyn = (b * rho + s * (ro11 * ro22 - ro12 * ro12)) / denom_s
        alpha_dyn = alpha - beta_dyn

        a_mech = (rho_dyn * s * s) / M_d
        b_diff = s / (M_biot * kappa_dyn)
        c_cpl = (s * alpha_dyn * alpha_dyn) / (M_d * kappa_dyn)

        if abs(alpha_dyn) <= 1e-15 * max(1.0, abs(alpha), abs(beta_dyn)):
            z1_sq = b_diff
            z2_sq = a_mech
            z1 = _enforce_radiation_zeta(np.sqrt(z1_sq))
            z2 = _enforce_radiation_zeta(np.sqrt(z2_sq))
            mu1 = 0.0 + 0.0j
            eta2 = 0.0 + 0.0j
        else:
            s_sum = a_mech + b_diff + c_cpl
            d0 = b_diff + c_cpl - a_mech
            disc = np.sqrt(d0 * d0 + 4.0 * a_mech * c_cpl)
            if np.real(np.conj(d0) * disc) < 0.0:
                disc = -disc

            if abs(s_sum + disc) >= abs(s_sum - disc):
                z1_sq = 0.5 * (s_sum + disc)
                z2_sq = (a_mech * b_diff) / z1_sq if abs(z1_sq) > 0.0 else 0.0j
            else:
                z2_sq = 0.5 * (s_sum - disc)
                z1_sq = (a_mech * b_diff) / z2_sq if abs(z2_sq) > 0.0 else 0.0j

            z1 = _enforce_radiation_zeta(np.sqrt(z1_sq))
            z2 = _enforce_radiation_zeta(np.sqrt(z2_sq))

            # Razões modais: mu1 = 1/eta1 (modo P2), eta2 (modo P1) — equivalentes a
            # eta_l = (M_d * z_l^2 - rho_dyn * s^2) / (alpha_dyn * z_l) e livres de 0/0!
            z1_minus_a = 0.5 * (d0 + disc)
            mu1 = (alpha_dyn * z1) / (M_d * z1_minus_a)
            eta2 = (s * alpha_dyn * z2) / (kappa_dyn * z2_sq - s / M_biot)

        th1 = _complex_tanh_stable(z1 * L)
        th2 = _complex_tanh_stable(z2 * L)

        denom = M_d * (z2 - mu1 * z1 * eta2)
        d2_tilde = (-P0 + (alpha - M_d * mu1 * z1) * P_top) / denom
        e1_tilde = P_top - eta2 * d2_tilde

        u_L = mu1 * th1 * e1_tilde + th2 * d2_tilde
        dp_L = z1 * th1 * e1_tilde + eta2 * z2 * th2 * d2_tilde

        u3_top[idx] = u_L
        qn_top[idx] = -kappa_dyn * dp_L - s * beta_dyn * u_L

        if z_eval is not None:
            zv = float(z_eval)
            sc1 = (np.exp(-z1 * (L - zv)) - np.exp(-z1 * (L + zv))) / (1.0 + np.exp(-2.0 * z1 * L))
            sc2 = (np.exp(-z2 * (L - zv)) - np.exp(-z2 * (L + zv))) / (1.0 + np.exp(-2.0 * z2 * L))
            cc1 = (np.exp(-z1 * (L - zv)) + np.exp(-z1 * (L + zv))) / (1.0 + np.exp(-2.0 * z1 * L))
            cc2 = (np.exp(-z2 * (L - zv)) + np.exp(-z2 * (L + zv))) / (1.0 + np.exp(-2.0 * z2 * L))
            u3_z[idx] = mu1 * sc1 * e1_tilde + sc2 * d2_tilde
            p_z[idx] = cc1 * e1_tilde + eta2 * cc2 * d2_tilde

    out = {'u3_top': u3_top, 'qn_top': qn_top}
    if z_eval is not None:
        out['u3_z'] = u3_z
        out['p_z'] = p_z
    return out


def parse_internal_history(saida_file="saidaPoro3D.dat", pt_index: int = 1):
    """
    Extrai de 'saidaPoro3D.dat' o histórico espectral (u1, u2, u3, p) do ponto
    interno 'pt_index' (1-based) para todos os parâmetros s_m analisados.
    """
    p_file = Path(saida_file)
    if not p_file.exists():
        return None

    lines = p_file.read_text(encoding="utf-8", errors="ignore").splitlines()
    u1_list, u2_list, u3_list, p_list = [], [], [], []
    in_internal = False

    num_re = r"[-+]?\d+\.\d+E[-+]?\d+"
    pair_re = re.compile(rf"({num_re})\s*,\s*({num_re})", re.IGNORECASE)

    for ln in lines:
        if "INTERNAL POINTS - DISPLACEMENTS" in ln:
            in_internal = True
            continue
        if in_internal:
            if "*****" in ln:
                in_internal = False
                continue
            s_ln = ln.strip()
            if not s_ln or s_ln.startswith("PT"):
                continue
            toks = s_ln.split(None, 1)
            if toks and toks[0].isdigit() and int(toks[0]) == pt_index:
                pairs = pair_re.findall(toks[1])
                if len(pairs) >= 4:
                    u1_list.append(complex(float(pairs[0][0]), float(pairs[0][1])))
                    u2_list.append(complex(float(pairs[1][0]), float(pairs[1][1])))
                    u3_list.append(complex(float(pairs[2][0]), float(pairs[2][1])))
                    p_list.append(complex(float(pairs[3][0]), float(pairs[3][1])))

    if not u3_list:
        return None
    return {
        'u1': np.asarray(u1_list, dtype=np.complex128),
        'u2': np.asarray(u2_list, dtype=np.complex128),
        'u3': np.asarray(u3_list, dtype=np.complex128),
        'p': np.asarray(p_list, dtype=np.complex128),
    }


def invert_laplace_durbin(s_nodes, f_hat, t_grid, half_period=None, use_lanczos=False):
    """
    Inversão numérica de Laplace pelo algoritmo de Durbin (1974) para nós
    equidistantes s_k = sigma + i * k * pi / T (k = 0..N).
    """
    s_nodes = np.asarray(s_nodes, dtype=np.complex128)
    f_hat = np.asarray(f_hat, dtype=np.complex128)
    t_grid = np.asarray(t_grid, dtype=float)

    sigma = float(np.real(s_nodes[0]))
    if half_period is None:
        if len(s_nodes) >= 2 and abs(np.imag(s_nodes[1] - s_nodes[0])) > 0.0:
            half_period = float(np.pi / abs(np.imag(s_nodes[1] - s_nodes[0])))
        else:
            half_period = 1.2 * float(np.max(t_grid))

    n_modes = len(s_nodes) - 1
    k_idx = np.arange(1, n_modes + 1, dtype=float)
    omega_k = np.imag(s_nodes[1:])

    weights = np.ones_like(k_idx)
    if use_lanczos:
        x_l = k_idx / float(n_modes + 1)
        weights = np.sinc(x_l)
    else:
        weights[-1] = 0.5  # Fechamento trapezoidal suave

    f_t = np.zeros_like(t_grid, dtype=float)
    f0 = 0.5 * float(np.real(f_hat[0]))
    re_f = np.real(f_hat[1:])
    im_f = np.imag(f_hat[1:])

    for it, t_val in enumerate(t_grid):
        ang = omega_k * t_val
        series = f0 + np.sum(weights * (re_f * np.cos(ang) - im_f * np.sin(ang)))
        f_t[it] = (np.exp(sigma * t_val) / half_period) * series

    return f_t


def stehfest_weights(n_terms: int) -> np.ndarray:
    """Calcula os pesos V_k do algoritmo de Stehfest (n_terms par, ex.: 8 ou 10)."""
    if n_terms % 2 != 0 or n_terms < 2:
        raise ValueError("n_terms do algoritmo de Stehfest deve ser um inteiro par >= 2.")
    half = n_terms // 2
    v = np.zeros(n_terms, dtype=float)
    for k in range(1, n_terms + 1):
        j_min = (k + 1) // 2
        j_max = min(k, half)
        acc = 0.0
        for j in range(j_min, j_max + 1):
            num = (j ** half) * math.factorial(2 * j)
            den = (
                math.factorial(half - j)
                * math.factorial(j)
                * math.factorial(j - 1)
                * math.factorial(k - j)
                * math.factorial(2 * j - k)
            )
            acc += num / den
        v[k - 1] = ((-1.0) ** (k + half)) * acc
    return v


def invert_laplace_stehfest(f_hat_at_nodes, t_val: float) -> float:
    """Inversão pontual de Stehfest para f_hat avaliada em s_k = k * ln(2) / t_val."""
    f_arr = np.asarray(f_hat_at_nodes, dtype=np.complex128)
    v = stehfest_weights(len(f_arr))
    return float((np.log(2.0) / float(t_val)) * np.dot(v, np.real(f_arr)))


def main():
    inp_data = input_data.input_data()
    target_surface = inp_data.get('target_surface', 'contorno')

    bnd_file = Path("disptra_bound.dat")
    if not bnd_file.exists():
        raise FileNotFoundError(
            "Arquivo 'disptra_bound.dat' não encontrado. Execute primeiro o solver Fortran 'porobem3d'."
        )

    header_lines = [
        ln for ln in bnd_file.read_text(encoding="utf-8").splitlines()
        if ln.startswith("#")
    ]
    for h in header_lines:
        print(h)

    selected_node = ""
    domain_mode = "FREQ"
    for h in header_lines:
        m_node = re.search(r"Node:\s*(\d+)", h)
        if m_node:
            selected_node = m_node.group(1)
        m_dom = re.search(r"Domain:\s*([A-Za-z]+)", h)
        if m_dom:
            domain_mode = m_dom.group(1).upper()

    bnd_data = np.atleast_2d(np.loadtxt(bnd_file, comments="#"))
    s_bem = bnd_data[:, 0] + 1j * bnd_data[:, 1]
    u1_bem = bnd_data[:, 2] + 1j * bnd_data[:, 3]
    u2_bem = bnd_data[:, 4] + 1j * bnd_data[:, 5]
    u3_bem = bnd_data[:, 6] + 1j * bnd_data[:, 7]
    t1_bem = bnd_data[:, 8] + 1j * bnd_data[:, 9]
    t2_bem = bnd_data[:, 10] + 1j * bnd_data[:, 11]
    t3_bem = bnd_data[:, 12] + 1j * bnd_data[:, 13]
    p_bem = bnd_data[:, 14] + 1j * bnd_data[:, 15]
    qn_bem = bnd_data[:, 16] + 1j * bnd_data[:, 17]

    is_freq = (domain_mode == "FREQ")
    x_axis = np.imag(s_bem) if is_freq else np.abs(s_bem)
    x_label = r'Frequência angular $\omega$' if is_freq else r'Módulo do parâmetro de Laplace $|s|$'

    # --------------------------------------------------------------------------
    # 1. Figura geral 2x2 no nó monitorado ('disptra_bound.png')
    # --------------------------------------------------------------------------
    node_label = f"Nó {selected_node} ({target_surface})" if selected_node else f"Superfície '{target_surface}'"
    fig1, axes = plt.subplots(2, 2, figsize=(13.2, 9.4))

    axes[0, 0].plot(x_axis, np.abs(u1_bem), 'o-', lw=1.4, ms=3.8, label=r'$|u_1|$ ($x_1$)')
    axes[0, 0].plot(x_axis, np.abs(u2_bem), '^-', lw=1.4, ms=3.8, label=r'$|u_2|$ ($x_2$)')
    axes[0, 0].plot(x_axis, np.abs(u3_bem), 's-', lw=1.6, ms=4.2, label=r'$|u_3|$ ($x_3$)')
    u_top_lim = max(np.max(np.abs(u1_bem)), np.max(np.abs(u2_bem)), np.max(np.abs(u3_bem)), 1e-12)
    axes[0, 0].set_ylim(-0.04 * u_top_lim, 1.18 * u_top_lim)
    axes[0, 0].set_xlabel(x_label)
    axes[0, 0].set_ylabel(r'Magnitude do deslocamento $|u_i|$')
    axes[0, 0].set_title(f'Deslocamentos do Esqueleto Sólido 3D — {node_label}')
    axes[0, 0].grid(True, linestyle='--', alpha=0.5)
    axes[0, 0].legend(loc='upper right', frameon=True)

    axes[0, 1].plot(x_axis, np.abs(t1_bem), 'o-', lw=1.4, ms=3.8, color='tab:green', label=r'$|t_1|$ ($x_1$)')
    axes[0, 1].plot(x_axis, np.abs(t2_bem), '^-', lw=1.4, ms=3.8, color='tab:olive', label=r'$|t_2|$ ($x_2$)')
    axes[0, 1].plot(x_axis, np.abs(t3_bem), 's-', lw=1.6, ms=4.2, color='tab:red', label=r'$|t_3|$ ($x_3$)')
    t_top_lim = max(np.max(np.abs(t1_bem)), np.max(np.abs(t2_bem)), np.max(np.abs(t3_bem)), 1e-12)
    axes[0, 1].set_ylim(-0.04 * t_top_lim, 1.18 * t_top_lim)
    axes[0, 1].set_xlabel(x_label)
    axes[0, 1].set_ylabel(r'Magnitude da tração total $|t_i|$')
    axes[0, 1].set_title(f'Trações Poroelásticas Totais 3D — {node_label}')
    axes[0, 1].grid(True, linestyle='--', alpha=0.5)
    axes[0, 1].legend(loc='upper right', frameon=True)

    axes[1, 0].plot(x_axis, np.abs(p_bem), '^-', lw=1.5, ms=4.2, color='darkorange', label=r'$|p|$ (poropressão)')
    p_max = float(np.max(np.abs(p_bem)))
    if p_max > 1e-12:
        axes[1, 0].set_ylim(-0.04 * p_max, 1.18 * p_max)
    axes[1, 0].set_xlabel(x_label)
    axes[1, 0].set_ylabel(r'Poropressão $|p|$')
    axes[1, 0].set_title(f'Poropressão no Contorno — {node_label}')
    axes[1, 0].grid(True, linestyle='--', alpha=0.5)
    axes[1, 0].legend(loc='upper right', frameon=True)

    axes[1, 1].plot(x_axis, np.abs(qn_bem), 'd-', lw=1.5, ms=4.2, color='purple', label=r'$|q_n| = |\mathbf{q}\cdot\mathbf{n}|$')
    qn_max = max(float(np.max(np.abs(qn_bem))), 1e-12)
    axes[1, 1].set_ylim(-0.04 * qn_max, 1.18 * qn_max)
    axes[1, 1].set_xlabel(x_label)
    axes[1, 1].set_ylabel(r'Fluxo normal de Darcy $|q_n|$')
    axes[1, 1].set_title(f'Fluxo Normal de Filtração de Darcy — {node_label}')
    axes[1, 1].grid(True, linestyle='--', alpha=0.5)
    axes[1, 1].legend(loc='upper right', frameon=True)

    fig1.suptitle(f'POROBEM3D — Resposta Espectral 3D no Contorno (Modo {domain_mode})', fontsize=13.0, y=0.995)
    fig1.tight_layout(pad=2.0)
    fig1.savefig("disptra_bound.png", dpi=300, bbox_inches='tight')
    plt.close(fig1)
    print("Figura de resposta geral no contorno salva em 'disptra_bound.png'!")

    # --------------------------------------------------------------------------
    # 2. Validação analítica acoplada 1D/3D de Biot
    # --------------------------------------------------------------------------
    has_analytical_keys = all(k in inp_data for k in ('M_u', 'w1', 'P0', 'L'))
    if not (inp_data.get('compare_analytical', True) and has_analytical_keys):
        return

    w1 = float(inp_data['w1'])
    M_u = float(inp_data['M_u'])
    M_d = float(inp_data['M_d'])
    P0 = float(inp_data['P0'])
    L = float(inp_data['L'])
    scale_u = M_u / (max(abs(P0), 1e-12) * L)
    scale_q = M_u / (max(abs(P0), 1e-12) * w1 * L)

    int_pts = inp_data.get('int_points', [])
    z_eval = float(int_pts[0][2]) if (int_pts and len(int_pts[0]) >= 3) else None
    int_hist = parse_internal_history("saidaPoro3D.dat", pt_index=1) if z_eval is not None else None
    has_int_hist = (int_hist is not None and len(int_hist['u3']) == len(s_bem))

    exact_at_bem = analytical_poroelastic_column(s_bem, inp_data, z_eval=z_eval)
    u3_ref_c = exact_at_bem['u3_top']
    qn_ref_c = exact_at_bem['qn_top']

    rel_l2_u3_mag = np.linalg.norm(np.abs(u3_bem) - np.abs(u3_ref_c)) / max(np.linalg.norm(np.abs(u3_ref_c)), 1e-30)
    rel_l2_qn_mag = np.linalg.norm(np.abs(qn_bem) - np.abs(qn_ref_c)) / max(np.linalg.norm(np.abs(qn_ref_c)), 1e-30)
    rel_l2_u3_c = np.linalg.norm(u3_bem - u3_ref_c) / max(np.linalg.norm(u3_ref_c), 1e-30)
    rel_l2_qn_c = np.linalg.norm(qn_bem - qn_ref_c) / max(np.linalg.norm(qn_ref_c), 1e-30)

    print("=" * 80)
    print(f" VALIDAÇÃO ANALÍTICA 3D (POROBEM3D vs BIOT EXATA 1D — MODO {domain_mode})")
    print(f"   Erro relativo L2 (módulo)   : |u_3(L)| = {100.0 * rel_l2_u3_mag:.4f}% | |q_n(L)| = {100.0 * rel_l2_qn_mag:.4f}%")
    print(f"   Erro relativo L2 (complexo) :  u_3(L)  = {100.0 * rel_l2_u3_c:.4f}% |  q_n(L)  = {100.0 * rel_l2_qn_c:.4f}%")
    if has_int_hist:
        err_u3_int = np.linalg.norm(int_hist['u3'] - exact_at_bem['u3_z']) / max(np.linalg.norm(exact_at_bem['u3_z']), 1e-30)
        err_p_int = np.linalg.norm(int_hist['p'] - exact_at_bem['p_z']) / max(np.linalg.norm(exact_at_bem['p_z']), 1e-30)
        print(f"   Ponto interno (z = {z_eval:g})   :  u_3(z)  = {100.0 * err_u3_int:.4f}% |  p(z)    = {100.0 * err_p_int:.4f}%")
    print("=" * 80)

    if is_freq:
        w_max_norm = max(float(np.max(x_axis) / w1), 1.0)
        w_norm_exact = np.linspace(0.0, w_max_norm, 900)
        exact_res = analytical_poroelastic_column(1j * w_norm_exact * w1, inp_data)
        u3_exact_norm = np.abs(exact_res['u3_top']) * scale_u
        qn_exact_norm = np.abs(exact_res['qn_top']) * scale_q

        # Mascara polos quase-singulares muito acima do topo do gráfico para traçado limpo
        u_plot_max = 10.5
        u3_exact_plot = np.where(u3_exact_norm > 25.0, np.nan, u3_exact_norm)
        qn_cap = max(2.2 * float(np.max(np.abs(qn_bem) * scale_q)), 1e-6)
        qn_exact_plot = np.where(qn_exact_norm > 3.0 * qn_cap, np.nan, qn_exact_norm)

        # Curva elástica não-drenada pura (destaca o papel do acoplamento e drenagem no topo)
        arg_u = 0.5 * np.pi * np.maximum(w_norm_exact, 1e-8)
        with np.errstate(divide='ignore', invalid='ignore'):
            u3_undrained = np.where(w_norm_exact < 1e-6, 1.0, np.abs(np.tan(arg_u) / arg_u))
        u3_undrained = np.where(u3_undrained > 25.0, np.nan, u3_undrained)

        w_norm_bem = x_axis / w1
        u3_bem_norm = np.abs(u3_bem) * scale_u
        qn_bem_norm = np.abs(qn_bem) * scale_q

        fig2, axes2 = plt.subplots(1, 2, figsize=(13.6, 5.6))

        axes2[0].plot(
            w_norm_exact, u3_undrained, '--', color='silver', lw=1.4,
            label='Limite elástico não-drenado ($M_u$, sem drenagem)',
        )
        axes2[0].plot(
            w_norm_exact, u3_exact_plot, 'k-', lw=1.8,
            label='Analítica Exata Acoplada (Cheng et al., 1991)',
        )
        axes2[0].plot(
            w_norm_bem, u3_bem_norm, 'rx', ms=6.5, mew=1.5,
            label='MEC 3D (POROBEM3D)',
        )
        axes2[0].set_xlim(0.0, w_max_norm)
        axes2[0].set_ylim(0.0, max(u_plot_max, 1.08 * min(float(np.max(u3_bem_norm)), 12.0)))
        axes2[0].set_xlabel(r'Frequência adimensional $\omega / \omega_1$', fontsize=11)
        axes2[0].set_ylabel(r'Deslocamento adimensional $|u_3(L)|\, M_u / (P_0 L)$', fontsize=11)
        axes2[0].set_title(
            f'Deslocamento no topo (cf. Fig. 9.4, Domínguez 1993; Erro $L_2$: {100*rel_l2_u3_c:.2f}%)',
            fontsize=10.6,
        )
        axes2[0].grid(True, linestyle='--', alpha=0.45)
        axes2[0].legend(loc='upper right', frameon=True, fontsize=8.8)

        axes2[1].plot(
            w_norm_exact, qn_exact_plot, '-', color='navy', lw=1.8,
            label='Analítica Exata Acoplada (Biot)',
        )
        axes2[1].plot(
            w_norm_bem, qn_bem_norm, 'rx', ms=6.5, mew=1.5,
            label='MEC 3D (POROBEM3D)',
        )
        axes2[1].set_xlim(0.0, w_max_norm)
        axes2[1].set_ylim(0.0, 1.15 * max(float(np.max(qn_bem_norm)), 1e-12))
        axes2[1].set_xlabel(r'Frequência adimensional $\omega / \omega_1$', fontsize=11)
        axes2[1].set_ylabel(r'Fluxo de Darcy adimensional $|q_n(L)|\, M_u / (P_0 \omega_1 L)$', fontsize=11)
        axes2[1].set_title(
            f'Fluxo de drenagem no topo $p=0$ (Erro $L_2$: {100*rel_l2_qn_c:.2f}%)',
            fontsize=10.6,
        )
        axes2[1].grid(True, linestyle='--', alpha=0.45)
        axes2[1].legend(loc='upper right', frameon=True, fontsize=8.8)

        fig2.tight_layout(pad=1.8)
        fig2.savefig("validacao_poro_1d.png", dpi=300, bbox_inches='tight')
        plt.close(fig2)
        print("Figura de validação analítica 3D (Frequência) salva em 'validacao_poro_1d.png'!")
    else:
        # Validação direta no domínio de Laplace (espectro em s)
        fig2, axes2 = plt.subplots(1, 2, figsize=(13.6, 5.5))
        axes2[0].plot(x_axis, np.abs(u3_ref_c) * scale_u, 'k-', lw=1.8, label='Analítica Exata (Laplace)')
        axes2[0].plot(x_axis, np.abs(u3_bem) * scale_u, 'rx', ms=6.5, mew=1.5, label='MEC 3D (POROBEM3D)')
        axes2[0].set_xlabel(r'Módulo $|s|$', fontsize=11)
        axes2[0].set_ylabel(r'$|\hat{u}_3(L, s)|\, M_u / (P_0 L)$', fontsize=11)
        axes2[0].set_title(f'Domínio de Laplace — Deslocamento (Erro $L_2$: {100*rel_l2_u3_c:.3f}%)', fontsize=11)
        axes2[0].grid(True, linestyle='--', alpha=0.45)
        axes2[0].legend(loc='best', frameon=True, fontsize=9)

        axes2[1].plot(x_axis, np.abs(qn_ref_c) * scale_q, '-', color='navy', lw=1.8, label='Analítica Exata (Laplace)')
        axes2[1].plot(x_axis, np.abs(qn_bem) * scale_q, 'rx', ms=6.5, mew=1.5, label='MEC 3D (POROBEM3D)')
        axes2[1].set_xlabel(r'Módulo $|s|$', fontsize=11)
        axes2[1].set_ylabel(r'$|\hat{q}_n(L, s)|\, M_u / (P_0 \omega_1 L)$', fontsize=11)
        axes2[1].set_title(f'Domínio de Laplace — Fluxo de Darcy (Erro $L_2$: {100*rel_l2_qn_c:.3f}%)', fontsize=11)
        axes2[1].grid(True, linestyle='--', alpha=0.45)
        axes2[1].legend(loc='best', frameon=True, fontsize=9)

        fig2.tight_layout(pad=1.8)
        fig2.savefig("validacao_poro_1d.png", dpi=300, bbox_inches='tight')
        plt.close(fig2)
        print("Figura de validação analítica 3D (Laplace) salva em 'validacao_poro_1d.png'!")

        # Inversão numérica de Laplace -> Resposta transiente sob carga em degrau de Heaviside H(t)
        # (Benchmark clássico de Schanz & Cheng, 2000: t_3(L, t) = -P0*H(t) => t_hat_3(s) = -P0/s)
        if inp_data.get('laplace_inversion', False) and len(s_bem) >= 4:
            t_grid = np.asarray(inp_data.get('time_grid', np.linspace(0.05, 8.0, 240)), dtype=float)
            half_period = inp_data.get('laplace_half_period', None)
            is_durbin = (
                np.allclose(np.real(s_bem), np.real(s_bem[0]), rtol=1e-6, atol=1e-9)
                and np.max(np.abs(np.imag(s_bem))) > 0.0
            )
            is_stehfest = (
                np.allclose(np.imag(s_bem), 0.0, atol=1e-12)
                and (len(s_bem) % 2 == 0)
                and np.all(np.real(s_bem) > 0.0)
            )

            if is_durbin:
                u3_t_bem = invert_laplace_durbin(s_bem, u3_bem / s_bem, t_grid, half_period=half_period)
                qn_t_bem = invert_laplace_durbin(s_bem, qn_bem / s_bem, t_grid, half_period=half_period, use_lanczos=True)
                u3_t_ref = invert_laplace_durbin(s_bem, u3_ref_c / s_bem, t_grid, half_period=half_period)
                qn_t_ref = invert_laplace_durbin(s_bem, qn_ref_c / s_bem, t_grid, half_period=half_period, use_lanczos=True)

                # Referência analítica de alta resolução (Durbin N = 400)
                t_max = float(np.max(t_grid))
                T_hi = float(half_period) if half_period is not None else 1.2 * t_max
                s_hi = np.real(s_bem[0]) + 1j * np.arange(0, 401) * (np.pi / T_hi)
                ex_hi = analytical_poroelastic_column(s_hi, inp_data, z_eval=z_eval)
                u3_t_hi = invert_laplace_durbin(s_hi, ex_hi['u3_top'] / s_hi, t_grid, half_period=T_hi)
                qn_t_hi = invert_laplace_durbin(s_hi, ex_hi['qn_top'] / s_hi, t_grid, half_period=T_hi, use_lanczos=True)

                err_ut = np.linalg.norm(u3_t_bem - u3_t_ref) / max(np.linalg.norm(u3_t_ref), 1e-30)
                err_qt = np.linalg.norm(qn_t_bem - qn_t_ref) / max(np.linalg.norm(qn_t_ref), 1e-30)
                err_ut_hi = np.linalg.norm(u3_t_bem - u3_t_hi) / max(np.linalg.norm(u3_t_hi), 1e-30)

                msg = (
                    f"Inversão Transiente de Laplace (Durbin, degrau H(t) — Schanz & Cheng, 2000): "
                    f"Erro L2 u_3(t) vs ref(N) = {100*err_ut:.3f}% (vs N=400: {100*err_ut_hi:.3f}%) | "
                    f"q_n(t) vs ref(N) = {100*err_qt:.3f}%"
                )

                n_panels = 3 if has_int_hist else 2
                fig3, axes3 = plt.subplots(1, n_panels, figsize=(6.5 * n_panels, 5.2))

                axes3[0].plot(t_grid, u3_t_hi * scale_u, 'k-', lw=1.8, label='Analítica Exata (Durbin N=400)')
                axes3[0].plot(t_grid, u3_t_bem * scale_u, 'r--', lw=1.8, label=f'MEC 3D + Durbin (N={len(s_bem)-1})')
                axes3[0].axhline(-1.0, color='gray', ls=':', lw=1.0, label='Estático não-drenado ($-P_0 L / M_u$)')
                axes3[0].axhline(-M_u / M_d, color='teal', ls='-.', lw=1.0, label='Estático drenado ($-P_0 L / M_d$)')
                axes3[0].set_xlabel(r'Tempo $t$', fontsize=11)
                axes3[0].set_ylabel(r'Deslocamento $u_3(L, t)\, M_u / (P_0 L)$', fontsize=11)
                axes3[0].set_title(r'(a) Deslocamento no Topo $u_3(L, t)$', fontsize=11)
                axes3[0].grid(True, linestyle='--', alpha=0.45)
                axes3[0].legend(loc='best', frameon=True, fontsize=8.4)

                axes3[1].plot(t_grid, qn_t_hi * scale_q, '-', color='navy', lw=1.8, label='Analítica Exata (Durbin N=400)')
                axes3[1].plot(t_grid, qn_t_bem * scale_q, 'r--', lw=1.8, label=f'MEC 3D + Durbin (N={len(s_bem)-1})')
                axes3[1].axhline(0.0, color='gray', ls=':', lw=1.0)
                axes3[1].set_xlabel(r'Tempo $t$', fontsize=11)
                axes3[1].set_ylabel(r'Fluxo de Darcy $q_n(L, t)\, M_u / (P_0 \omega_1 L)$', fontsize=11)
                axes3[1].set_title(r'(b) Fluxo de Drenagem no Topo $q_n(L, t)$', fontsize=11)
                axes3[1].grid(True, linestyle='--', alpha=0.45)
                axes3[1].legend(loc='best', frameon=True, fontsize=8.4)

                if has_int_hist:
                    p_t_bem = invert_laplace_durbin(s_bem, int_hist['p'] / s_bem, t_grid, half_period=half_period, use_lanczos=True)
                    p_t_ref = invert_laplace_durbin(s_bem, exact_at_bem['p_z'] / s_bem, t_grid, half_period=half_period, use_lanczos=True)
                    p_t_hi = invert_laplace_durbin(s_hi, ex_hi['p_z'] / s_hi, t_grid, half_period=T_hi, use_lanczos=True)
                    err_pt = np.linalg.norm(p_t_bem - p_t_ref) / max(np.linalg.norm(p_t_ref), 1e-30)
                    msg += f" | p(z={z_eval:g}, t) vs ref(N) = {100*err_pt:.3f}%"

                    axes3[2].plot(t_grid, p_t_hi / max(abs(P0), 1e-12), '-', color='silver', lw=1.6, label='Analítica Exata (Durbin N=400)')
                    axes3[2].plot(t_grid, p_t_ref / max(abs(P0), 1e-12), '-', color='darkorange', lw=1.8, label=f'Analítica (Durbin N={len(s_bem)-1})')
                    axes3[2].plot(t_grid, p_t_bem / max(abs(P0), 1e-12), 'k--', lw=1.6, label=f'MEC 3D + Durbin (N={len(s_bem)-1})')
                    axes3[2].axhline(0.0, color='gray', ls=':', lw=1.0)
                    axes3[2].set_xlabel(r'Tempo $t$', fontsize=11)
                    axes3[2].set_ylabel(r'Poropressão normalizada $p(z, t) / P_0$', fontsize=11)
                    axes3[2].set_title(f'(c) Poropressão Interna $p(z={z_eval:g}, t)$', fontsize=11)
                    axes3[2].grid(True, linestyle='--', alpha=0.45)
                    axes3[2].legend(loc='best', frameon=True, fontsize=8.4)

                print(msg)
                fig3.suptitle(
                    'POROBEM3D — Resposta Transiente via Laplace + Durbin (Degrau $H(t)$, cf. Schanz & Cheng, 2000)',
                    fontsize=12.4, y=1.01,
                )
                fig3.tight_layout(pad=1.6)
                fig3.savefig("validacao_laplace_transiente.png", dpi=300, bbox_inches='tight')
                plt.close(fig3)
                print("Figura transiente de Laplace salva em 'validacao_laplace_transiente.png'!")
            elif is_stehfest:
                t_val = float(np.log(2.0) / np.real(s_bem[0]))
                u3_st_bem = invert_laplace_stehfest(u3_bem / s_bem, t_val)
                u3_st_ref = invert_laplace_stehfest(u3_ref_c / s_bem, t_val)
                qn_st_bem = invert_laplace_stehfest(qn_bem / s_bem, t_val)
                qn_st_ref = invert_laplace_stehfest(qn_ref_c / s_bem, t_val)
                err_st_u = abs(u3_st_bem - u3_st_ref) / max(abs(u3_st_ref), 1e-30)
                err_st_q = abs(qn_st_bem - qn_st_ref) / max(abs(qn_st_ref), 1e-30)
                print(
                    f"Inversão Pontual de Laplace (Stehfest N={len(s_bem)}, t={t_val:.4f}): "
                    f"u_3(L,t) BEM={u3_st_bem:.6e} vs Ref={u3_st_ref:.6e} (erro={100*err_st_u:.4f}%) | "
                    f"q_n(L,t) BEM={qn_st_bem:.6e} vs Ref={qn_st_ref:.6e} (erro={100*err_st_q:.4f}%)"
                )


if __name__ == "__main__":
    main()
