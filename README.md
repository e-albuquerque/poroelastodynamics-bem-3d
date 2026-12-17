# POROBEM3D — Poroelastodinâmica Linear 3D Acoplada de Biot nos Domínios da Frequência e de Laplace pelo MEC

Código didático completo e independente em **Fortran Moderno (Fortran 2008 + OpenMP + LAPACK `ZGESV`)** acompanhado de pipeline integrado em Python (**Gmsh + meshio + NumPy + Matplotlib + Graphviz + Jupyter Notebook**) para o ensino e a simulação numérica de problemas tridimensionais de **Poroelastodinâmica Linear Acoplada de Biot** nos domínios da **Frequência** ($e^{+i\omega t}$) e de **Laplace** ($\mathrm{Re}(s) \ge 0$) pelo **Método dos Elementos de Contorno (MEC / BEM)** com elementos superficiais isoparamétricos quadráticos curvos (**`quad9`** e **`tri6`**).

A formulação unifica em um único parâmetro complexo $s \in \mathbb{C}$ a teoria dinâmica de meios porosos saturados de **Biot (1956)**, **Bonnet (1987)**, **Cheng, Badmus & Beskos (1991)**, **Domínguez (1993)**, **Schanz & Antes (1997)**, **Schanz & Cheng (2000)**, **Schanz & Pryl (2004)** e **Cheng (2016)**:
- **Livre de integrais de domínio**, com **4 graus de liberdade complexos por nó** na formulação física $(\mathbf{u}, p; \mathbf{t}, q_n)$: variáveis primárias contínuas $\mathbf{u} = [u_1, u_2, u_3, p]^T$ (deslocamentos do esqueleto sólido e poropressão compressiva positiva) e variáveis secundárias descontínuas por elemento/nó local $\mathbf{t} = [t_1, t_2, t_3, q_n]^T$ (trações totais de Biot e fluxo normal externo de filtração de Darcy, tratando exatamente arestas e quinas 3D);
- **Elementos superficiais quadráticos curvos** (`quad9` biquadráticos Lagrangeanos de 9 nós e `tri6` triangulares de 6 nós, inclusive em malhas mistas conformes);
- **Quadratura adaptativa de alta precisão**: $6 \times 6$ (`quad9`) / $4 \times 4$ (`tri6`) no campo distante, $12 \times 12$ automática na vizinhança quase-singular ($d \le 3 R_{\mathrm{elem}}$) e transformação polar de Lachat–Watson ($8 \times 8$ por subtriângulo com subdivisão radial adaptativa automática para resolver camadas-limite difusivas estreitas da onda lenta $P_2$ de Biot);
- **Regularização diagonal indireta por subtração exata dos núcleos estáticos 3D de Kelvin e Laplace** (aproveitando o cancelamento exato de $\tilde{\kappa}(s)$ na singularidade $\mathcal{O}(1/r^2)$ de $T_{4,4}^{\ast}$), determinando automaticamente $\mathbf{c}(\boldsymbol{\xi})$ em faces suaves, arestas e vértices (e suportando domínios externos ilimitados);
- **Avaliação modal inteiramente livre de cancelamento subtrativo** via funções inteiras $F_0, E_1, F_1, F_2, F_3, F_4$ (expansão de Taylor analítica para $\lvert \zeta_\ell r \rvert < 0{,}5$), garantindo precisão de máquina desde o **limite estático exato ($s = 0$)** até altas frequências e nos **limites desacoplados** ($\alpha = 0, \rho_f = 0, \rho_a = 0$);
- **Recuperação de tensões poroelásticas totais ($\sigma_{ij}$) e efetivas ($\sigma_{ij}^{\prime} = \sigma_{ij} + \alpha p \delta_{ij}$) no contorno (*Traction-Recovery 3D*)**, paralelismo **OpenMP**, equilibração bilateral + **LAPACK `ZGESV`** e **inversão numérica de Laplace** (Durbin / Stehfest) para respostas transientes no tempo.

---

## Sumário

1. [Formulação Matemática Unificada 3D (Frequência e Laplace)](#1-formulação-matemática-unificada-3d-frequência-e-laplace)
2. [Estrutura do Repositório](#2-estrutura-do-repositório)
3. [Arquitetura Modular do Código Fortran (`porobem3d.f90`)](#3-arquitetura-modular-do-código-fortran-porobem3df90)
4. [Pré-requisitos e Configuração do Ambiente](#4-pré-requisitos-e-configuração-do-ambiente)
5. [Como Criar Novos Exemplos 3D (Frequência ou Laplace)](#5-como-criar-novos-exemplos-3d-frequência-ou-laplace)
6. [Como Compilar e Executar o Solver Fortran](#6-como-compilar-e-executar-o-solver-fortran)
7. [Pós-processamento, Validação Analítica e Verificações Numéricas](#7-pós-processamento-validação-analítica-e-verificações-numéricas)
8. [Uso Interativo pelo Jupyter Notebook (`RunCodes.ipynb`)](#8-uso-interativo-pelo-jupyter-notebook-runcodesipynb)
9. [Referências Bibliográficas](#9-referências-bibliográficas)

---

## 1. Formulação Matemática Unificada 3D (Frequência e Laplace)

### 1.1 Parâmetro Complexo Unificado $s \in \mathbb{C}$

Considere um meio poroso elástico linear, isotrópico, homogêneo e completamente saturado ocupando $\Omega \subset \mathbb{R}^3$ de contorno fechado $\Gamma$ com normal unitária externa $\mathbf{n}$. Adota-se a convenção clássica da poroelasticidade: **tensões totais de tração positivas ($\sigma_{ij} > 0$)**, **poropressão compressiva positiva ($p > 0$)** e **fluxo normal externo de Darcy positivo saindo do sólido ($q_n = \mathbf{q}\cdot\mathbf{n}$)**.

Ambos os domínios espectrais são unificados por um único parâmetro complexo $s \in \mathbb{C}$ ($\mathrm{Re}(s) \ge 0$):
- **Modo Frequência (`domain_type = 'frequency'`):** regime harmônico $e^{+i\omega t}$, com $s = +i\omega$ ($\partial_t \to +i\omega$, $\partial_{tt} \to -\omega^2$);
- **Modo Laplace (`domain_type = 'laplace'`):** transformada $\mathcal{L}\{f(t)\} = \int_0^\infty f(t)e^{-st}\,\mathrm{d}t$ com condições iniciais homogêneas nulas, $s = \sigma + i\omega$ ($\partial_t \to s$, $\partial_{tt} \to s^2$).

### 1.2 Constantes Físicas de Biot e Parâmetros Dinâmicos Dependentes de $s$

A partir das **9 propriedades físicas isotrópicas de entrada** ($G$, $\nu$, $\rho_s$, $\rho_f$, $\rho_a$, $\phi$, $b$, $Q$, $R$), obtêm-se as constantes estáticas derivadas:

$$
\lambda = \frac{2G\nu}{1 - 2\nu}, \qquad M_d = \lambda + 2G = \frac{2G(1 - \nu)}{1 - 2\nu}, \qquad E = 2G(1 + \nu)
$$

$$
\rho_{11} = (1 - \phi)\rho_s + \rho_a, \qquad \rho_{12} = -\rho_a, \qquad \rho_{22} = \phi\rho_f + \rho_a, \qquad \rho = (1 - \phi)\rho_s + \phi\rho_f
$$

$$
\alpha = \phi\left(1 + \frac{Q}{R}\right), \qquad M = \frac{R}{\phi^2}, \qquad \kappa = \frac{\phi^2}{b}, \qquad \beta_p = \frac{\alpha}{M_d}
$$

$$
M_u = M_d + \alpha^2 M, \qquad \nu_u = \frac{M_u - 2G}{2(M_u - G)}, \qquad c_{f,0} = \kappa M = \frac{R}{b}, \qquad \varepsilon_{P,0} = \frac{\alpha^2 M}{M_d}
$$

e os **parâmetros dinâmicos de Darcy–Biot** (todos analíticos e finitos em $s = 0$):

$$
\tilde{\kappa}(s) = \frac{\phi^2}{b + s\rho_{22}}, \qquad \beta_{\mathrm{dyn}}(s) = s\rho_f \tilde{\kappa}(s) = \frac{s\rho_f \phi^2}{b + s\rho_{22}}
$$

$$
\tilde{\rho}(s) = \rho - \rho_f\beta_{\mathrm{dyn}}(s) = \frac{b\rho + s\left(\rho_{11}\rho_{22} - \rho_{12}^2\right)}{b + s\rho_{22}}, \qquad \tilde{\alpha}(s) = \alpha - \beta_{\mathrm{dyn}}(s)
$$

### 1.3 Equações Governantes Acopladas em $(\mathbf{u}, p)$ e Condições de Contorno

Na ausência de forças de corpo e fontes internas de fluido, as equações acopladas de Biot em $\Omega \subset \mathbb{R}^3$ ($i, j, k \in \{1, 2, 3\}$) escrevem-se:

$$
G u_{i,jj} + (\lambda + G) u_{j,ji} - \tilde{\rho}(s) s^2 u_i - \tilde{\alpha}(s) p_{,i} = 0
$$

$$
\tilde{\kappa}(s) p_{,jj} - \frac{s}{M} p - s\tilde{\alpha}(s) u_{k,k} = 0
$$

com as relações constitutivas no contorno $\Gamma$:
- **Tensor de tensões totais e efetivas de Biot:** $\sigma_{ij} = \lambda u_{k,k}\delta_{ij} + G(u_{i,j} + u_{j,i}) - \alpha p \delta_{ij}$ e $\sigma_{ij}^{\prime} = \sigma_{ij} + \alpha p \delta_{ij}$;
- **Tração total:** $t_i = \sigma_{ij} n_j$;
- **Fluxo normal externo de filtração de Darcy** ($\mathbf{q} = \phi s (\mathbf{U} - \mathbf{u})$):

$$
q_n = \mathbf{q}\cdot\mathbf{n} = -\tilde{\kappa}(s)\frac{\partial p}{\partial n} - s\beta_{\mathrm{dyn}}(s) u_k n_k
$$

No limite $s \to 0$, tem-se $\tilde{\kappa}(0) = \kappa$, $\beta_{\mathrm{dyn}}(0) = 0$, $\tilde{\rho}(0) = \rho$ e $\tilde{\alpha}(0) = \alpha$, recuperando suavemente a poroelastoestática estacionária 3D (isomorfa à termoelastoestática de Duhamel–Neumann com $p \leftrightarrow \theta$, $\alpha \leftrightarrow \gamma_t$, $\kappa \leftrightarrow k_t$).

### 1.4 Dispersão das Três Ondas de Biot ($\zeta_1, \zeta_2, \zeta_3$)

Cada modo esférico 3D expressa-se por $g_\ell(r) = \dfrac{e^{-\zeta_\ell r}}{4\pi r}$, impondo a condição de radiação de Sommerfeld $\mathrm{Re}(\zeta_\ell) > 0$ (ou $\mathrm{Re}(\zeta_\ell) = 0$ e $\mathrm{Im}(\zeta_\ell) \ge 0$, com número de onda equivalente $k_\ell = -i\zeta_\ell$):
- **Onda cisalhante $S$ ($\ell = 3$):** $\zeta_3^2 = \dfrac{\tilde{\rho}(s) s^2}{G}$;
- **Ondas dilatacionais acopladas lenta/difusiva $P_2$ ($\ell = 1$) e rápida $P_1$ ($\ell = 2$):** raízes da biquadrada

$$
\left(M_d \zeta^2 - \tilde{\rho}(s) s^2\right)\left(\tilde{\kappa}(s)\zeta^2 - \frac{s}{M}\right) - s\tilde{\alpha}(s)^2 \zeta^2 = 0
$$

resolvida continuamente com $d_0 = \zeta_{\mathrm{diff}}^2 + \gamma_{\mathrm{cpl}} - \zeta_{\mathrm{mech}}^2$, escolha de ramo $\mathrm{Re}(\overline{d_0}\cdot\Delta) \ge 0$ e fórmula de Vieta na menor raiz para eliminar todo cancelamento subtrativo desde $s = 0$ até altas frequências e limites desacoplados ($\tilde{\alpha} = 0$).

### 1.5 Equação Integral de Contorno 3D ($4 \times 4$), Solução Fundamental e Regularização

Pelo Teorema da Reciprocidade de Betti (em que os termos de fronteira inerciais de acoplamento se reorganizam exatamente na forma adjunta), obtém-se a Equação Integral de Contorno livre de integrais de domínio para $\mathbf{u} = [u_1, u_2, u_3, p]^T$ e $\mathbf{t} = [t_1, t_2, t_3, q_n]^T$:

$$
\mathbf{c}(\boldsymbol{\xi})\mathbf{u}(\boldsymbol{\xi}) + \int_{\Gamma} \mathbf{T}^{\ast}(\boldsymbol{\xi}, \mathbf{x}; s)\mathbf{u}(\mathbf{x})\,\mathrm{d}\Gamma(\mathbf{x}) = \int_{\Gamma} \mathbf{U}^{\ast}(\boldsymbol{\xi}, \mathbf{x}; s)\mathbf{t}(\mathbf{x})\,\mathrm{d}\Gamma(\mathbf{x})
$$

Para $\mathbf{r} = \mathbf{x} - \boldsymbol{\xi}$, $r = \lVert\mathbf{r}\rVert$, $r_{,i} = r_i / r$ e $r_n = r_{,m} n_m$:
- **Núcleos primários $\mathbf{U}^{\ast}(\boldsymbol{\xi}, \mathbf{x}; s)$ ($j, i \in \{1, 2, 3\}$):**

$$
U_{ji}^{\ast} = \frac{\delta_{ji}}{G} g_3(r) - \sum_{\ell=1}^{3} \tilde{A}_\ell \, g_{\ell,ji}(r), \qquad U_{j4}^{\ast} = -\frac{\tilde{\alpha}(s)}{M_d \tilde{\kappa}(s) (\zeta_2^2 - \zeta_1^2)}\left(g_{1,j}(r) - g_{2,j}(r)\right)
$$

$$
U_{4i}^{\ast} = -s \, U_{i4}^{\ast}, \qquad U_{44}^{\ast} = -\sum_{\ell=1}^{2} \tilde{C}_\ell \, g_\ell(r)
$$

com $\tilde{A}_3 = 1/(\tilde{\rho} s^2)$, $\tilde{A}_1 + \tilde{A}_2 + \tilde{A}_3 \equiv 0$, $\hat{A}_1 + \hat{A}_2 = \tilde{A}_1\zeta_1^2 + \tilde{A}_2\zeta_2^2 = -1/M_d$ e $\tilde{C}_1 + \tilde{C}_2 = 1/\tilde{\kappa}(s)$.
- **Núcleos secundários adjuntos $\mathbf{T}^{\ast}(\boldsymbol{\xi}, \mathbf{x}; s)$ ($j \in \{1..4\},\; i \in \{1..3\}$):**

$$
T_{ji}^{\ast} = \left[\lambda U_{jm,m}^{\ast}\delta_{ik} + G\left(U_{ji,k}^{\ast} + U_{jk,i}^{\ast}\right)\right] n_k - s\alpha \, U_{j4}^{\ast} n_i
$$

$$
T_{j4}^{\ast} = -\tilde{\kappa}(s)\frac{\partial U_{j4}^{\ast}}{\partial n} - \beta_{\mathrm{dyn}}(s) U_{jk}^{\ast} n_k
$$

Note que $T_{ji}^{\ast}$ emprega o coeficiente **estático** $\alpha$ (não $\tilde{\alpha}(s)$), enquanto $T_{j4}^{\ast}$ inclui o termo **inercial dinâmico de Darcy** $-\beta_{\mathrm{dyn}}(s) U_{jk}^{\ast} n_k$ (também presente em $\Delta T_{4,4}^{\ast} = T_{4,4}^{\ast} - T_{4,4}^{\mathrm{Laplace},\ast}$).

- **Regularização singular e séries livres de cancelamento:**
  - Todos os 16 termos de $\mathbf{U}^{\ast}$ e os blocos acoplados $T_{1:3,4}^{\ast}$ e $T_{4,1:3}^{\ast}$ são no máximo $\mathcal{O}(1/r)$ e integram-se diretamente via subtriângulos polares de Lachat–Watson ($8 \times 8$, com subpainéis radiais adaptativos quando $\max_\ell \lvert\zeta_\ell\rvert L_{\mathrm{sub}} > 4$);
  - Nos blocos fortemente singulares $T_{1:3,1:3}^{\ast}$ e $T_{4,4}^{\ast}$ ($\mathcal{O}(1/r^2)$), o termo singular dominante coincide exatamente com Kelvin 3D e Laplace 3D ($T_{4,4}^{\mathrm{Laplace},\ast} = -\dfrac{r_n}{4\pi r^2}$), permitindo a determinação exata de $\mathbf{H}_{ii}$ e $\mathbf{c}(\boldsymbol{\xi}_i)$ por subtração estática de Kelvin + Laplace (com correção $+\mathbf{I}$ para domínios externos);
  - As funções inteiras $F_0, E_1, F_1, F_2, F_3, F_4$ e a recorrência $D_m = (\zeta_2^m - \zeta_1^m)/(\zeta_2^2 - \zeta_1^2)$ são avaliadas por série de Taylor analítica para $\lvert \zeta_\ell r \rvert < 0{,}5$, garantindo precisão de máquina desde $s = 0$ até altas frequências.

---

## 2. Estrutura do Repositório

| Arquivo | Função no Projeto |
| :--- | :--- |
| `porobem3d.f90` | Solver didático do MEC 3D poroelastodinâmico acoplado de Biot (Frequência e Laplace) em Fortran 2008 + OpenMP + LAPACK. |
| `Makefile` | Automação multiplataforma (`all`, `run`, `debug`, `serial`, `clean`, `info`) para Windows/MinGW, Linux, macOS e Colab. |
| `cubo.geo` | Geometria padrão do cubo poroelástico saturado $[0, L]^3$ com 6 `Physical Surface`s e malha quadrática `quad9`. |
| `esfera.geo` | Geometria 3D curva opcional (oitante de esfera porosa espessa vazada, malha mista `quad9` + `tri6`) para verificação estática $s = 0$. |
| `input_data.py` | **Arquivo central de entrada** (modo `'frequency'` ou `'laplace'`, 9 constantes de Biot do arenito de Berea, CCs 3D complexas, espectro e pontos internos). |
| `gen_mesh.py` | Gera a malha superficial quadrática 3D (`.msh`) via API Python do Gmsh (`gmsh.model.mesh.generate(2)`). |
| `preproc.py` | Lê `.msh`, converte `quad9`/`tri6`, verifica malha fechada 2-manifold, orienta normais externas (BFS + volume/ângulo sólido), salva `malha_cc.png` (indicando drenagem/impermeabilidade) e grava `poro3d.dat`. |
| `posproc.py` | Lê `disptra_bound.dat` (e histórico interno de `saidaPoro3D.dat`), salva `disptra_bound.png`, valida contra a solução analítica exata unificada em $s$ (`validacao_poro_1d.png`, reproduzindo Domínguez Fig. 9.4) e executa inversão transiente de Laplace (Durbin / Stehfest, Schanz & Cheng 2000) em `validacao_laplace_transiente.png`. |
| `flowchart.py` | Gera o fluxograma didático da arquitetura do solver (`diagrama_graphviz.png`). |
| `RunCodes.ipynb` | Caderno Jupyter interativo executando todo o pipeline 3D de ponta a ponta. |
| `requirements.txt` | Dependências Python (`numpy`, `matplotlib`, `meshio`, `gmsh`, `graphviz`, `ipykernel`, `nbclient`, `nbformat`). |

---

## 3. Arquitetura Modular do Código Fortran (`porobem3d.f90`)

O código `porobem3d.f90` está organizado em **6 módulos Fortran 2008 independentes** seguidos pelo programa principal:

1. **`poro_kinds_mod`**: Precisão dupla (`dp = real64`), constantes matemáticas e tabelas de quadratura de 17 dígitos (`GAUSS_QUAD_PTS/WTS(6)`, `GAUSS_TRI_RR/SS/WTS_I/J(4)`, `GAUSS_POLAR_PTS/WTS(8)`, `GAUSS_NEAR_PTS/WTS(12)`).
2. **`poro_types_mod`**:
   - `poro_material_t`: 9 constantes físicas de Biot (`ge, nu, rhos, rhof, rhoad, phi, sb, bq, br`) e derivados (`young, xlame, p_mod, ro11, ro12, ro22, rho_tot, alpha_b, m_biot, kappa, beta_p, p_mod_u, nu_u, cf0, eps_p0, c3..c6`);
   - `poro_wave_t`: parâmetro complexo `s_param`, parâmetros dinâmicos (`kappa_dyn, beta_dyn, rho_dyn, alpha_dyn, eps_p_dyn`), expoentes `zeta_wave(3)`, números de onda `k_wave(3)` e coeficientes modais `al, a_hat, bl, cl`;
   - `elem_gauss_data_t`: geometria pré-calculada nos pontos de Gauss regulares (`xg`, `normal`, `weight_jac`, `shape_fn`, `centroid`, `radius_sq`);
   - `poro_problem_t`: malha 3D, conectividade `conec(9, ne)`, CCs complexas `bc(4, 9, ne)`, códigos `kode(4, ne)`, adjacência dinâmica `node_elem_count`/`node_elements` e `free_problem`.
3. **`poro_geometry_mod`**: `eval_shape_functions`, `surface_point_and_normal`, `axes_cos_lagrange` e `precompute_elements_gauss` (paralelizado com OpenMP, executado uma única vez fora do laço espectral).
4. **`poro_solver_mod`**: `solve_complex_system` (equilibração bilateral linha/coluna + LAPACK `ZGESV`) e `solve_complex_system_static_safe` (restrição ortogonal automática de modos de corpo rígido 3D e eventual modo hidrostático constante de poropressão quando $s = 0$).
5. **`poro_bem_mod`**: `init_material_constants`, `enforce_radiation_branch`, `compute_wave_parameters`, `eval_mode_functions`, `fundamental_solution_3d`, `integrate_off_diagonal_element` ($6\times 6$ / $4\times 4$ + $12\times 12$ quase-singular), `integrate_polar_subtriangle` ($8\times 8$ Lachat–Watson com subpainéis radiais adaptativos), `integrate_singular_element`, `assemble_gh_matrices` (OpenMP), `apply_boundary_conditions` (escalonamento físico por $G$ e $\kappa$), `compute_boundary_stresses_complex` (*Traction-Recovery 3D* para tensões totais e efetivas) e `recover_boundary_and_internal`.
6. **`poro_io_mod`**: `read_and_echo_input`, `echo_derived_constants`, `write_frequency_output` (com verificação integral de balanço de forças, momentos e fluxo de Darcy), `write_boundary_history_header`, `write_boundary_history_row` e `write_snapshot_tables` (`bound_results_3d.dat`, `stresses_3d.dat`, `internal_points_3d.dat`).
7. **`program porobem3d`**: Orquestra leitura, pré-cálculo de Gauss, varredura sobre $s_m$ ($m = 1 \dots \mathrm{NFR}$), exportação de resultados e liberação limpa de memória.

---

## 4. Pré-requisitos e Configuração do Ambiente

### 4.1 Compilador Fortran e Ferramentas Nativas
- **`gfortran`** (Fortran 2008 + OpenMP), **`LAPACK`/`BLAS`**, **`GNU Make`** (`mingw32-make` no Windows / `make` no Linux e macOS) e **`Graphviz`** (`dot`, opcional para `flowchart.py`).

**Windows (MSYS2 UCRT64):**
```bash
pacman -S mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-lapack mingw-w64-ucrt-x86_64-make mingw-w64-ucrt-x86_64-graphviz
```

**Ubuntu / Debian / Google Colab:**
```bash
sudo apt-get update && sudo apt-get install -y gfortran liblapack-dev libblas-dev make graphviz
```

### 4.2 Ambiente Virtual Python (`.venv`)
```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1     # Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
```

---

## 5. Como Criar Novos Exemplos 3D (Frequência ou Laplace)

Para simular um novo problema poroelástico 3D, basta editar **dois arquivos**:
1. `<geometria>.geo`: defina o sólido/casca no Gmsh, nomeie todas as faces de contorno como `Physical Surface("<nome>")` e mantenha `Mesh.ElementOrder = 2; Mesh.SecondOrderLinear = 0;` (use `Recombine Surface` para `quad9` ou omita-o para `tri6`);
2. `input_data.py`: configure `file_name`, `domain_type` (`'frequency'` ou `'laplace'`), as 9 constantes físicas de Biot, `bound_cond` (com `type_x/y/z/p` e amplitudes complexas `value_x/y/z/p: [Re, Im]`), `target_surface`, `int_points` e `frequencies` ou `laplace_s`.

| Grau de Liberdade | Chave do Tipo | Código `0` (Primária Prescrita) | Código `1` (Secundária Prescrita) | Valor Complexo |
| :--- | :--- | :--- | :--- | :--- |
| **Mecânico $x_1, x_2, x_3$** | `'type_x'`, `'type_y'`, `'type_z'` | Deslocamento sólido $u_i$ | Tração total $t_i = \sigma_{ij} n_j$ | `'value_x/y/z': [Re, Im]` |
| **Hidráulico (Fluido)** | `'type_p'` | Poropressão $p$ ($p = 0$: drenado) | Fluxo normal de Darcy $q_n$ ($q_n = 0$: impermeável) | `'value_p': [Re, Im]` |

### Alternando para o Domínio de Laplace e Resposta Transiente (Schanz & Cheng, 2000)

Em `input_data.py`, basta alterar:
```python
domain_type = 'laplace'
```
Por padrão, `input_data.py` gera 25 nós complexos de **Durbin** (`durbin_laplace_nodes(t_max=10.0, n_modes=24, alpha_t_max=4.5)`) e ativa `laplace_inversion = True`. Ao executar `preproc.py` $\to$ `porobem3d` $\to$ `posproc.py`, o pós-processador valida o espectro no domínio $s$ (`validacao_poro_1d.png`) e reconstrói automaticamente a resposta transiente sob carga em degrau de Heaviside $t_3(L, t) = -P_0 H(t)$ ($\hat{t}_3(s) = -P_0 / s$) em `validacao_laplace_transiente.png` — exibindo $u_3(L, t)$, $q_n(L, t)$ e a poropressão interna $p(L/2, t)$ (também há suporte nativo ao algoritmo de **Stehfest** via `stehfest_nodes` e `invert_laplace_stehfest`).

---

## 6. Como Compilar e Executar o Solver Fortran

**Windows (PowerShell — mantendo o Python do sistema antes do MSYS2 no `PATH`):**
```powershell
$env:PATH = $env:PATH + ";C:\msys64\ucrt64\bin"
python flowchart.py
python gen_mesh.py
python preproc.py
mingw32-make info          # Exibe sistema, compilador e flags
mingw32-make               # Compila porobem3d.exe (-O3 -fopenmp -Wall -Wextra -std=f2008)
mingw32-make run           # Executa porobem3d.exe (poro3d.dat -> saidaPoro3D.dat + disptra_bound.dat)
python posproc.py
```

**Alvos adicionais do `Makefile`:**
```powershell
mingw32-make debug         # Compila com -g -O0 -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow
mingw32-make serial        # Compila sem OpenMP (execucao sequencial)
mingw32-make run THREADS=4 # Controla explicitamente o numero de threads OpenMP
mingw32-make clean         # Remove executavel e artefatos .o / .mod
```

**Linux / macOS / Google Colab:** substitua `mingw32-make` por `make`.

---

## 7. Pós-processamento, Validação Analítica e Verificações Numéricas

### 7.1 Solução Analítica Exata Unificada 1D/3D (Coluna Poroelástica Confinada de Biot)

Para a coluna saturada confinada $[0, L]^3$ ($u_3(0) = 0$, $q_n(0) = 0$, faces laterais lisas e impermeáveis, $t_3(L) = -P_0$, $p(L) = 0$), a solução exata no parâmetro complexo unificado $s \in \mathbb{C}$ ($\mathrm{Re}(s) \ge 0$) escreve-se de forma livre de overflow como:

$$
\eta_\ell = \frac{M_d \zeta_\ell^2 - \tilde{\rho}(s) s^2}{\tilde{\alpha}(s)\zeta_\ell}, \qquad X_1 = \frac{+\eta_2 P_0}{M_d(\eta_1\zeta_2 - \eta_2\zeta_1)}, \qquad X_2 = \frac{-\eta_1 P_0}{M_d(\eta_1\zeta_2 - \eta_2\zeta_1)}
$$

$$
u_3(L; s) = \frac{P_0}{M_d(\eta_1\zeta_2 - \eta_2\zeta_1)}\left[\eta_2\tanh(\zeta_1 L) - \eta_1\tanh(\zeta_2 L)\right]
$$

$$
q_n(L; s) = -\tilde{\kappa}(s)\left[\eta_1\zeta_1 X_1 \tanh(\zeta_1 L) + \eta_2\zeta_2 X_2 \tanh(\zeta_2 L)\right] - s\beta_{\mathrm{dyn}}(s) u_3(L; s)
$$

*(Em `posproc.py`, a implementação adota a normalização equivalente $(\mu_1 = 1/\eta_1, \eta_2)$ para evitar divisão por zero também nos limites desacoplados $\tilde{\alpha} = 0$ e suportar $p(L) \neq 0$ e pontos internos $z \in (0, L)$.)*

### 7.2 Resultados de Validação Verificados

| Teste de Verificação | Configuração | Erro Relativo $L_2$ Obtido |
| :--- | :--- | :--- |
| **Benchmark acoplado — Frequência (`quad9`, cubo $[0, 3]^3$)** | 218 nós, 54 `quad9`, 51 freq. em $[0, 4\omega_1]$ (arenito de Berea, Domínguez Fig. 9.4) | $\lvert u_3(L)\rvert = 0{,}44\%$ ($0{,}78\%$ compl.), $u_3(1{,}5) = 0{,}73\%$, $p(1{,}5) = 1{,}39\%$, $\lvert q_n(L)\rvert = 3{,}27\%$* |
| **Benchmark acoplado — Frequência (`quad9`, coluna esbelta $1\times 1\times 3$)** | 226 nós, 56 `quad9`, 51 freq. em $[0, 4\omega_1]$ (modos laterais 3D $> 5{,}6\,\omega_1$) | $\lvert u_3(L)\rvert = 0{,}049\%$ ($0{,}13\%$ compl.), $\lvert q_n(L)\rvert = 1{,}44\%$, $u_3(1{,}5) = 0{,}13\%$, $p(1{,}5) = 0{,}29\%$ |
| **Benchmark acoplado — Frequência (`tri6`, cubo $[0, 3]^3$)** | 218 nós, 108 `tri6`, 14 freq. em $[0, 3{,}55\omega_1]$ | $u_3(L) = 0{,}31\%$, $q_n(L) = 0{,}79\%$, $u_3(1{,}5) = 0{,}33\%$, $p(1{,}5) = 0{,}62\%$ |
| **Benchmark acoplado — Laplace (`quad9`, Durbin $N=24$)** | 25 nós complexos $s_k = \sigma + i k\pi / T$, $t_{\max} = 10$ (Schanz & Cheng, 2000) | Domínio $s$: $u_3 = 0{,}30\%$, $q_n = 1{,}02\%$, $p(1{,}5) = 0{,}35\%$; Transiente $H(t)$: $u_3(t) = 0{,}11\%$, $q_n(t) = 0{,}56\%$, $p(1{,}5, t) = 0{,}05\%$ |
| **Benchmark acoplado — Laplace (`tri6`, Durbin $N=24$)** | 108 `tri6`, 25 nós complexos | Domínio $s$: $u_3 = 0{,}30\%$, $q_n = 1{,}05\%$; Transiente $H(t)$: $u_3(t) = 0{,}11\%$, $q_n(t) = 0{,}55\%$, $p(1{,}5, t) = 0{,}05\%$ |
| **Benchmark acoplado — Laplace (`quad9`, Stehfest $N=8$)** | 8 nós reais $s_k = k\ln(2)/t$ em $t = 2{,}0$ | Domínio $s$: $u_3 = 0{,}050\%$, $q_n = 0{,}258\%$; Transiente $t=2$: $u_3 = 0{,}036\%$, $q_n = 0{,}769\%$, $p(1{,}5) = 0{,}018\%$ |
| **Limite estático ($s = 0$) — Esfera porosa vazada curva** | Malha mista `quad9` + `tri6` (`esfera.geo`, 198 nós), Lamé–Biot 3D | $\max\lvert\mathrm{Im}\rvert = 0$; contorno $u_r = 0{,}13\%$, $p = 0{,}08\%$, $q_r = 0{,}08\%$, $\sigma_{\vartheta\vartheta} = 1{,}07\%$, $\sigma'_{\vartheta\vartheta} = 0{,}84\%$; internos $u_r = 0{,}07\%$, $p = 0{,}08\%$; analogia exata vs `THERMOSTATIC3D`: $5{,}5\times 10^{-11}\text{–}1{,}7\times 10^{-10}$ |
| **Limites desacoplados ($Q=-R$, $\rho_f=0$, $\rho_a=0$)** | Elastodinâmica 3D pura e difusão/Helmholtz hidráulica pura | Elastodinâmica: $u_3 = 0{,}032\%$, $\max\lvert q_n\rvert = \max\lvert p\rvert = 0$; Hidráulica: $q_n = 0{,}040\%$, $p = 0{,}036\%$, $\max\lvert u_3\rvert = 0$ |

*\*Nota física sobre o cubo $[0, 3]^3$ em frequência pura:* como o arenito de Berea possui dissipação volumétrica muito pequena nas frequências $\omega \sim \omega_1$, a geometria cúbica $1:1:1$ apresenta autofrequências contínuas 3D simétricas de Rayleigh–Lamb em $\omega/\omega_1 \in \{1{,}889,\; 3{,}202,\; 3{,}808\}$. Na malha uniforme de 51 pontos, os pontos $\omega/\omega_1 = 1{,}92$, $3{,}20$ e $3{,}84$ caem sobre essas ressonâncias 3D do cubo (elevando pontualmente o erro de $q_n$, enquanto fora delas o erro é $< 0{,}5\%$); na coluna esbelta $1 \times 1 \times 3$ (onde os modos laterais 3D sobem acima de $5{,}6\,\omega_1$) ou no domínio de Laplace ($\mathrm{Re}(s) > 0$), o erro de $q_n$ permanece em $0{,}5\text{–}1{,}4\%$ em todo o espectro.

### 7.3 Arquivos de Saída Gerados
- **`disptra_bound.dat`**: tabela de 18 colunas no nó monitorado (`Re(s)`, `Im(s)` e pares `Re`/`Im` de $u_1, u_2, u_3, t_1, t_2, t_3, p, q_n$);
- **`saidaPoro3D.dat`**: relatório completo com constantes derivadas de Biot, verificação integral de balanço de forças/momentos/fluxo de Darcy, campos de contorno e pontos internos para cada $s_m$;
- **`bound_results_3d.dat`**, **`stresses_3d.dat`** (tensões poroelásticas totais e efetivas via *Traction-Recovery 3D*) e **`internal_points_3d.dat`**: tabelas completas do último ponto espectral analisado;
- **`diagrama_graphviz.png`**, **`malha_cc.png`**, **`disptra_bound.png`**, **`validacao_poro_1d.png`** (e **`validacao_laplace_transiente.png`** no modo Laplace).

---

## 8. Uso Interativo pelo Jupyter Notebook (`RunCodes.ipynb`)

Abra `RunCodes.ipynb` no VS Code ou Jupyter Lab selecionando o ambiente Python com os pacotes de `requirements.txt`:
1. Execute a célula de configuração do ambiente;
2. Edite as células `%%writefile cubo.geo` e `%%writefile input_data.py` para definir novos exemplos (em modo `'frequency'` ou `'laplace'`);
3. Execute as células seguintes para gerar `diagrama_graphviz.png`, a malha 3D `malha_cc.png`, compilar/executar `porobem3d` e visualizar `disptra_bound.png` e `validacao_poro_1d.png` (além de `validacao_laplace_transiente.png` quando em modo Laplace).

---

## 9. Referências Bibliográficas

1. **Biot, M. A.** (1956). Theory of Propagation of Elastic Waves in a Fluid-Saturated Porous Solid. I. Low-Frequency Range & II. Higher Frequency Range. *Journal of the Acoustical Society of America*, 28(2), 168–191.
2. **Bonnet, G.** (1987). Basic Singular Solutions for a Poroelastic Medium in the Dynamic Range. *Journal of the Acoustical Society of America*, 82(5), 1758–1762.
3. **Cheng, A. H.-D., Badmus, T., & Beskos, D. E.** (1991). Integral Equation for Dynamic Poroelasticity in Frequency Domain with BEM Solution. *Journal of Engineering Mechanics (ASCE)*, 117(5), 1136–1157.
4. **Domínguez, J.** (1993). *Boundary Elements in Dynamics*. Computational Mechanics Publications / Elsevier Applied Science, Chapters 3, 5 & 9 (Section 9.8, Figure 9.4).
5. **Schanz, M., & Antes, H.** (1997). Application of 'Operational Quadrature Methods' in Time Domain Boundary Element Methods. *Meccanica*, 32, 179–186.
6. **Schanz, M., & Cheng, A. H.-D.** (2000). Transient Wave Propagation in a One-Dimensional Poroelastic Column. *Acta Mechanica*, 145, 1–18.
7. **Schanz, M., & Pryl, D.** (2004). Dynamic Fundamental Solutions for Compressible and Incompressible Modeled Poroelastic Continua. *International Journal of Solids and Structures*, 41(15), 4047–4073.
8. **Cheng, A. H.-D.** (2016). *Poroelasticity*. Springer, Theory and Applications of Transport in Porous Media, Vol. 27.
9. **Gao, X.-W., & Davies, T. G.** (2002). *Boundary Element Programming in Mechanics*. Cambridge University Press.
10. **Durbin, F.** (1974). Numerical Inversion of Laplace Transforms: An Efficient Improvement to Dubner and Abate's Method. *The Computer Journal*, 17(4), 371–376.
11. **Stehfest, H.** (1970). Algorithm 368: Numerical Inversion of Laplace Transforms. *Communications of the ACM*, 13(1), 47–49.
