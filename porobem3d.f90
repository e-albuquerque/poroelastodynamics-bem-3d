!===============================================================================
! PROGRAMA: POROBEM3D (Fortran Moderno 2008 + OpenMP + LAPACK ZGESV)
!
! Descricao:
!   Metodo dos Elementos de Contorno (MEC / BEM) tridimensional com elementos
!   superficiais isoparametricos quadraticos curvos (quad9 e tri6) para
!   problemas de Poroelastodinamica Linear 3D Acoplada de Biot unificados nos
!   dominios da Frequencia (regime harmonico exp(+i*omega*t), s = +i*omega) e
!   de Laplace (condicoes iniciais homogeneas nulas, s = sigma + i*omega com
!   Re(s) >= 0).
!
! Referencias teoricas:
!   - M. A. Biot (1956), "Theory of Propagation of Elastic Waves in a
!     Fluid-Saturated Porous Solid", J. Acoust. Soc. Am., 28(2), 168-191.
!   - G. Bonnet (1987), "Basic Singular Solutions for a Poroelastic Medium in
!     the Dynamic Range", J. Acoust. Soc. Am., 82(5), 1758-1762.
!   - A. H.-D. Cheng, T. Badmus & D. E. Beskos (1991), "Integral Equation for
!     Dynamic Poroelasticity in Frequency Domain with BEM Solution", J. Eng.
!     Mech. ASCE, 117(5), 1136-1157.
!   - J. Dominguez (1993), "Boundary Elements in Dynamics", Cap. 3, 5 e 9.
!   - M. Schanz & H. Antes (1997), "Application of 'Operational Quadrature
!     Methods' in Time Domain Boundary Element Methods", Meccanica, 32, 179-186.
!   - M. Schanz & A. H.-D. Cheng (2000), "Transient Wave Propagation in a
!     One-Dimensional Poroelastic Column", Acta Mechanica, 145, 1-18.
!   - M. Schanz & D. Pryl (2004), "Dynamic Fundamental Solutions for
!     Compressible and Incompressible Modeled Poroelastic Continua", Int. J.
!     Solids Struct., 41, 4047-4073.
!   - A. H.-D. Cheng (2016), "Poroelasticity", Springer.
!   - X.-W. Gao & T. G. Davies (2002), "Boundary Element Programming in
!     Mechanics", Cambridge University Press (Traction-Recovery 3D).
!
! Equacoes governantes acopladas de Biot em (u, p) no parametro complexo
! unificado s in C (Re(s) >= 0; i, j, k = 1, 2, 3):
!   1) Equilibrio dinamico da mistura poroelastica:
!        G * u_{i,jj} + (lambda + G) * u_{j,ji} - rho_tilde(s) * s^2 * u_i
!            - alpha_tilde(s) * p_{,i} = 0
!   2) Conservacao dinamica de massa do fluido (Darcy-Biot):
!        kappa_tilde(s) * p_{,jj} - (s / M) * p - s * alpha_tilde(s) * u_{k,k} = 0
!   com:
!        sigma_{ij}  = lambda * u_{k,k} * delta_{ij}
!                    + G * (u_{i,j} + u_{j,i}) - alpha * p * delta_{ij}
!        sigma'_{ij} = sigma_{ij} + alpha * p * delta_{ij}  (tensoes efetivas)
!        t_i = sigma_{ij} * n_j
!        q_n = q . n = -kappa_tilde(s) * dp/dn - s * beta_dyn(s) * (u_k * n_k)
!
! Formulacao do MEC 3D Acoplado (4 graus de liberdade complexos por no):
!   - Variaveis primarias nodais continuas : u = [ u_1, u_2, u_3, p   ]^T
!   - Variaveis secundarias por no local   : t = [ t_1, t_2, t_3, q_n ]^T
!   - Equacao Integral de Contorno livre de integrais de dominio:
!       c(xi) * u(xi) + int_Gamma T*(xi, x; s) * u(x) dGamma
!                     = int_Gamma U*(xi, x; s) * t(x) dGamma
!   - Regularizacao singular:
!       * Subtriangulos polares de Lachat-Watson (8x8, com subpaineis radiais
!         adaptativos para camadas limite difusivas da onda lenta P_2) para U*
!         e blocos acoplados T*_{1:3,4}, T*_{4,1:3} (no maximo O(1/r));
!       * Subtracao analitica dos nucleos estaticos 3D de Kelvin e Laplace nos
!         blocos fortemente singulares T*_{1:3,1:3} e T*_{4,4} (obtendo c(xi)
!         automaticamente em faces suaves, arestas e vertices);
!       * Avaliacao modal inteiramente livre de cancelamento subtrativo via
!         funcoes inteiras F_0, E_1, F_1, F_2, F_3, F_4 (precisao de maquina
!         desde o limite estatico s = 0 ate altas frequencias e limites
!         desacoplados).
!
! Arquitetura modular (Fortran 2008):
!   1. poro_kinds_mod    : Precisao real64, constantes e tabelas de Gauss 3D
!   2. poro_types_mod    : Tipos derivados (material Biot, ondas, Gauss, malha)
!   3. poro_geometry_mod : Funcoes de forma quad9/tri6, normais, pre-calculo
!   4. poro_solver_mod   : Equilibracao bilateral + LAPACK ZGESV + modos nulos
!   5. poro_bem_mod      : Solucao fundamental 3D unificada, integracoes
!                          regular/quase-singular/polar, montagem OpenMP,
!                          aplicacao de CCs, recuperacao, Traction-Recovery 3D
!                          (tensoes totais e efetivas) e pontos internos
!   6. poro_io_mod       : Leitura de poro3d.dat e escrita dos relatorios
!   7. program porobem3d : Fluxo principal sobre todos os parametros s_m
!===============================================================================


!-------------------------------------------------------------------------------
! MODULO 1: Precisao numerica (real64), constantes matematicas e quadraturas 3D
!-------------------------------------------------------------------------------
module poro_kinds_mod
    use, intrinsic :: iso_fortran_env, only: dp => real64, &
                                             stdout => output_unit, &
                                             stderr => error_unit
    implicit none
    public

    ! Constantes matematicas fundamentais em precisao dupla (64 bits)
    real(dp),    parameter :: PI         = 4.0_dp * atan(1.0_dp)
    real(dp),    parameter :: FOUR_PI    = 4.0_dp * PI
    real(dp),    parameter :: EIGHT_PI   = 8.0_dp * PI
    real(dp),    parameter :: SIXTEEN_PI = 16.0_dp * PI

    complex(dp), parameter :: CZERO = (0.0_dp, 0.0_dp)
    complex(dp), parameter :: CONE  = (1.0_dp, 0.0_dp)
    complex(dp), parameter :: CIMAG = (0.0_dp, 1.0_dp)   ! Unidade imaginaria +i

    ! Dimensoes basicas dos elementos isoparametricos quadraticos 3D
    integer, parameter :: NDOF_NODE      = 4   ! (u_1, u_2, u_3, p) / (t_1, t_2, t_3, q_n)
    integer, parameter :: MAX_ELEM_NODES = 9   ! 9 para quad9, 6 para tri6
    integer, parameter :: MAX_GAUSS_PTS  = 36  ! 6x6 = 36 para quad9 (4x4 = 16 para tri6)

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre 1D com 6 pontos em [-1, 1] (17 digitos).
    ! Utilizada na integracao regular de elementos quad9 (6x6 = 36 pontos).
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_QUAD_PTS(6) = [ &
         0.23861918608319693_dp, -0.23861918608319693_dp, &
         0.66120938646626459_dp, -0.66120938646626459_dp, &
         0.93246951420315205_dp, -0.93246951420315205_dp  ]

    real(dp), parameter :: GAUSS_QUAD_WTS(6) = [ &
         0.46791393457269126_dp,  0.46791393457269126_dp, &
         0.36076157304813861_dp,  0.36076157304813861_dp, &
         0.17132449237917050_dp,  0.17132449237917050_dp  ]

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss 4x4 = 16 pontos para triangulos regulares (tri6):
    !   - GAUSS_TRI_RR / GAUSS_TRI_WTS_I : Gauss-Legendre em [0, 1]
    !   - GAUSS_TRI_SS / GAUSS_TRI_WTS_J : Gauss-Jacobi (peso 1-s) em [0, 1]
    ! --------------------------------------------------------------------------
    real(dp), parameter :: GAUSS_TRI_RR(4) = [ &
        0.06943184420297371_dp, 0.33000947820757187_dp, &
        0.66999052179242813_dp, 0.93056815579702629_dp ]

    real(dp), parameter :: GAUSS_TRI_SS(4) = [ &
        0.05710419611451761_dp, 0.27684301363812386_dp, &
        0.58359043236891683_dp, 0.86024013565621948_dp ]

    real(dp), parameter :: GAUSS_TRI_WTS_I(4) = [ &
        0.17392742256872693_dp, 0.32607257743127307_dp, &
        0.32607257743127307_dp, 0.17392742256872693_dp ]

    real(dp), parameter :: GAUSS_TRI_WTS_J(4) = [ &
        0.13550691343148810_dp, 0.20346456801027130_dp, &
        0.12984754760823253_dp, 0.03118097095000810_dp ]

    ! --------------------------------------------------------------------------
    ! Quadratura de Gauss-Legendre 1D com 8 pontos em [-1, 1] para integracao
    ! polar de Lachat-Watson (8x8 por subtriangulo) e 12 pontos para elementos
    ! vizinhos quase-singulares (d <= 3 * R_elem).
    ! --------------------------------------------------------------------------
    integer, parameter :: N_POLAR_GL = 8
    real(dp), parameter :: GAUSS_POLAR_PTS(8) = [ &
        -0.96028985649753629_dp, -0.79666647741362684_dp, &
        -0.52553240991632899_dp, -0.18343464249564978_dp, &
         0.18343464249564978_dp,  0.52553240991632899_dp, &
         0.79666647741362684_dp,  0.96028985649753629_dp ]

    real(dp), parameter :: GAUSS_POLAR_WTS(8) = [ &
         0.10122853629037618_dp,  0.22238103445337445_dp, &
         0.31370664587788738_dp,  0.36268378337836199_dp, &
         0.36268378337836199_dp,  0.31370664587788738_dp, &
         0.22238103445337445_dp,  0.10122853629037618_dp ]

    integer, parameter :: N_NEAR_GL = 12
    real(dp), parameter :: GAUSS_NEAR_PTS(12) = [ &
        -0.98156063424671924_dp, -0.90411725637047480_dp, &
        -0.76990267419430469_dp, -0.58731795428661748_dp, &
        -0.36783149899818018_dp, -0.12523340851146894_dp, &
         0.12523340851146894_dp,  0.36783149899818018_dp, &
         0.58731795428661748_dp,  0.76990267419430469_dp, &
         0.90411725637047480_dp,  0.98156063424671924_dp ]

    real(dp), parameter :: GAUSS_NEAR_WTS(12) = [ &
         0.04717533638651183_dp,  0.10693932599531818_dp, &
         0.16007832854334633_dp,  0.20316742672306584_dp, &
         0.23349253653835478_dp,  0.24914704581340288_dp, &
         0.24914704581340288_dp,  0.23349253653835478_dp, &
         0.20316742672306584_dp,  0.16007832854334633_dp, &
         0.10693932599531818_dp,  0.04717533638651183_dp ]

end module poro_kinds_mod


!-------------------------------------------------------------------------------
! MODULO 2: Estruturas de dados da Poroelastodinamica Linear 3D Acoplada de Biot
!-------------------------------------------------------------------------------
module poro_types_mod
    use poro_kinds_mod, only: dp, CZERO, MAX_ELEM_NODES, MAX_GAUSS_PTS
    implicit none
    public

    ! Propriedades fisicas isotropicas de Biot 3D independentes de s / omega
    type :: poro_material_t
        ! Nove propriedades fisicas de entrada (Biot, 1956 / Dominguez, 1993)
        real(dp) :: ge    = 0.0_dp   ! Modulo de cisalhamento drenado G (mu)
        real(dp) :: nu    = 0.0_dp   ! Coeficiente de Poisson drenado (nu)
        real(dp) :: rhos  = 0.0_dp   ! Massa especifica dos graos solidos (rho_s)
        real(dp) :: rhof  = 0.0_dp   ! Massa especifica do fluido nos poros (rho_f)
        real(dp) :: rhoad = 0.0_dp   ! Densidade de massa adicional (rho_a)
        real(dp) :: phi   = 0.0_dp   ! Porosidade do meio (phi / poro)
        real(dp) :: sb    = 0.0_dp   ! Constante de dissipacao viscosa de Biot (b)
        real(dp) :: bq    = 0.0_dp   ! Constante elastica de acoplamento Q de Biot
        real(dp) :: br    = 0.0_dp   ! Constante elastica fluida R de Biot

        ! Constantes constitutivas e estaticas 3D derivadas em init_material_constants
        real(dp) :: young   = 0.0_dp ! Modulo de Young drenado: E = 2*G*(1 + nu)
        real(dp) :: xlame   = 0.0_dp ! 1a constante de Lame drenada: lambda = 2*G*nu/(1 - 2*nu)
        real(dp) :: p_mod   = 0.0_dp ! Modulo edometrico drenado: M_d = lambda + 2*G
        real(dp) :: ro11    = 0.0_dp ! Densidade dinamica solida: (1 - phi)*rho_s + rho_a
        real(dp) :: ro12    = 0.0_dp ! Densidade de acoplamento: -rho_a
        real(dp) :: ro22    = 0.0_dp ! Densidade dinamica fluida: phi*rho_f + rho_a
        real(dp) :: rho_tot = 0.0_dp ! Densidade total da mistura: (1 - phi)*rho_s + phi*rho_f
        real(dp) :: alpha_b = 0.0_dp ! Coeficiente de tensao efetiva de Biot: phi*(1 + Q/R)
        real(dp) :: m_biot  = 0.0_dp ! Modulo de armazenamento de Biot: M = R / phi^2
        real(dp) :: kappa   = 0.0_dp ! Permeabilidade hidraulica estatica: kappa = phi^2 / b
        real(dp) :: beta_p  = 0.0_dp ! Fator estatico de contorno: alpha / M_d
        real(dp) :: p_mod_u = 0.0_dp ! Modulo edometrico nao-drenado: M_u = M_d + alpha^2*M
        real(dp) :: nu_u    = 0.0_dp ! Coeficiente de Poisson nao-drenado: (M_u-2G)/(2*(M_u-G))
        real(dp) :: cf0     = 0.0_dp ! Difusividade hidraulica estatica: c_{f,0} = kappa*M = R/b
        real(dp) :: eps_p0  = 0.0_dp ! Numero de acoplamento estatico: alpha^2*M / M_d
        real(dp) :: c3      = 0.0_dp ! Constante de Kelvin 3D:  1 / (16*pi*(1 - nu)*G)
        real(dp) :: c4      = 0.0_dp ! Constante de Kelvin 3D:  3 - 4*nu
        real(dp) :: c5      = 0.0_dp ! Constante de Kelvin 3D: -1 / (8*pi*(1 - nu))
        real(dp) :: c6      = 0.0_dp ! Constante de Kelvin 3D:  1 - 2*nu
    end type poro_material_t

    ! Grandezas dinamicas / espectrais dependentes do parametro complexo s
    type :: poro_wave_t
        complex(dp) :: s_param      = CZERO   ! Parametro complexo s (+i*omega ou sigma + i*omega)
        real(dp)    :: fr           = 0.0_dp  ! Parte imaginaria omega (ou |s|) para referencia
        logical     :: is_static    = .false. ! .true. quando |s| == 0 (limite estatico exato)
        logical     :: is_degen     = .false. ! .true. se zeta_1^2 == zeta_2^2 (caso degenerado)
        complex(dp) :: kappa_dyn    = CZERO   ! Permeabilidade dinamica kappa_tilde(s)
        complex(dp) :: beta_dyn     = CZERO   ! Fator inercial de Darcy beta_dyn(s) = s*rho_f*kappa_tilde
        complex(dp) :: rho_dyn      = CZERO   ! Densidade efetiva dinamica rho_tilde(s)
        complex(dp) :: alpha_dyn    = CZERO   ! Coeficiente de acoplamento dinamico alpha_tilde(s)
        complex(dp) :: eps_p_dyn    = CZERO   ! Acoplamento adimensional dinamico alpha_tilde^2*M/M_d
        complex(dp) :: zeta_wave(3) = CZERO   ! Expoentes de propagacao zeta_l (Re >= 0; P2, P1, S)
        complex(dp) :: k_wave(3)    = CZERO   ! Numeros de onda equivalentes k_l = -i * zeta_l
        complex(dp) :: al(3)        = CZERO   ! Coeficientes modais mecanicos A_tilde_l
        complex(dp) :: a_hat(3)     = CZERO   ! Coeficientes regularizados A_hat_l = A_tilde_l*zeta_l^2
        complex(dp) :: bl(3)        = CZERO   ! Coeficientes modais de acoplamento B_tilde_l
        complex(dp) :: cl(3)        = CZERO   ! Coeficientes modais hidraulicos C_tilde_l (C1+C2=1/kappa_dyn)
    end type poro_wave_t

    ! Grandezas geometricas pre-calculadas nos pontos de Gauss regulares de cada elemento
    type :: elem_gauss_data_t
        integer  :: n_gp = 0
        real(dp) :: xg(3, MAX_GAUSS_PTS)                    = 0.0_dp
        real(dp) :: normal(3, MAX_GAUSS_PTS)                = 0.0_dp
        real(dp) :: weight_jac(MAX_GAUSS_PTS)               = 0.0_dp
        real(dp) :: shape_fn(MAX_ELEM_NODES, MAX_GAUSS_PTS) = 0.0_dp
        real(dp) :: elem_xyz(3, MAX_ELEM_NODES)             = 0.0_dp
        real(dp) :: centroid(3)                             = 0.0_dp
        real(dp) :: radius_sq                               = 0.0_dp
    end type elem_gauss_data_t

    ! Discretizacao 3D, condicoes de contorno por elemento/no local, espectro e internos
    type :: poro_problem_t
        character(len=120) :: title       = ''
        character(len=16)  :: domain_mode = 'FREQ'   ! 'FREQ' ou 'LAPLACE'
        integer :: np       = 0   ! Numero de nos de contorno
        integer :: ne       = 0   ! Numero de elementos superficiais (quad9 e/ou tri6)
        integer :: ln       = 0   ! Numero de pontos internos
        integer :: nfr      = 0   ! Numero de valores espectrais (frequencias ou parametros s)
        integer :: node_out = 1   ! Indice 1-based do no monitorado em disptra_bound.dat

        type(poro_material_t) :: mat

        complex(dp), allocatable :: s_list(:)        ! Parametros complexos s_m (nfr)
        real(dp),    allocatable :: afr(:)           ! Frequencias omega_m ou |s_m| (nfr)
        real(dp),    allocatable :: x(:), y(:), z(:) ! Coordenadas dos nos de contorno (np)
        integer,     allocatable :: nconec(:)        ! Numero de nos por elemento: 9 ou 6 (ne)
        integer,     allocatable :: conec(:, :)      ! Conectividade (9, ne) em 1..np
        integer,     allocatable :: kode(:, :)       ! Codigos de CC (4, ne): 0=primaria, 1=secundaria
        complex(dp), allocatable :: bc(:, :, :)      ! Valores complexos prescritos (4, 9, ne)
        real(dp),    allocatable :: cx(:), cy(:), cz(:) ! Coordenadas dos pontos internos (ln)

        ! Tabela dinamica de adjacencia no -> elementos
        integer,     allocatable :: node_elem_count(:)
        integer,     allocatable :: node_elements(:, :)
    end type poro_problem_t

contains

    subroutine free_problem(prob)
        type(poro_problem_t), intent(inout) :: prob

        if (allocated(prob%s_list))          deallocate(prob%s_list)
        if (allocated(prob%afr))             deallocate(prob%afr)
        if (allocated(prob%x))               deallocate(prob%x)
        if (allocated(prob%y))               deallocate(prob%y)
        if (allocated(prob%z))               deallocate(prob%z)
        if (allocated(prob%nconec))          deallocate(prob%nconec)
        if (allocated(prob%conec))           deallocate(prob%conec)
        if (allocated(prob%kode))            deallocate(prob%kode)
        if (allocated(prob%bc))              deallocate(prob%bc)
        if (allocated(prob%cx))              deallocate(prob%cx)
        if (allocated(prob%cy))              deallocate(prob%cy)
        if (allocated(prob%cz))              deallocate(prob%cz)
        if (allocated(prob%node_elem_count)) deallocate(prob%node_elem_count)
        if (allocated(prob%node_elements))   deallocate(prob%node_elements)
    end subroutine free_problem

end module poro_types_mod


!-------------------------------------------------------------------------------
! MODULO 3: Geometria isoparametrica quadratica 3D (quad9 e tri6)
!-------------------------------------------------------------------------------
module poro_geometry_mod
    use poro_kinds_mod, only: dp, MAX_ELEM_NODES, &
                              GAUSS_QUAD_PTS, GAUSS_QUAD_WTS, &
                              GAUSS_TRI_RR, GAUSS_TRI_SS, &
                              GAUSS_TRI_WTS_I, GAUSS_TRI_WTS_J
    use poro_types_mod, only: poro_problem_t, elem_gauss_data_t
    implicit none
    public :: eval_shape_functions, surface_point_and_normal, &
              axes_cos_lagrange, precompute_elements_gauss

contains

    !---------------------------------------------------------------------------
    ! Avalia as funcoes de forma N_k(xi1, xi2) e derivadas parciais:
    !   - ncone == 9: Quadrilatero Lagrangeano biquadratico em [-1, 1]^2
    !                 (1,3,5,7 vertices; 2,4,6,8 meios de arestas; 9 centro)
    !   - ncone == 6: Triangulo quadratico em coordenadas de area (xi1, xi2, xi3)
    !                 (1,2,3 vertices; 4,5,6 meios das arestas 1-2, 2-3, 3-1)
    !---------------------------------------------------------------------------
    pure subroutine eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: xi1, xi2
        real(dp), intent(out) :: N_val(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(out) :: dN_dxi2(MAX_ELEM_NODES)

        real(dp) :: xi3

        N_val   = 0.0_dp
        dN_dxi1 = 0.0_dp
        dN_dxi2 = 0.0_dp

        if (ncone == 9) then
            N_val(1) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 - 1.0_dp)
            N_val(2) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 - 1.0_dp)
            N_val(3) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 - 1.0_dp)
            N_val(4) = 0.50_dp * xi1 * (xi1 + 1.0_dp) * (1.0_dp - xi2**2)
            N_val(5) = 0.25_dp * xi1 * xi2 * (xi1 + 1.0_dp) * (xi2 + 1.0_dp)
            N_val(6) = 0.50_dp * (1.0_dp - xi1**2) * xi2 * (xi2 + 1.0_dp)
            N_val(7) = 0.25_dp * xi1 * xi2 * (xi1 - 1.0_dp) * (xi2 + 1.0_dp)
            N_val(8) = 0.50_dp * xi1 * (xi1 - 1.0_dp) * (1.0_dp - xi2**2)
            N_val(9) = (1.0_dp - xi1**2) * (1.0_dp - xi2**2)

            dN_dxi1(1) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(2) = -xi1 * xi2 * (xi2 - 1.0_dp)
            dN_dxi1(3) =  0.25_dp * xi2 * (xi2 - 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(4) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(5) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 + 1.0_dp)
            dN_dxi1(6) = -xi1 * xi2 * (xi2 + 1.0_dp)
            dN_dxi1(7) =  0.25_dp * xi2 * (xi2 + 1.0_dp) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(8) =  0.50_dp * (1.0_dp - xi2**2) * (2.0_dp * xi1 - 1.0_dp)
            dN_dxi1(9) = -2.0_dp * xi1 * (1.0_dp - xi2**2)

            dN_dxi2(1) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(2) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(3) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 - 1.0_dp)
            dN_dxi2(4) = -xi1 * xi2 * (xi1 + 1.0_dp)
            dN_dxi2(5) =  0.25_dp * xi1 * (xi1 + 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(6) =  0.50_dp * (1.0_dp - xi1**2) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(7) =  0.25_dp * xi1 * (xi1 - 1.0_dp) * (2.0_dp * xi2 + 1.0_dp)
            dN_dxi2(8) = -xi1 * xi2 * (xi1 - 1.0_dp)
            dN_dxi2(9) = -2.0_dp * xi2 * (1.0_dp - xi1**2)
        else
            xi3 = 1.0_dp - xi1 - xi2
            N_val(1) = xi1 * (2.0_dp * xi1 - 1.0_dp)
            N_val(2) = xi2 * (2.0_dp * xi2 - 1.0_dp)
            N_val(3) = xi3 * (2.0_dp * xi3 - 1.0_dp)
            N_val(4) = 4.0_dp * xi1 * xi2
            N_val(5) = 4.0_dp * xi2 * xi3
            N_val(6) = 4.0_dp * xi3 * xi1

            dN_dxi1(1) =  4.0_dp * xi1 - 1.0_dp
            dN_dxi1(2) =  0.0_dp
            dN_dxi1(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi1(4) =  4.0_dp * xi2
            dN_dxi1(5) = -4.0_dp * xi2
            dN_dxi1(6) =  4.0_dp * (xi3 - xi1)

            dN_dxi2(1) =  0.0_dp
            dN_dxi2(2) =  4.0_dp * xi2 - 1.0_dp
            dN_dxi2(3) =  1.0_dp - 4.0_dp * xi3
            dN_dxi2(4) =  4.0_dp * xi1
            dN_dxi2(5) =  4.0_dp * (xi3 - xi2)
            dN_dxi2(6) = -4.0_dp * xi1
        end if
    end subroutine eval_shape_functions

    !---------------------------------------------------------------------------
    ! Calcula ponto cartesiano x(xi1, xi2), Jacobiano superficial J e vetor
    ! normal unitario externo n = (t1 x t2) / ||t1 x t2||.
    !---------------------------------------------------------------------------
    pure subroutine surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                             x_gp, normal, jacobian)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        real(dp), intent(in)  :: N_val(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi1(MAX_ELEM_NODES)
        real(dp), intent(in)  :: dN_dxi2(MAX_ELEM_NODES)
        real(dp), intent(out) :: x_gp(3)
        real(dp), intent(out) :: normal(3)
        real(dp), intent(out) :: jacobian

        real(dp) :: t1(3), t2(3), cross_vec(3)
        integer  :: d

        do d = 1, 3
            x_gp(d) = sum(N_val(1:ncone)   * elem_xyz(d, 1:ncone))
            t1(d)   = sum(dN_dxi1(1:ncone) * elem_xyz(d, 1:ncone))
            t2(d)   = sum(dN_dxi2(1:ncone) * elem_xyz(d, 1:ncone))
        end do

        cross_vec(1) = t1(2) * t2(3) - t1(3) * t2(2)
        cross_vec(2) = t1(3) * t2(1) - t1(1) * t2(3)
        cross_vec(3) = t1(1) * t2(2) - t1(2) * t2(1)

        jacobian = norm2(cross_vec)
        normal   = cross_vec / jacobian
    end subroutine surface_point_and_normal

    !---------------------------------------------------------------------------
    ! Triade ortonormal local (e1, e2, e3 = n) e matriz de transformacao CL(2,2)
    ! para o metodo Traction-Recovery 3D no plano tangente (Gao & Davies, 2002).
    !---------------------------------------------------------------------------
    pure subroutine axes_cos_lagrange(ncone, fd1, fd2, coords, L_mat, CL_mat, v1, v2)
        integer,  intent(in)  :: ncone
        real(dp), intent(in)  :: fd1(MAX_ELEM_NODES), fd2(MAX_ELEM_NODES)
        real(dp), intent(in)  :: coords(3, MAX_ELEM_NODES)
        real(dp), intent(out) :: L_mat(3, 3), CL_mat(2, 2), v1, v2

        real(dp) :: g1(3), g2(3), g3(3), jcb, cos_th, sin_th
        integer  :: a, i

        g1 = 0.0_dp
        g2 = 0.0_dp
        do a = 1, ncone
            do i = 1, 3
                g1(i) = g1(i) + fd1(a) * coords(i, a)
                g2(i) = g2(i) + fd2(a) * coords(i, a)
            end do
        end do

        v1 = norm2(g1)
        v2 = norm2(g2)

        g3(1) = g1(2) * g2(3) - g1(3) * g2(2)
        g3(2) = g1(3) * g2(1) - g1(1) * g2(3)
        g3(3) = g1(1) * g2(2) - g1(2) * g2(1)
        jcb   = norm2(g3)

        L_mat(3, 1:3) = g3(1:3) / jcb
        L_mat(1, 1:3) = g1(1:3) / v1
        L_mat(2, 1)   = L_mat(3, 2) * L_mat(1, 3) - L_mat(3, 3) * L_mat(1, 2)
        L_mat(2, 2)   = L_mat(3, 3) * L_mat(1, 1) - L_mat(3, 1) * L_mat(1, 3)
        L_mat(2, 3)   = L_mat(3, 1) * L_mat(1, 2) - L_mat(3, 2) * L_mat(1, 1)

        cos_th = dot_product(g1, g2) / (v1 * v2)
        cos_th = max(-1.0_dp, min(1.0_dp, cos_th))
        sin_th = max(1.0e-12_dp, sqrt(max(0.0_dp, 1.0_dp - cos_th**2)))

        CL_mat(1, 1) =  1.0_dp / v1
        CL_mat(1, 2) = -cos_th / (v1 * sin_th)
        CL_mat(2, 1) =  0.0_dp
        CL_mat(2, 2) =  1.0_dp / (v2 * sin_th)
    end subroutine axes_cos_lagrange

    !---------------------------------------------------------------------------
    ! Pre-calcula em paralelo (OpenMP) coordenadas, normais, funcoes de forma,
    ! pesos*Jacobiano, centroide e raio caracteristico de todos os elementos
    ! (executado uma unica vez fora do laco espectral!).
    !---------------------------------------------------------------------------
    subroutine precompute_elements_gauss(prob, elem_gauss)
        type(poro_problem_t),    intent(in)  :: prob
        type(elem_gauss_data_t), intent(out) :: elem_gauss(:)

        integer  :: ie, m, global_node, ncone, npg, i, j, gp
        real(dp) :: elem_xyz(3, MAX_ELEM_NODES), centroid(3), dvec(3)
        real(dp) :: xi1, xi2, jacobian, w_ij, r2_max
        real(dp) :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)

        !$omp parallel do default(none) &
        !$omp shared(prob, elem_gauss) &
        !$omp private(ie, m, global_node, ncone, npg, i, j, gp, elem_xyz, &
        !$omp         centroid, dvec, xi1, xi2, jacobian, w_ij, r2_max, &
        !$omp         N_val, dN_dxi1, dN_dxi2) &
        !$omp schedule(static)
        do ie = 1, prob%ne
            ncone    = prob%nconec(ie)
            elem_xyz = 0.0_dp
            centroid = 0.0_dp

            do m = 1, ncone
                global_node    = prob%conec(m, ie)
                elem_xyz(1, m) = prob%x(global_node)
                elem_xyz(2, m) = prob%y(global_node)
                elem_xyz(3, m) = prob%z(global_node)
                centroid       = centroid + elem_xyz(:, m)
            end do
            centroid = centroid / real(ncone, dp)

            r2_max = 0.0_dp
            do m = 1, ncone
                dvec   = elem_xyz(:, m) - centroid
                r2_max = max(r2_max, dot_product(dvec, dvec))
            end do

            elem_gauss(ie)%elem_xyz  = elem_xyz
            elem_gauss(ie)%centroid  = centroid
            elem_gauss(ie)%radius_sq = r2_max

            if (ncone == 9) then
                npg = 6
            else
                npg = 4
            end if
            elem_gauss(ie)%n_gp = npg * npg

            do i = 1, npg
                do j = 1, npg
                    gp = npg * (i - 1) + j

                    if (ncone == 9) then
                        xi1  = GAUSS_QUAD_PTS(i)
                        xi2  = GAUSS_QUAD_PTS(j)
                        w_ij = GAUSS_QUAD_WTS(i) * GAUSS_QUAD_WTS(j)
                    else
                        xi1  = GAUSS_TRI_SS(j)
                        xi2  = GAUSS_TRI_RR(i) * (1.0_dp - GAUSS_TRI_SS(j))
                        w_ij = GAUSS_TRI_WTS_I(i) * GAUSS_TRI_WTS_J(j)
                    end if

                    call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                    call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                                  elem_gauss(ie)%xg(:, gp), &
                                                  elem_gauss(ie)%normal(:, gp), &
                                                  jacobian)

                    elem_gauss(ie)%shape_fn(:, gp) = N_val
                    elem_gauss(ie)%weight_jac(gp)  = jacobian * w_ij
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine precompute_elements_gauss

end module poro_geometry_mod


!-------------------------------------------------------------------------------
! MODULO 4: Solucao do sistema linear complexo A * x = f via LAPACK ZGESV
!           com equilibracao bilateral linha/coluna por norma infinito e
!           tratamento automatico de modos de corpo rigido / modo hidrostatico
!           de poropressao quando s = 0
!-------------------------------------------------------------------------------
module poro_solver_mod
    use poro_kinds_mod, only: dp, stderr, CZERO, NDOF_NODE
    use poro_types_mod, only: poro_problem_t, elem_gauss_data_t
    implicit none
    private
    public :: solve_complex_system, solve_complex_system_static_safe

    interface
        subroutine zgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
            import :: dp
            implicit none
            integer,     intent(in)    :: n, nrhs, lda, ldb
            integer,     intent(out)   :: ipiv(n), info
            complex(dp), intent(inout) :: a(lda, *), b(ldb, *)
        end subroutine zgesv
    end interface

contains

    !---------------------------------------------------------------------------
    ! Resolve A * x = f via equilibracao por normas infinito de linhas e colunas
    ! seguida de fatoracao LU com pivoteamento parcial (LAPACK ZGESV):
    !     (D_r * A * D_c) * y = D_r * f,     x = D_c * y
    !---------------------------------------------------------------------------
    subroutine solve_complex_system(a_mat, rhs_sol)
        complex(dp), intent(inout) :: a_mat(:, :)
        complex(dp), intent(inout) :: rhs_sol(:)

        integer  :: n, i, j, info
        real(dp) :: row_max, col_max
        integer,  allocatable :: ipiv(:)
        real(dp), allocatable :: row_scale(:), col_scale(:)

        n = size(rhs_sol)
        allocate(ipiv(n), row_scale(n), col_scale(n))

        ! 1. Equilibracao das linhas pela norma infinito
        do i = 1, n
            row_max = maxval(abs(a_mat(i, 1:n)))
            if (row_max > tiny(1.0_dp)) then
                row_scale(i) = 1.0_dp / row_max
            else
                row_scale(i) = 1.0_dp
            end if
        end do

        do j = 1, n
            do i = 1, n
                a_mat(i, j) = a_mat(i, j) * row_scale(i)
            end do
        end do
        do i = 1, n
            rhs_sol(i) = rhs_sol(i) * row_scale(i)
        end do

        ! 2. Equilibracao das colunas pela norma infinito apos escalonamento de linhas
        do j = 1, n
            col_max = maxval(abs(a_mat(1:n, j)))
            if (col_max > tiny(1.0_dp)) then
                col_scale(j) = 1.0_dp / col_max
            else
                col_scale(j) = 1.0_dp
            end if
            do i = 1, n
                a_mat(i, j) = a_mat(i, j) * col_scale(j)
            end do
        end do

        ! 3. Fatoracao LU complexa com pivoteamento parcial (ZGESV)
        call zgesv(n, 1, a_mat, size(a_mat, 1), ipiv, rhs_sol, n, info)

        if (info /= 0) then
            deallocate(ipiv, row_scale, col_scale)
            write(stderr, '(A,I0)') 'ERRO NO SOLVER LAPACK ZGESV: info = ', info
            error stop 'Sistema linear singular ou argumento invalido em ZGESV.'
        end if

        ! 4. Recupera x = D_c * y
        do j = 1, n
            rhs_sol(j) = rhs_sol(j) * col_scale(j)
        end do

        deallocate(ipiv, row_scale, col_scale)
    end subroutine solve_complex_system

    !---------------------------------------------------------------------------
    ! Diagonalizacao de Jacobi para matriz real simetrica m x m (usada na
    ! deteccao automatica de modos de corpo rigido 3D quando s == 0).
    !---------------------------------------------------------------------------
    pure subroutine jacobi_sym_nxn(m, a_in, evals, evecs)
        integer,  intent(in)  :: m
        real(dp), intent(in)  :: a_in(m, m)
        real(dp), intent(out) :: evals(m), evecs(m, m)

        real(dp) :: a(m, m), c, s, tau, t, off_max, diag_sum, app, aqq, apq, vip, viq
        integer  :: iter, p, q, p_idx, q_idx, i

        a     = a_in
        evecs = 0.0_dp
        do i = 1, m
            evecs(i, i) = 1.0_dp
        end do

        do iter = 1, 80
            p        = 1
            q        = 2
            off_max  = 0.0_dp
            diag_sum = 0.0_dp
            do p_idx = 1, m
                diag_sum = diag_sum + abs(a(p_idx, p_idx))
                do q_idx = p_idx + 1, m
                    if (abs(a(p_idx, q_idx)) > off_max) then
                        off_max = abs(a(p_idx, q_idx))
                        p       = p_idx
                        q       = q_idx
                    end if
                end do
            end do

            if (off_max <= 1.0e-15_dp * max(diag_sum, 1.0_dp)) exit

            apq = a(p, q)
            app = a(p, p)
            aqq = a(q, q)
            tau = (aqq - app) / (2.0_dp * apq)
            if (tau >= 0.0_dp) then
                t =  1.0_dp / (tau + hypot(1.0_dp, tau))
            else
                t = -1.0_dp / (-tau + hypot(1.0_dp, tau))
            end if
            c = 1.0_dp / hypot(1.0_dp, t)
            s = t * c

            a(p, p) = app - t * apq
            a(q, q) = aqq + t * apq
            a(p, q) = 0.0_dp
            a(q, p) = 0.0_dp

            do i = 1, m
                if (i /= p .and. i /= q) then
                    vip     = a(i, p)
                    viq     = a(i, q)
                    a(i, p) = c * vip - s * viq
                    a(p, i) = a(i, p)
                    a(i, q) = s * vip + c * viq
                    a(q, i) = a(i, q)
                end if
            end do

            do i = 1, m
                vip         = evecs(i, p)
                viq         = evecs(i, q)
                evecs(i, p) = c * vip - s * viq
                evecs(i, q) = s * vip + c * viq
            end do
        end do

        do i = 1, m
            evals(i) = a(i, i)
        end do
    end subroutine jacobi_sym_nxn

    !---------------------------------------------------------------------------
    ! Resolve o sistema complexo A * x = f com protecao automatica para modos
    ! de corpo rigido 3D (tracao pura) e eventual modo hidrostatico constante
    ! de poropressao (contorno totalmente impermeavel) no limite estatico s = 0.
    !---------------------------------------------------------------------------
    subroutine solve_complex_system_static_safe(prob, elem_gauss, is_static, a_mat, rhs_sol)
        type(poro_problem_t),    intent(in)    :: prob
        type(elem_gauss_data_t), intent(in)    :: elem_gauss(:)
        logical,                 intent(in)    :: is_static
        complex(dp),             intent(inout) :: a_mat(:, :)
        complex(dp),             intent(inout) :: rhs_sol(:)

        integer  :: n, ndof, ie, k, j, d, gp, m, m2, ncone, n_rbm, n_p_null, n_aug, col
        real(dp) :: area_tot, xc(3), rc, rhat(3), v_mode(3, 6), node_pos(3)
        real(dp) :: g_fix(6, 6), evals(6), evecs(6, 6), ref_eval, coef(6), w_norm
        logical,     allocatable :: is_u_presc(:, :)
        real(dp),    allocatable :: node_area(:), r_cols(:, :), w_cols(:, :)
        complex(dp), allocatable :: aug_mat(:, :), aug_rhs(:)

        if (.not. is_static) then
            call solve_complex_system(a_mat, rhs_sol)
            return
        end if

        n    = prob%np
        ndof = NDOF_NODE * n
        allocate(is_u_presc(NDOF_NODE, n), node_area(n))
        is_u_presc = .false.
        node_area  = 0.0_dp

        do ie = 1, prob%ne
            ncone = prob%nconec(ie)
            do d = 1, NDOF_NODE
                if (prob%kode(d, ie) == 0) then
                    do k = 1, ncone
                        is_u_presc(d, prob%conec(k, ie)) = .true.
                    end do
                end if
            end do
            do gp = 1, elem_gauss(ie)%n_gp
                do k = 1, ncone
                    j = prob%conec(k, ie)
                    node_area(j) = node_area(j) + abs(elem_gauss(ie)%shape_fn(k, gp)) * &
                                                  elem_gauss(ie)%weight_jac(gp)
                end do
            end do
        end do

        n_p_null = merge(0, 1, any(is_u_presc(4, :)))

        area_tot = max(sum(node_area), tiny(1.0_dp))
        xc = 0.0_dp
        do j = 1, n
            xc(1) = xc(1) + node_area(j) * prob%x(j)
            xc(2) = xc(2) + node_area(j) * prob%y(j)
            xc(3) = xc(3) + node_area(j) * prob%z(j)
        end do
        xc = xc / area_tot

        rc = 0.0_dp
        do j = 1, n
            node_pos = [prob%x(j), prob%y(j), prob%z(j)]
            rc = max(rc, norm2(node_pos - xc))
        end do
        if (rc <= tiny(1.0_dp)) rc = 1.0_dp

        g_fix = 0.0_dp
        do j = 1, n
            node_pos = [prob%x(j), prob%y(j), prob%z(j)]
            rhat = (node_pos - xc) / rc
            v_mode(:, 1) = [ 1.0_dp,   0.0_dp,   0.0_dp  ]
            v_mode(:, 2) = [ 0.0_dp,   1.0_dp,   0.0_dp  ]
            v_mode(:, 3) = [ 0.0_dp,   0.0_dp,   1.0_dp  ]
            v_mode(:, 4) = [ 0.0_dp,  -rhat(3),  rhat(2) ]
            v_mode(:, 5) = [ rhat(3),  0.0_dp,  -rhat(1) ]
            v_mode(:, 6) = [-rhat(2),  rhat(1),  0.0_dp  ]

            do d = 1, 3
                if (is_u_presc(d, j)) then
                    do m2 = 1, 6
                        do m = 1, 6
                            g_fix(m, m2) = g_fix(m, m2) + node_area(j) * v_mode(d, m) * v_mode(d, m2)
                        end do
                    end do
                end if
            end do
        end do

        call jacobi_sym_nxn(6, g_fix, evals, evecs)
        ref_eval = max(maxval(evals), area_tot)
        n_rbm    = count(evals <= 1.0e-10_dp * ref_eval)

        if (n_rbm == 0 .and. n_p_null == 0) then
            deallocate(is_u_presc, node_area)
            call solve_complex_system(a_mat, rhs_sol)
            return
        end if

        n_aug = n_rbm + n_p_null
        allocate(r_cols(ndof, n_aug), w_cols(ndof, n_aug))
        r_cols = 0.0_dp
        w_cols = 0.0_dp

        col = 0
        do m = 1, 6
            if (evals(m) <= 1.0e-10_dp * ref_eval) then
                col  = col + 1
                coef = evecs(:, m)
                do j = 1, n
                    node_pos = [prob%x(j), prob%y(j), prob%z(j)]
                    rhat = (node_pos - xc) / rc
                    v_mode(:, 1) = [ 1.0_dp,   0.0_dp,   0.0_dp  ]
                    v_mode(:, 2) = [ 0.0_dp,   1.0_dp,   0.0_dp  ]
                    v_mode(:, 3) = [ 0.0_dp,   0.0_dp,   1.0_dp  ]
                    v_mode(:, 4) = [ 0.0_dp,  -rhat(3),  rhat(2) ]
                    v_mode(:, 5) = [ rhat(3),  0.0_dp,  -rhat(1) ]
                    v_mode(:, 6) = [-rhat(2),  rhat(1),  0.0_dp  ]

                    do d = 1, 3
                        w_cols(NDOF_NODE * (j - 1) + d, col) = dot_product(v_mode(d, :), coef)
                        if (.not. is_u_presc(d, j)) then
                            r_cols(NDOF_NODE * (j - 1) + d, col) = &
                                (node_area(j) / area_tot) * w_cols(NDOF_NODE * (j - 1) + d, col)
                        end if
                    end do
                end do
                w_norm = norm2(w_cols(:, col))
                if (w_norm > tiny(1.0_dp)) w_cols(:, col) = w_cols(:, col) / w_norm
            end if
        end do

        if (n_p_null == 1) then
            col = n_aug
            do j = 1, n
                w_cols(NDOF_NODE * j, col) = 1.0_dp
                r_cols(NDOF_NODE * j, col) = node_area(j) / area_tot
            end do
            w_norm = norm2(w_cols(:, col))
            if (w_norm > tiny(1.0_dp)) w_cols(:, col) = w_cols(:, col) / w_norm
        end if

        allocate(aug_mat(ndof + n_aug, ndof + n_aug), aug_rhs(ndof + n_aug))
        aug_mat = CZERO
        aug_rhs = CZERO

        aug_mat(1:ndof, 1:ndof)                  = a_mat(1:ndof, 1:ndof)
        aug_mat(1:ndof, ndof + 1 : ndof + n_aug) = cmplx(w_cols(1:ndof, 1:n_aug), 0.0_dp, kind=dp)
        aug_mat(ndof + 1 : ndof + n_aug, 1:ndof) = cmplx(transpose(r_cols(1:ndof, 1:n_aug)), 0.0_dp, kind=dp)
        aug_rhs(1:ndof)                          = rhs_sol(1:ndof)

        call solve_complex_system(aug_mat, aug_rhs)
        rhs_sol(1:ndof) = aug_rhs(1:ndof)

        deallocate(is_u_presc, node_area, r_cols, w_cols, aug_mat, aug_rhs)
    end subroutine solve_complex_system_static_safe

end module poro_solver_mod


!-------------------------------------------------------------------------------
! MODULO 5: Formulacao do MEC 3D para Poroelastodinamica Linear Acoplada de Biot
!           (Elementos Isoparametricos Quadraticos quad9 e tri6;
!            Dominios da Frequencia e de Laplace Unificados em s in C)
!-------------------------------------------------------------------------------
module poro_bem_mod
    use poro_kinds_mod,    only: dp, stderr, FOUR_PI, EIGHT_PI, SIXTEEN_PI, &
                                 CZERO, CONE, CIMAG, NDOF_NODE, MAX_ELEM_NODES, &
                                 N_POLAR_GL, GAUSS_POLAR_PTS, GAUSS_POLAR_WTS, &
                                 N_NEAR_GL, GAUSS_NEAR_PTS, GAUSS_NEAR_WTS
    use poro_types_mod,    only: poro_material_t, poro_wave_t, &
                                 poro_problem_t, elem_gauss_data_t
    use poro_geometry_mod, only: eval_shape_functions, surface_point_and_normal, &
                                 axes_cos_lagrange
    implicit none
    private
    public :: init_material_constants, enforce_radiation_branch, compute_wave_parameters, &
              fundamental_solution_3d, integrate_off_diagonal_element, &
              integrate_polar_subtriangle, integrate_singular_element, &
              assemble_gh_matrices, apply_boundary_conditions, &
              compute_boundary_stresses_complex, recover_boundary_and_internal

contains

    !---------------------------------------------------------------------------
    ! 5.1 Inicializa constantes constitutivas 3D de Biot e constantes estaticas
    !     de Kelvin a partir das 9 propriedades fisicas de entrada.
    !---------------------------------------------------------------------------
    subroutine init_material_constants(mat)
        type(poro_material_t), intent(inout) :: mat

        if (mat%ge <= 0.0_dp .or. mat%nu <= -1.0_dp .or. mat%nu >= 0.5_dp) then
            error stop 'ERRO: Parametros elasticos drenados invalidos (requer G > 0 e -1 < nu < 0.5).'
        end if
        if (mat%rhos <= 0.0_dp .or. mat%rhof < 0.0_dp .or. mat%rhoad < 0.0_dp) then
            error stop 'ERRO: Densidades invalidas (requer rhos > 0, rhof >= 0, rhoad >= 0).'
        end if
        if (mat%phi <= 0.0_dp .or. mat%phi >= 1.0_dp .or. mat%sb <= 0.0_dp .or. mat%br <= 0.0_dp) then
            error stop 'ERRO: Parametros poroelasticos invalidos (requer 0 < phi < 1, b > 0, R > 0).'
        end if

        mat%young   = 2.0_dp * mat%ge * (1.0_dp + mat%nu)
        mat%xlame   = 2.0_dp * mat%ge * mat%nu / (1.0_dp - 2.0_dp * mat%nu)
        mat%p_mod   = mat%xlame + 2.0_dp * mat%ge

        mat%ro11    = (1.0_dp - mat%phi) * mat%rhos + mat%rhoad
        mat%ro12    = -mat%rhoad
        mat%ro22    = mat%phi * mat%rhof + mat%rhoad
        mat%rho_tot = (1.0_dp - mat%phi) * mat%rhos + mat%phi * mat%rhof

        mat%alpha_b = mat%phi * (1.0_dp + mat%bq / mat%br)
        mat%m_biot  = mat%br / (mat%phi * mat%phi)
        mat%kappa   = (mat%phi * mat%phi) / mat%sb
        mat%beta_p  = mat%alpha_b / mat%p_mod

        mat%p_mod_u = mat%p_mod + mat%alpha_b * mat%alpha_b * mat%m_biot
        mat%nu_u    = (mat%p_mod_u - 2.0_dp * mat%ge) / (2.0_dp * (mat%p_mod_u - mat%ge))
        mat%cf0     = mat%br / mat%sb
        mat%eps_p0  = (mat%alpha_b * mat%alpha_b * mat%m_biot) / mat%p_mod

        ! Constantes da solucao fundamental estatica de Kelvin 3D
        mat%c3 =  1.0_dp / (SIXTEEN_PI * (1.0_dp - mat%nu) * mat%ge)
        mat%c4 =  3.0_dp - 4.0_dp * mat%nu
        mat%c5 = -1.0_dp / (EIGHT_PI * (1.0_dp - mat%nu))
        mat%c6 =  1.0_dp - 2.0_dp * mat%nu
    end subroutine init_material_constants

    !---------------------------------------------------------------------------
    ! 5.2 Impoe o ramo de radiacao / decaimento de Sommerfeld no infinito:
    !     g_l(r) = exp(-zeta_l * r) / (4*pi*r) exige Re(zeta_l) > 0, ou
    !     Re(zeta_l) == 0 e Im(zeta_l) >= 0 (onda divergente exp(-i*k_l*r)).
    !---------------------------------------------------------------------------
    pure function enforce_radiation_branch(z_in) result(z_out)
        complex(dp), intent(in) :: z_in
        complex(dp) :: z_out

        z_out = z_in
        if (real(z_out, kind=dp) < 0.0_dp) then
            z_out = -z_out
        else if (real(z_out, kind=dp) <= 0.0_dp .and. aimag(z_out) < 0.0_dp) then
            z_out = -z_out
        end if
    end function enforce_radiation_branch

    !---------------------------------------------------------------------------
    ! 5.3 Calcula os parametros dinamicos de Darcy-Biot, os expoentes de
    !     propagacao zeta_1 (P2 lenta/difusiva), zeta_2 (P1 rapida) e zeta_3 (S)
    !     e os coeficientes modais da solucao fundamental 3D unificada em s in C:
    !       - Onda cisalhante S (l = 3): zeta_3^2 = rho_tilde(s) * s^2 / G
    !       - Ondas dilatacionais acopladas (l = 1 P2 lenta, l = 2 P1 rapida):
    !           (M_d * zeta^2 - rho_tilde*s^2) * (kappa_tilde*zeta^2 - s/M)
    !               - s * alpha_tilde(s)^2 * zeta^2 = 0
    !     Exata em todo o semiplano Re(s) >= 0, incluindo s = 0 e limites
    !     desacoplados (alpha_tilde = 0), inteiramente livre de cancelamento.
    !---------------------------------------------------------------------------
    pure subroutine compute_wave_parameters(mat, s_param, wave)
        type(poro_material_t), intent(in)  :: mat
        complex(dp),           intent(in)  :: s_param
        type(poro_wave_t),     intent(out) :: wave

        complex(dp) :: denom_s, a_mech, b_diff, c_cpl, s_sum, d0, disc
        complex(dp) :: z1_sq, z2_sq, z3_sq, diff_z, z1_minus_a
        real(dp)    :: alpha_tol

        wave%s_param   = s_param
        wave%fr        = aimag(s_param)
        wave%is_static = .false.
        wave%is_degen  = .false.
        wave%zeta_wave = CZERO
        wave%k_wave    = CZERO
        wave%al        = CZERO
        wave%a_hat     = CZERO
        wave%bl        = CZERO
        wave%cl        = CZERO

        ! Limite estatico exato (s = 0 -> poroelastoestatica 3D estacionaria)
        if (abs(s_param) <= 1.0e-15_dp) then
            wave%is_static = .true.
            wave%kappa_dyn = cmplx(mat%kappa,   0.0_dp, kind=dp)
            wave%beta_dyn  = CZERO
            wave%rho_dyn   = cmplx(mat%rho_tot, 0.0_dp, kind=dp)
            wave%alpha_dyn = cmplx(mat%alpha_b, 0.0_dp, kind=dp)
            wave%eps_p_dyn = cmplx(mat%eps_p0,  0.0_dp, kind=dp)
            wave%a_hat(1)  = cmplx(-mat%eps_p0 / (mat%p_mod * (1.0_dp + mat%eps_p0)), 0.0_dp, kind=dp)
            wave%a_hat(2)  = cmplx(-1.0_dp / (mat%p_mod * (1.0_dp + mat%eps_p0)), 0.0_dp, kind=dp)
            wave%a_hat(3)  = cmplx( 1.0_dp / mat%ge, 0.0_dp, kind=dp)
            wave%cl(1)     = cmplx( 1.0_dp / mat%kappa, 0.0_dp, kind=dp)
            wave%cl(2)     = CZERO
            wave%cl(3)     = CZERO
            return
        end if

        ! Parametros dinamicos de Darcy-Biot (analiticos e finitos em s = 0)
        denom_s        = cmplx(mat%sb, 0.0_dp, kind=dp) + s_param * mat%ro22
        wave%kappa_dyn = cmplx(mat%phi * mat%phi, 0.0_dp, kind=dp) / denom_s
        wave%beta_dyn  = s_param * mat%rhof * wave%kappa_dyn
        wave%rho_dyn   = (cmplx(mat%sb * mat%rho_tot, 0.0_dp, kind=dp) + &
                          s_param * (mat%ro11 * mat%ro22 - mat%ro12 * mat%ro12)) / denom_s
        wave%alpha_dyn = cmplx(mat%alpha_b, 0.0_dp, kind=dp) - wave%beta_dyn
        wave%eps_p_dyn = (wave%alpha_dyn * wave%alpha_dyn * mat%m_biot) / mat%p_mod

        a_mech = (wave%rho_dyn / mat%p_mod) * (s_param * s_param)
        b_diff = s_param / (mat%m_biot * wave%kappa_dyn)
        c_cpl  = (s_param * wave%alpha_dyn * wave%alpha_dyn) / (mat%p_mod * wave%kappa_dyn)
        z3_sq  = (wave%rho_dyn / mat%ge) * (s_param * s_param)

        alpha_tol = 1.0e-15_dp * max(1.0_dp, abs(mat%alpha_b), abs(wave%beta_dyn))

        if (abs(wave%alpha_dyn) <= alpha_tol) then
            ! Caso desacoplado exato (alpha_tilde(s) == 0):
            !   l = 1: modo hidraulico puro (zeta_1^2 = b_diff)
            !   l = 2: onda elastica P pura (zeta_2^2 = a_mech)
            z1_sq         = b_diff
            z2_sq         = a_mech
            diff_z        = z2_sq - z1_sq
            wave%is_degen = (abs(diff_z) <= 1.0e-12_dp * max(abs(z1_sq), abs(z2_sq), 1.0_dp))

            wave%al(1)    = CZERO
            wave%al(3)    = CONE / (wave%rho_dyn * s_param * s_param)
            wave%al(2)    = -wave%al(3)

            wave%a_hat(1) = CZERO
            wave%a_hat(2) = cmplx(-1.0_dp / mat%p_mod, 0.0_dp, kind=dp)
            wave%a_hat(3) = cmplx( 1.0_dp / mat%ge,    0.0_dp, kind=dp)

            wave%cl(1)    = CONE / wave%kappa_dyn
            wave%cl(2)    = CZERO
            wave%cl(3)    = CZERO
        else
            ! Caso acoplado geral de Biot (sem cancelamento subtrativo)
            s_sum = a_mech + b_diff + c_cpl
            d0    = b_diff + c_cpl - a_mech
            disc  = sqrt(d0 * d0 + 4.0_dp * a_mech * c_cpl)

            ! Ramo continuo: Re(conjg(d0) * disc) >= 0 garante
            !   l = 1: onda lenta/difusiva P_2 (z1_sq -> b_diff quando alpha_tilde -> 0)
            !   l = 2: onda rapida P_1         (z2_sq -> a_mech quando alpha_tilde -> 0)
            !   e z1_sq - a_mech = 0.5 * (d0 + disc) sempre livre de cancelamento!
            if (real(conjg(d0) * disc, kind=dp) < 0.0_dp) disc = -disc

            if (abs(s_sum + disc) >= abs(s_sum - disc)) then
                z1_sq = 0.5_dp * (s_sum + disc)
                if (abs(z1_sq) > tiny(1.0_dp)) then
                    z2_sq = (a_mech * b_diff) / z1_sq
                else
                    z2_sq = CZERO
                end if
            else
                z2_sq = 0.5_dp * (s_sum - disc)
                if (abs(z2_sq) > tiny(1.0_dp)) then
                    z1_sq = (a_mech * b_diff) / z2_sq
                else
                    z1_sq = CZERO
                end if
            end if

            diff_z        = -disc
            z1_minus_a    = 0.5_dp * (d0 + disc)
            wave%is_degen = (abs(diff_z) <= 1.0e-12_dp * max(abs(z1_sq), abs(z2_sq), 1.0_dp))

            if (.not. wave%is_degen .and. abs(z1_minus_a) > tiny(1.0_dp)) then
                ! Identidades exatas da dispersao livres de cancelamento:
                !   1 - b_diff/zeta_1^2 = c_cpl / (zeta_1^2 - a_mech)
                !   zeta_2^2 - a_mech   = -a_mech * c_cpl / (zeta_1^2 - a_mech)
                wave%al(1) = c_cpl / (mat%p_mod * z1_minus_a * diff_z)
                wave%al(3) = CONE / (wave%rho_dyn * s_param * s_param)
                wave%al(2) = -wave%al(1) - wave%al(3)

                wave%a_hat(1) = wave%al(1) * z1_sq
                wave%a_hat(2) = cmplx(-1.0_dp / mat%p_mod, 0.0_dp, kind=dp) - wave%a_hat(1)
                wave%a_hat(3) = cmplx( 1.0_dp / mat%ge,    0.0_dp, kind=dp)

                wave%cl(2) = (a_mech * c_cpl) / (wave%kappa_dyn * z1_minus_a * disc)
                wave%cl(1) = CONE / wave%kappa_dyn - wave%cl(2)
                wave%cl(3) = CZERO
            else
                wave%al(3)    = CONE / (wave%rho_dyn * s_param * s_param)
                wave%al(1)    = -0.5_dp * wave%al(3)
                wave%al(2)    = -0.5_dp * wave%al(3)
                wave%a_hat(1) = cmplx(-0.5_dp / mat%p_mod, 0.0_dp, kind=dp)
                wave%a_hat(2) = cmplx(-0.5_dp / mat%p_mod, 0.0_dp, kind=dp)
                wave%a_hat(3) = cmplx( 1.0_dp / mat%ge,    0.0_dp, kind=dp)
                wave%cl(1)    = 0.5_dp / wave%kappa_dyn
                wave%cl(2)    = 0.5_dp / wave%kappa_dyn
                wave%cl(3)    = CZERO
            end if
        end if

        wave%zeta_wave(1) = enforce_radiation_branch(sqrt(z1_sq))
        wave%zeta_wave(2) = enforce_radiation_branch(sqrt(z2_sq))
        wave%zeta_wave(3) = enforce_radiation_branch(sqrt(z3_sq))
        wave%k_wave       = -CIMAG * wave%zeta_wave

        if (.not. wave%is_degen .and. abs(diff_z) > tiny(1.0_dp)) then
            wave%bl(1) = -wave%alpha_dyn / (mat%p_mod * wave%kappa_dyn * diff_z)
            wave%bl(2) = -wave%bl(1)
            wave%bl(3) =  CZERO
        end if
    end subroutine compute_wave_parameters

    !---------------------------------------------------------------------------
    ! 5.4 Avalia as funcoes inteiras modais livres de cancelamento numerico
    !     para qualquer argumento complexo z = zeta_l * r com Re(z) >= 0:
    !       F_0(z) = (exp(-z) - 1) / z
    !       E_1(z) = ((1 + z)*exp(-z) - 1) / z^2
    !       F_1(z) = ((1 + z)*exp(-z) - 1 + z^2/2) / z^3
    !       F_2(z) = ((3 + 3*z + z^2)*exp(-z) - 3 + z^2/2) / z^4
    !       F_3(z) = ((15 + 15*z + 6*z^2 + z^3)*exp(-z) - 15 + 3*z^2/2) / z^4
    !       F_4(z) = ((2 + 2*z + z^2)*exp(-z) - 2) / z^3
    !     Para |z| < 0.5 (cobrindo max |zeta_l*r| < 0.4) usa serie de Taylor
    !     analitica (precisao de maquina); para |z| >= 0.5 usa avaliacao fechada.
    !---------------------------------------------------------------------------
    pure subroutine eval_mode_functions(z, f0, e1, f1, f2, f3, f4)
        complex(dp), intent(in)  :: z
        complex(dp), intent(out) :: f0, e1, f1, f2, f3, f4

        real(dp), parameter :: Z_SPLIT = 0.5_dp
        complex(dp) :: mz_pow, t0, t1, t2, t3, t4
        complex(dp) :: ez, inv_z, inv_z2, inv_z3, inv_z4, z2
        real(dp)    :: fact_k1, fact_k3, fact_k4, rk
        integer     :: k

        if (abs(z) < Z_SPLIT) then
            f0      = CZERO
            f1      = CZERO
            f2      = CZERO
            f3      = CZERO
            f4      = CZERO
            mz_pow  = CONE
            fact_k1 = 1.0_dp

            do k = 0, 32
                if (k > 0) then
                    mz_pow  = mz_pow * (-z)
                    fact_k1 = fact_k1 * real(k + 1, dp)
                end if
                rk      = real(k, dp)
                fact_k3 = fact_k1 * (rk + 2.0_dp) * (rk + 3.0_dp)
                fact_k4 = fact_k3 * (rk + 4.0_dp)

                t0 = -mz_pow / fact_k1
                t1 = ((rk + 2.0_dp) / fact_k3) * mz_pow
                t2 = ((rk + 3.0_dp) * (rk + 1.0_dp) / fact_k4) * mz_pow
                t3 = ((rk + 3.0_dp) * (rk + 1.0_dp) * (1.0_dp - rk) / fact_k4) * mz_pow
                t4 = -((rk + 2.0_dp) * (rk + 1.0_dp) / fact_k3) * mz_pow

                f0 = f0 + t0
                f1 = f1 + t1
                f2 = f2 + t2
                f3 = f3 + t3
                f4 = f4 + t4

                if (k >= 3) then
                    if (max(abs(t0), abs(t1), abs(t2), abs(t3), abs(t4)) < 1.0e-17_dp) exit
                end if
            end do
            e1 = (-0.5_dp, 0.0_dp) + z * f1
        else
            if (real(z, kind=dp) < 700.0_dp) then
                ez = exp(-z)
            else
                ez = CZERO
            end if
            inv_z  = CONE / z
            inv_z2 = inv_z * inv_z
            inv_z3 = inv_z2 * inv_z
            inv_z4 = inv_z2 * inv_z2
            z2     = z * z

            f0 = (ez - CONE) * inv_z
            e1 = ((CONE + z) * ez - CONE) * inv_z2
            f1 = (e1 + (0.5_dp, 0.0_dp)) * inv_z
            f2 = ((3.0_dp + 3.0_dp * z + z2) * ez - 3.0_dp + 0.5_dp * z2) * inv_z4
            f3 = ((15.0_dp + 15.0_dp * z + 6.0_dp * z2 + z2 * z) * ez - 15.0_dp + 1.5_dp * z2) * inv_z4
            f4 = ((2.0_dp + 2.0_dp * z + z2) * ez - 2.0_dp) * inv_z3
        end if
    end subroutine eval_mode_functions

    !---------------------------------------------------------------------------
    ! 5.5 Solucao fundamental adjunta 3D acoplada de Biot (4x4 complexa),
    !     nucleos estaticos 3D de Kelvin/Laplace e diferencas regularizadas:
    !       u_star(j, i)     = U*_{ji}(xi, x; s)
    !       t_star(j, i)     = T*_{ji}(xi, x; s)
    !       ts_mech(j, i)    = T^{Kelvin,*}_{ji}(xi, x)     [real 3x3]
    !       ts_hyd           = T^{Laplace,*}_{44}(xi, x)    [real escalar]
    !       tdif_mech(j, i)  = T*_{ji}(s) - T^{Kelvin,*}_{ji}  [O(1) em r -> 0]
    !       tdif_hyd         = T*_{44}(s) - T^{Laplace,*}_{44} [O(1) em r -> 0]
    !---------------------------------------------------------------------------
    pure subroutine fundamental_solution_3d(xi, xg, normal, mat, wave, &
                                            u_star, t_star, ts_mech, ts_hyd, &
                                            tdif_mech, tdif_hyd)
        real(dp),              intent(in)  :: xi(3), xg(3), normal(3)
        type(poro_material_t), intent(in)  :: mat
        type(poro_wave_t),     intent(in)  :: wave
        complex(dp),           intent(out) :: u_star(NDOF_NODE, NDOF_NODE)
        complex(dp),           intent(out) :: t_star(NDOF_NODE, NDOF_NODE)
        real(dp),              intent(out) :: ts_mech(3, 3)
        real(dp),              intent(out) :: ts_hyd
        complex(dp),           intent(out) :: tdif_mech(3, 3)
        complex(dp),           intent(out) :: tdif_hyd

        real(dp)    :: r_vec(3), rd(3), r, inv_r, inv_r2, rn, inv_4pi
        real(dp)    :: c5_r2, delta_ij, psi_stat, chi_stat
        real(dp)    :: fact_n, r_pow, sign_p
        complex(dp) :: s_val, z(3), z_sq(3), f0(3), e1(3), f1(3), f2(3), f3(3), f4(3)
        complex(dp) :: psi, chi, dA, dB, dC, sum_az2_f2, sum_az2_f3, sum_a12_z2_e1
        complex(dp) :: ez1, ez2, u44, t44, dT44
        complex(dp) :: pref_p, phi14, phi14p, phi41, phi41p
        complex(dp) :: z1, z2, zsum, zprod, D_prev2, D_prev1, D_cur, tp, tpp
        complex(dp) :: diff_z, inv_diff, zm, dz, dz2, w_m, ezm, h1, h3, h5, dh1, dh3, dh5
        integer     :: i, j, l, n_phi

        r_vec   = xg - xi
        r       = norm2(r_vec)
        inv_r   = 1.0_dp / r
        inv_r2  = inv_r * inv_r
        rd      = r_vec * inv_r
        rn      = dot_product(rd, normal)
        inv_4pi = 1.0_dp / FOUR_PI
        s_val   = wave%s_param

        ! 1. Nucleos estaticos 3D de Kelvin (mecanico) e Laplace (hidraulico)
        c5_r2 = mat%c5 * inv_r2
        do i = 1, 3
            do j = 1, 3
                delta_ij      = merge(1.0_dp, 0.0_dp, i == j)
                ts_mech(j, i) = c5_r2 * (rn * (mat%c6 * delta_ij + 3.0_dp * rd(j) * rd(i)) + &
                                         mat%c6 * (normal(j) * rd(i) - normal(i) * rd(j)))
            end do
        end do
        ts_hyd = -rn * inv_r2 * inv_4pi

        psi_stat =  mat%c4 * mat%c3 * inv_r
        chi_stat = -mat%c3 * inv_r

        u_star    = CZERO
        t_star    = CZERO
        tdif_mech = CZERO

        if (wave%is_static) then
            ! Limite estatico exato (s = 0): Kelvin + Laplace + Rizzo-Shippy poroelastico 3D
            psi    = cmplx(psi_stat, 0.0_dp, kind=dp)
            chi    = cmplx(chi_stat, 0.0_dp, kind=dp)
            dA     = CZERO
            dB     = CZERO
            dC     = CZERO
            dT44   = CZERO
            u44    = cmplx(-inv_r * inv_4pi / mat%kappa, 0.0_dp, kind=dp)
            phi14  = cmplx(mat%beta_p / (EIGHT_PI * mat%kappa), 0.0_dp, kind=dp)
            phi14p = CZERO
            phi41  = CZERO
            phi41p = CZERO
        else
            ! Avaliacao modal inteiramente regularizada (livre de cancelamento em todo s, r)
            do l = 1, 3
                z(l)    = wave%zeta_wave(l) * r
                z_sq(l) = wave%zeta_wave(l) * wave%zeta_wave(l)
                call eval_mode_functions(z(l), f0(l), e1(l), f1(l), f2(l), f3(l), f4(l))
            end do

            psi = cmplx(psi_stat, 0.0_dp, kind=dp) + inv_4pi * ( &
                  (wave%zeta_wave(3) / mat%ge) * f0(3) + &
                  wave%a_hat(1) * wave%zeta_wave(1) * f1(1) + &
                  wave%a_hat(2) * wave%zeta_wave(2) * f1(2) + &
                  wave%a_hat(3) * wave%zeta_wave(3) * f1(3) )

            sum_az2_f2 = wave%a_hat(1) * z_sq(1) * f2(1) + &
                         wave%a_hat(2) * z_sq(2) * f2(2) + &
                         wave%a_hat(3) * z_sq(3) * f2(3)
            sum_az2_f3 = wave%a_hat(1) * z_sq(1) * f3(1) + &
                         wave%a_hat(2) * z_sq(2) * f3(2) + &
                         wave%a_hat(3) * z_sq(3) * f3(3)
            sum_a12_z2_e1 = wave%a_hat(1) * z_sq(1) * e1(1) + &
                            wave%a_hat(2) * z_sq(2) * e1(2)

            chi = cmplx(chi_stat, 0.0_dp, kind=dp) + (r * inv_4pi) * sum_az2_f2

            dA = -(mat%ge * inv_4pi) * ((z_sq(3) / mat%ge) * e1(3) + 2.0_dp * sum_az2_f2)
            dB =  (2.0_dp * mat%ge * inv_4pi) * sum_az2_f3
            dC =  inv_4pi * (mat%xlame * sum_a12_z2_e1 - 2.0_dp * mat%ge * sum_az2_f2)

            if (real(z(1), kind=dp) < 700.0_dp) then
                ez1 = exp(-z(1))
            else
                ez1 = CZERO
            end if
            if (real(z(2), kind=dp) < 700.0_dp) then
                ez2 = exp(-z(2))
            else
                ez2 = CZERO
            end if
            u44 = -(inv_4pi * inv_r) * (wave%cl(1) * ez1 + wave%cl(2) * ez2)

            ! Nucleo acoplado poro-mecanico phi14(r) e sua derivada radial phi14'(r)
            z1     = wave%zeta_wave(1)
            z2     = wave%zeta_wave(2)
            diff_z = z_sq(2) - z_sq(1)
            pref_p = wave%alpha_dyn / (mat%p_mod * wave%kappa_dyn)

            if (abs(wave%alpha_dyn) <= tiny(1.0_dp)) then
                phi14  = CZERO
                phi14p = CZERO
            else if (max(abs(z(1)), abs(z(2))) < 0.5_dp) then
                ! Serie de Taylor via recorrencia D_m = (z2^m - z1^m)/(z2^2 - z1^2)
                zsum    = z1 + z2
                zprod   = z1 * z2
                D_prev2 = CONE
                if (abs(zsum) > tiny(1.0_dp)) then
                    D_prev1 = (z1 * z1 + z1 * z2 + z2 * z2) / zsum
                else
                    D_prev1 = CZERO
                end if

                phi14  = (0.5_dp, 0.0_dp)
                phi14p = CZERO
                fact_n = 2.0_dp
                r_pow  = 1.0_dp
                do n_phi = 3, 35
                    fact_n = fact_n * real(n_phi, dp)
                    if (n_phi == 3) then
                        D_cur = D_prev1
                    else
                        D_cur   = zsum * D_prev1 - zprod * D_prev2
                        D_prev2 = D_prev1
                        D_prev1 = D_cur
                    end if
                    sign_p = merge(-1.0_dp, 1.0_dp, mod(n_phi, 2) == 1)
                    tp     = sign_p * (real(n_phi - 1, dp) / fact_n) * (r_pow * r) * D_cur
                    tpp    = sign_p * (real((n_phi - 1) * (n_phi - 2), dp) / fact_n) * r_pow * D_cur
                    phi14  = phi14  + tp
                    phi14p = phi14p + tpp
                    r_pow  = r_pow * r
                    if (n_phi >= 5 .and. max(abs(tp), abs(tpp)) < 1.0e-17_dp) exit
                end do
                phi14  = (pref_p * inv_4pi) * phi14
                phi14p = (pref_p * inv_4pi) * phi14p
            else if (wave%is_degen .or. abs(diff_z) < 1.0e-4_dp * max(abs(z_sq(1)), abs(z_sq(2)))) then
                ! Limite degenerado ou quase-degenerado (expansao em torno de z_m)
                zm  = 0.5_dp * (z1 + z2)
                dz  = 0.5_dp * (z2 - z1)
                dz2 = dz * dz
                w_m = zm * r
                if (real(w_m, kind=dp) < 700.0_dp) then
                    ezm = exp(-w_m)
                else
                    ezm = CZERO
                end if

                h1  = zm * (r * r) * ezm
                h3  = (-2.0_dp + w_m) * (r**3) * ezm
                h5  = (-4.0_dp + w_m) * (r**5) * ezm
                phi14 = (pref_p / (EIGHT_PI * zm * r * r)) * &
                        (h1 + dz2 * h3 / 6.0_dp + dz2 * dz2 * h5 / 120.0_dp)

                dh1 = -zm * zm * ezm
                dh3 = (-2.0_dp + 4.0_dp * w_m - w_m * w_m) * ezm
                dh5 = (-12.0_dp + 8.0_dp * w_m - w_m * w_m) * (r * r) * ezm
                phi14p = (pref_p / (EIGHT_PI * zm)) * &
                         (dh1 + dz2 * dh3 / 6.0_dp + dz2 * dz2 * dh5 / 120.0_dp)
            else
                inv_diff = CONE / diff_z
                phi14  =  (pref_p * inv_4pi) * inv_diff * (z_sq(1) * e1(1) - z_sq(2) * e1(2))
                phi14p = -(pref_p * inv_4pi) * inv_diff * (z_sq(1) * z1 * f4(1) - z_sq(2) * z2 * f4(2))
            end if

            phi41  = -s_val * phi14
            phi41p = -s_val * phi14p

            ! Delta_T*_{44} inclui a diferenca de Darcy dinamico e o termo inercial -beta_dyn*U*_{4k}*n_k
            dT44 = -(wave%kappa_dyn * rn * inv_4pi) * (wave%cl(1) * z_sq(1) * e1(1) + &
                                                       wave%cl(2) * z_sq(2) * e1(2)) - &
                    wave%beta_dyn * phi41 * rn
        end if

        ! 2. Montagem do bloco mecanico 3x3 (usa alpha ESTATICO no termo -s*alpha*U*_{j4}*n_i!)
        do i = 1, 3
            do j = 1, 3
                delta_ij = merge(1.0_dp, 0.0_dp, i == j)
                u_star(j, i)    = psi * delta_ij - chi * rd(j) * rd(i)
                tdif_mech(j, i) = dA * (delta_ij * rn + normal(j) * rd(i)) + &
                                  dB * rd(j) * rd(i) * rn + &
                                  (dC - s_val * mat%alpha_b * phi14) * rd(j) * normal(i)
                t_star(j, i)    = cmplx(ts_mech(j, i), 0.0_dp, kind=dp) + tdif_mech(j, i)
            end do
        end do

        ! 3. Montagem dos blocos acoplados (1:3, 4) e (4, 1:3) e bloco hidraulico (4, 4)
        t44      = cmplx(ts_hyd, 0.0_dp, kind=dp) + dT44
        tdif_hyd = dT44

        u_star(4, 4) = u44
        t_star(4, 4) = t44

        do j = 1, 3
            u_star(j, 4) = phi14 * rd(j)
            ! T*_{j4} = -kappa_tilde(s) * d(U*_{j4})/dn - beta_dyn(s) * U*_{jk} * n_k
            t_star(j, 4) = -(wave%kappa_dyn * phi14 * inv_r) * (normal(j) - rd(j) * rn) - &
                            wave%kappa_dyn * phi14p * rd(j) * rn - &
                            wave%beta_dyn * (psi * normal(j) - chi * rd(j) * rn)

            u_star(4, j) = phi41 * rd(j)
            ! T*_{4j} = sigma'_{jk}(U*_{4,.}) * n_k - s * alpha * U*_{44} * n_j
            t_star(4, j) = (mat%xlame * (phi41p + 2.0_dp * phi41 * inv_r) + &
                            2.0_dp * mat%ge * phi41 * inv_r - &
                            s_val * mat%alpha_b * u44) * normal(j) + &
                           2.0_dp * mat%ge * (phi41p - phi41 * inv_r) * rd(j) * rn
        end do
    end subroutine fundamental_solution_3d

    !---------------------------------------------------------------------------
    ! 5.6 Integracao regular (fora do elemento) com quadratura pre-calculada
    !     6x6 (quad9) / 4x4 (tri6) no campo distante e comutacao automatica
    !     para quadratura 12x12 na vizinhanca quase-singular (d <= 3 * R_elem).
    !---------------------------------------------------------------------------
    pure subroutine integrate_off_diagonal_element(xi, ncone, eg, mat, wave, &
                                                   hw, gw, hs_mech, hs_hyd)
        real(dp),                intent(in)  :: xi(3)
        integer,                 intent(in)  :: ncone
        type(elem_gauss_data_t), intent(in)  :: eg
        type(poro_material_t),   intent(in)  :: mat
        type(poro_wave_t),       intent(in)  :: wave
        complex(dp),             intent(out) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        complex(dp),             intent(out) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp),                intent(out) :: hs_mech(3, 3, MAX_ELEM_NODES)
        real(dp),                intent(out) :: hs_hyd(MAX_ELEM_NODES)

        integer     :: gp, k, i, j
        real(dp)    :: dvec(3), dist2, n_wjac, xi1, xi2, tri_jac, jacobian, w_gp
        real(dp)    :: x_gp(3), normal(3), ts_mech(3, 3), ts_hyd
        real(dp)    :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)
        complex(dp) :: u_star(NDOF_NODE, NDOF_NODE), t_star(NDOF_NODE, NDOF_NODE)
        complex(dp) :: tdif_mech(3, 3), tdif_hyd

        hw      = CZERO
        gw      = CZERO
        hs_mech = 0.0_dp
        hs_hyd  = 0.0_dp

        dvec  = xi - eg%centroid
        dist2 = dot_product(dvec, dvec)

        if (dist2 > 9.0_dp * eg%radius_sq) then
            ! Campo distante: quadratura pre-calculada (6x6 quad9 / 4x4 tri6)
            do gp = 1, eg%n_gp
                call fundamental_solution_3d(xi, eg%xg(:, gp), eg%normal(:, gp), mat, wave, &
                                             u_star, t_star, ts_mech, ts_hyd, tdif_mech, tdif_hyd)
                do k = 1, ncone
                    n_wjac           = eg%shape_fn(k, gp) * eg%weight_jac(gp)
                    gw(:, :, k)      = gw(:, :, k)      + u_star  * n_wjac
                    hw(:, :, k)      = hw(:, :, k)      + t_star  * n_wjac
                    hs_mech(:, :, k) = hs_mech(:, :, k) + ts_mech * n_wjac
                    hs_hyd(k)        = hs_hyd(k)        + ts_hyd  * n_wjac
                end do
            end do
        else
            ! Vizinhanca quase-singular (d <= 3 * R_elem): quadratura refinada 12x12
            do i = 1, N_NEAR_GL
                do j = 1, N_NEAR_GL
                    if (ncone == 9) then
                        xi1     = GAUSS_NEAR_PTS(i)
                        xi2     = GAUSS_NEAR_PTS(j)
                        tri_jac = 1.0_dp
                    else
                        xi1     = 0.5_dp  * (1.0_dp + GAUSS_NEAR_PTS(i))
                        xi2     = 0.25_dp * (1.0_dp - GAUSS_NEAR_PTS(i)) * (1.0_dp + GAUSS_NEAR_PTS(j))
                        tri_jac = 0.125_dp * (1.0_dp - GAUSS_NEAR_PTS(i))
                    end if

                    call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                    call surface_point_and_normal(ncone, eg%elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                                  x_gp, normal, jacobian)
                    call fundamental_solution_3d(xi, x_gp, normal, mat, wave, &
                                                 u_star, t_star, ts_mech, ts_hyd, tdif_mech, tdif_hyd)

                    w_gp = GAUSS_NEAR_WTS(i) * GAUSS_NEAR_WTS(j) * tri_jac * jacobian
                    do k = 1, ncone
                        n_wjac           = N_val(k) * w_gp
                        gw(:, :, k)      = gw(:, :, k)      + u_star  * n_wjac
                        hw(:, :, k)      = hw(:, :, k)      + t_star  * n_wjac
                        hs_mech(:, :, k) = hs_mech(:, :, k) + ts_mech * n_wjac
                        hs_hyd(k)        = hs_hyd(k)        + ts_hyd  * n_wjac
                    end do
                end do
            end do
        end if
    end subroutine integrate_off_diagonal_element

    !---------------------------------------------------------------------------
    ! 5.7 Integracao polar de Lachat-Watson (8x8) sobre um subtriangulo no
    !     espaco natural (xi1, xi2) com primeiro vertice no no singular:
    !       - Inclui subdivisao radial adaptativa automatica em subpaineis
    !         geometricos quando max_l |zeta_l| * L_sub > 4.0, garantindo alta
    !         precisao mesmo na camada limite difusiva estreita da onda P_2.
    !       - Todos os 16 termos de U* e os blocos acoplados T*_{1:3,4} e
    !         T*_{4,1:3} sao no maximo O(1/r): integrados p/ todo k (inclusive
    !         k == local_node, sem termos livres fora da diagonal!).
    !       - Para k == local_node nos blocos fortemente singulares (1:3,1:3) e
    !         (4,4), acumula apenas as diferencas regulares Delta_T* = O(1) em
    !         hdif_mech e hdif_hyd; a parcela estatica e reconstruida exatamente
    !         via -sum(hs_mech) e -sum(hs_hyd) na montagem global!
    !---------------------------------------------------------------------------
    pure subroutine integrate_polar_subtriangle(xi, local_node, ncone, elem_xyz, mat, wave, &
                                                area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                hdif_mech, hdif_hyd)
        real(dp),              intent(in)    :: xi(3)
        integer,               intent(in)    :: local_node, ncone
        real(dp),              intent(in)    :: elem_xyz(3, MAX_ELEM_NODES)
        type(poro_material_t), intent(in)    :: mat
        type(poro_wave_t),     intent(in)    :: wave
        real(dp),              intent(in)    :: area_xi, v1(3), v2(3)
        complex(dp),           intent(inout) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        complex(dp),           intent(inout) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp),              intent(inout) :: hs_mech(3, 3, MAX_ELEM_NODES)
        real(dp),              intent(inout) :: hs_hyd(MAX_ELEM_NODES)
        complex(dp),           intent(inout) :: hdif_mech(3, 3)
        complex(dp),           intent(inout) :: hdif_hyd

        integer,  parameter :: MAX_RAD_PANELS = 6
        integer     :: i, j, k, d, ip, n_panels
        real(dp)    :: s1, s2, xi1, xi2, jacobian, polar_weight, weight_k
        real(dp)    :: s_a, s_b, s_bl, s_cur, s_edges(MAX_RAD_PANELS + 1)
        real(dp)    :: l_sub, z_span, x_v2(3), x_v3(3)
        real(dp)    :: x_gp(3), normal(3), ts_mech(3, 3), ts_hyd
        real(dp)    :: N_val(MAX_ELEM_NODES), dN_dxi1(MAX_ELEM_NODES), dN_dxi2(MAX_ELEM_NODES)
        complex(dp) :: u_star(NDOF_NODE, NDOF_NODE), t_star(NDOF_NODE, NDOF_NODE)
        complex(dp) :: tdif_mech(3, 3), tdif_hyd

        ! Subdivisao radial adaptativa caso exista camada limite estreita (onda lenta P2)
        n_panels   = 1
        s_edges(1) = 0.0_dp
        s_edges(2) = 1.0_dp

        if (.not. wave%is_static) then
            call eval_shape_functions(ncone, v1(2), v2(2), N_val, dN_dxi1, dN_dxi2)
            do d = 1, 3
                x_v2(d) = sum(N_val(1:ncone) * elem_xyz(d, 1:ncone))
            end do
            call eval_shape_functions(ncone, v1(3), v2(3), N_val, dN_dxi1, dN_dxi2)
            do d = 1, 3
                x_v3(d) = sum(N_val(1:ncone) * elem_xyz(d, 1:ncone))
            end do
            l_sub  = max(norm2(x_v2 - xi), norm2(x_v3 - xi))
            z_span = maxval(abs(wave%zeta_wave)) * l_sub

            if (z_span > 4.0_dp) then
                s_bl       = min(0.25_dp, 4.0_dp / z_span)
                s_cur      = s_bl
                n_panels   = 0
                s_edges(1) = 0.0_dp
                do while (s_cur < 0.75_dp .and. n_panels < MAX_RAD_PANELS - 1)
                    n_panels = n_panels + 1
                    s_edges(n_panels + 1) = s_cur
                    s_cur = s_cur * 4.0_dp
                end do
                n_panels = n_panels + 1
                s_edges(n_panels + 1) = 1.0_dp
            end if
        end if

        do ip = 1, n_panels
            s_a = s_edges(ip)
            s_b = s_edges(ip + 1)
            do i = 1, N_POLAR_GL
                s1 = 0.5_dp * ((s_b - s_a) * GAUSS_POLAR_PTS(i) + (s_b + s_a))
                do j = 1, N_POLAR_GL
                    s2 = 0.5_dp * (GAUSS_POLAR_PTS(j) + 1.0_dp)

                    xi1 = (1.0_dp - s1) * v1(1) + s1 * (1.0_dp - s2) * v1(2) + s1 * s2 * v1(3)
                    xi2 = (1.0_dp - s1) * v2(1) + s1 * (1.0_dp - s2) * v2(2) + s1 * s2 * v2(3)

                    call eval_shape_functions(ncone, xi1, xi2, N_val, dN_dxi1, dN_dxi2)
                    call surface_point_and_normal(ncone, elem_xyz, N_val, dN_dxi1, dN_dxi2, &
                                                  x_gp, normal, jacobian)
                    call fundamental_solution_3d(xi, x_gp, normal, mat, wave, &
                                                 u_star, t_star, ts_mech, ts_hyd, tdif_mech, tdif_hyd)

                    polar_weight = jacobian * area_xi * s1 * 0.5_dp * (s_b - s_a) * &
                                   GAUSS_POLAR_WTS(i) * GAUSS_POLAR_WTS(j)

                    do k = 1, ncone
                        weight_k = N_val(k) * polar_weight

                        ! Todos os 16 termos de U* sao no maximo O(1/r)
                        gw(:, :, k) = gw(:, :, k) + u_star * weight_k

                        ! Blocos acoplados T*_{1:3,4} e T*_{4,1:3} sao no maximo O(1/r)
                        hw(1:3, 4, k) = hw(1:3, 4, k) + t_star(1:3, 4) * weight_k
                        hw(4, 1:3, k) = hw(4, 1:3, k) + t_star(4, 1:3) * weight_k

                        if (k /= local_node) then
                            hw(1:3, 1:3, k)  = hw(1:3, 1:3, k)  + t_star(1:3, 1:3) * weight_k
                            hw(4, 4, k)      = hw(4, 4, k)      + t_star(4, 4)     * weight_k
                            hs_mech(:, :, k) = hs_mech(:, :, k) + ts_mech          * weight_k
                            hs_hyd(k)        = hs_hyd(k)        + ts_hyd           * weight_k
                        else
                            hdif_mech = hdif_mech + tdif_mech * weight_k
                            hdif_hyd  = hdif_hyd  + tdif_hyd  * weight_k
                        end if
                    end do
                end do
            end do
        end do
    end subroutine integrate_polar_subtriangle

    !---------------------------------------------------------------------------
    ! 5.8 Integracao singular sobre um elemento que contem o no de colocacao na
    !     posicao local 'local_node' (1..ncone) via subdivisao em subtriangulos
    !     polares de Lachat-Watson (quad9 e tri6).
    !---------------------------------------------------------------------------
    pure subroutine integrate_singular_element(local_node, ncone, elem_xyz, mat, wave, &
                                               hw, gw, hs_mech, hs_hyd, hdif_mech, hdif_hyd)
        integer,               intent(in)  :: local_node, ncone
        real(dp),              intent(in)  :: elem_xyz(3, MAX_ELEM_NODES)
        type(poro_material_t), intent(in)  :: mat
        type(poro_wave_t),     intent(in)  :: wave
        complex(dp),           intent(out) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        complex(dp),           intent(out) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        real(dp),              intent(out) :: hs_mech(3, 3, MAX_ELEM_NODES)
        real(dp),              intent(out) :: hs_hyd(MAX_ELEM_NODES)
        complex(dp),           intent(out) :: hdif_mech(3, 3)
        complex(dp),           intent(out) :: hdif_hyd

        real(dp), parameter :: QUAD_XI1(9) = [ &
            -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp, -1.0_dp, -1.0_dp,  0.0_dp ]
        real(dp), parameter :: QUAD_XI2(9) = [ &
            -1.0_dp, -1.0_dp, -1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp,  1.0_dp,  0.0_dp,  0.0_dp ]

        real(dp), parameter :: TRI_XI1(6) = [ 1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp ]
        real(dp), parameter :: TRI_XI2(6) = [ 0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp ]

        real(dp) :: cyc_xi1(15), cyc_xi2(15)
        real(dp) :: xi_colloc(3), v1(3), v2(3), area_xi
        integer  :: k, m

        hw        = CZERO
        gw        = CZERO
        hs_mech   = 0.0_dp
        hs_hyd    = 0.0_dp
        hdif_mech = CZERO
        hdif_hyd  = CZERO

        xi_colloc = elem_xyz(:, local_node)

        if (ncone == 9) then
            cyc_xi1(1:8)  = QUAD_XI1(1:8)
            cyc_xi1(9:15) = QUAD_XI1(1:7)
            cyc_xi2(1:8)  = QUAD_XI2(1:8)
            cyc_xi2(9:15) = QUAD_XI2(1:7)

            v1(1) = QUAD_XI1(local_node)
            v2(1) = QUAD_XI2(local_node)

            select case (local_node)
            case (1, 3, 5, 7)
                area_xi = 2.0_dp
                do k = 1, 2
                    m     = 2 * k
                    v1(2) = cyc_xi1(local_node + m)
                    v2(2) = cyc_xi2(local_node + m)
                    v1(3) = cyc_xi1(local_node + m + 2)
                    v2(3) = cyc_xi2(local_node + m + 2)
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, mat, wave, &
                                                     area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                     hdif_mech, hdif_hyd)
                end do

            case (2, 4, 6, 8)
                do k = 1, 3
                    m       = 2 * k - 1
                    v1(2)   = cyc_xi1(local_node + m)
                    v2(2)   = cyc_xi2(local_node + m)
                    v1(3)   = cyc_xi1(local_node + m + 2)
                    v2(3)   = cyc_xi2(local_node + m + 2)
                    area_xi = 0.5_dp * ( v1(2)*v2(3) + v1(1)*v2(2) + v1(3)*v2(1) &
                                       - v1(2)*v2(1) - v1(3)*v2(2) - v1(1)*v2(3) )
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, mat, wave, &
                                                     area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                     hdif_mech, hdif_hyd)
                end do

            case (9)
                area_xi = 1.0_dp
                do k = 1, 4
                    m     = 2 * k - 1
                    v1(2) = cyc_xi1(m)
                    v2(2) = cyc_xi2(m)
                    v1(3) = cyc_xi1(m + 2)
                    v2(3) = cyc_xi2(m + 2)
                    call integrate_polar_subtriangle(xi_colloc, local_node, 9, elem_xyz, mat, wave, &
                                                     area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                     hdif_mech, hdif_hyd)
                end do
            end select

        else
            v1(1) = TRI_XI1(local_node)
            v2(1) = TRI_XI2(local_node)

            select case (local_node)
            case (1)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
            case (2)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
            case (3)
                area_xi = 0.5_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
            case (4)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
            case (5)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(3), TRI_XI1(1)]
                v2(2:3) = [TRI_XI2(3), TRI_XI2(1)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
            case (6)
                area_xi = 0.25_dp
                v1(2:3) = [TRI_XI1(1), TRI_XI1(2)]
                v2(2:3) = [TRI_XI2(1), TRI_XI2(2)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
                v1(2:3) = [TRI_XI1(2), TRI_XI1(3)]
                v2(2:3) = [TRI_XI2(2), TRI_XI2(3)]
                call integrate_polar_subtriangle(xi_colloc, local_node, 6, elem_xyz, mat, wave, &
                                                 area_xi, v1, v2, hw, gw, hs_mech, hs_hyd, &
                                                 hdif_mech, hdif_hyd)
            end select
        end if
    end subroutine integrate_singular_element

    !---------------------------------------------------------------------------
    ! 5.9 Montagem paralela (OpenMP) das matrizes globais H (4*np x 4*np) e
    !     G (4*np x 36 x ne) com regularizacao diagonal indireta por subtracao
    !     dos nucleos estaticos 3D de Kelvin e Laplace.
    !---------------------------------------------------------------------------
    subroutine assemble_gh_matrices(prob, elem_gauss, wave, h_mat, g_mat)
        type(poro_problem_t),    intent(in)  :: prob
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        type(poro_wave_t),       intent(in)  :: wave
        complex(dp),             intent(out) :: h_mat(:, :)
        complex(dp),             intent(out) :: g_mat(:, :, :)

        integer     :: ndof, in_node, ie, k, ncone, local_node, global_node
        integer     :: row0, col0, col_i, d, j
        real(dp)    :: xi(3), hs_mech(3, 3, MAX_ELEM_NODES), hs_hyd(MAX_ELEM_NODES)
        real(dp)    :: diag_stat_mech(3, 3), diag_stat_hyd, hs_hyd_node1
        complex(dp) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        complex(dp) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        complex(dp) :: hdif_mech(3, 3), hdif_hyd
        complex(dp), allocatable :: h_rows(:, :)

        ndof         = NDOF_NODE * prob%np
        h_mat        = CZERO
        g_mat        = CZERO
        hs_hyd_node1 = 0.0_dp

        !$omp parallel default(none) &
        !$omp shared(prob, elem_gauss, wave, h_mat, g_mat, ndof) &
        !$omp private(in_node, ie, k, ncone, local_node, global_node, &
        !$omp         row0, col0, col_i, d, j, xi, hs_mech, hs_hyd, &
        !$omp         diag_stat_mech, diag_stat_hyd, hw, gw, hdif_mech, hdif_hyd, h_rows) &
        !$omp reduction(+:hs_hyd_node1)
        allocate(h_rows(NDOF_NODE, ndof))

        !$omp do schedule(dynamic)
        do in_node = 1, prob%np
            xi             = [prob%x(in_node), prob%y(in_node), prob%z(in_node)]
            row0           = NDOF_NODE * (in_node - 1)
            col_i          = row0
            h_rows         = CZERO
            diag_stat_mech = 0.0_dp
            diag_stat_hyd  = 0.0_dp

            do ie = 1, prob%ne
                ncone = prob%nconec(ie)

                local_node = 0
                do k = 1, ncone
                    if (prob%conec(k, ie) == in_node) then
                        local_node = k
                        exit
                    end if
                end do

                if (local_node > 0) then
                    call integrate_singular_element(local_node, ncone, elem_gauss(ie)%elem_xyz, &
                                                    prob%mat, wave, hw, gw, hs_mech, hs_hyd, &
                                                    hdif_mech, hdif_hyd)
                else
                    call integrate_off_diagonal_element(xi, ncone, elem_gauss(ie), &
                                                        prob%mat, wave, hw, gw, hs_mech, hs_hyd)
                    hdif_mech = CZERO
                    hdif_hyd  = CZERO
                end if

                ! Armazena coeficientes de influencia [G] por no local do elemento
                do k = 1, ncone
                    col0 = NDOF_NODE * (k - 1)
                    g_mat(row0 + 1 : row0 + NDOF_NODE, col0 + 1 : col0 + NDOF_NODE, ie) = gw(:, :, k)
                end do

                ! Acumula coeficientes de influencia [H] e soma estatica de regularizacao
                do k = 1, ncone
                    global_node = prob%conec(k, ie)
                    col0        = NDOF_NODE * (global_node - 1)

                    ! Blocos acoplados (1:3,4) e (4,1:3) acumulados SEMPRE (inclusive i == j)
                    h_rows(1:3, col0 + 4)          = h_rows(1:3, col0 + 4)          + hw(1:3, 4, k)
                    h_rows(4, col0 + 1 : col0 + 3) = h_rows(4, col0 + 1 : col0 + 3) + hw(4, 1:3, k)

                    if (global_node /= in_node) then
                        h_rows(1:3, col0 + 1 : col0 + 3) = &
                            h_rows(1:3, col0 + 1 : col0 + 3) + hw(1:3, 1:3, k)
                        h_rows(4, col0 + 4) = h_rows(4, col0 + 4) + hw(4, 4, k)

                        diag_stat_mech = diag_stat_mech - hs_mech(:, :, k)
                        diag_stat_hyd  = diag_stat_hyd  - hs_hyd(k)
                    else
                        ! Parcela dinamica regularizada (T* - T_estatico*) sobre o proprio no
                        h_rows(1:3, col_i + 1 : col_i + 3) = &
                            h_rows(1:3, col_i + 1 : col_i + 3) + hdif_mech
                        h_rows(4, col_i + 4) = h_rows(4, col_i + 4) + hdif_hyd
                    end if
                end do
            end do

            ! Soma a parcela estatica -sum_{j /= i} H_estatico(i, j) na diagonal (inclui c(xi))
            h_rows(1:3, col_i + 1 : col_i + 3) = &
                h_rows(1:3, col_i + 1 : col_i + 3) + cmplx(diag_stat_mech, 0.0_dp, kind=dp)
            h_rows(4, col_i + 4) = h_rows(4, col_i + 4) + cmplx(diag_stat_hyd, 0.0_dp, kind=dp)

            if (in_node == 1) hs_hyd_node1 = diag_stat_hyd

            do d = 1, NDOF_NODE
                do j = 1, ndof
                    h_mat(row0 + d, j) = h_rows(d, j)
                end do
            end do
        end do
        !$omp end do

        deallocate(h_rows)
        !$omp end parallel

        ! Correcao (+I na diagonal) caso o dominio seja externo ilimitado
        if (hs_hyd_node1 < 0.0_dp) then
            do j = 1, ndof
                h_mat(j, j) = h_mat(j, j) + CONE
            end do
        end if
    end subroutine assemble_gh_matrices

    !---------------------------------------------------------------------------
    ! 5.10 Aplicacao das condicoes de contorno (kode = 0 primaria, 1 secundaria)
    !      escalonando colunas de tracao incognita por G e de fluxo por kappa.
    !---------------------------------------------------------------------------
    subroutine apply_boundary_conditions(prob, h_mat, g_mat, a_mat, rhs_vec)
        type(poro_problem_t), intent(in)  :: prob
        complex(dp),          intent(in)  :: h_mat(:, :)
        complex(dp),          intent(in)  :: g_mat(:, :, :)
        complex(dp),          intent(out) :: a_mat(:, :)
        complex(dp),          intent(out) :: rhs_vec(:)

        logical,     allocatable :: is_u_prescribed(:, :)
        complex(dp), allocatable :: u_prescribed(:, :)
        real(dp) :: scale_sec(NDOF_NODE)
        integer  :: ie, k, j, d, ncone, col_a, col_g

        allocate(is_u_prescribed(NDOF_NODE, prob%np))
        allocate(u_prescribed(NDOF_NODE, prob%np))

        is_u_prescribed = .false.
        u_prescribed    = CZERO
        a_mat           = CZERO
        rhs_vec         = CZERO

        scale_sec(1:3) = prob%mat%ge
        scale_sec(4)   = prob%mat%kappa

        ! Passo 1: Identifica nos com variavel primaria prescrita em cada GDL
        do ie = 1, prob%ne
            ncone = prob%nconec(ie)
            do d = 1, NDOF_NODE
                if (prob%kode(d, ie) < 0 .or. prob%kode(d, ie) > 1) then
                    write(stderr, '(A,I0,A,I0,A,I0)') &
                        'ERRO: Codigo kode invalido no elemento ', ie, ', GDL ', d, ': ', prob%kode(d, ie)
                    error stop 1
                else if (prob%kode(d, ie) == 0) then
                    do k = 1, ncone
                        j = prob%conec(k, ie)
                        is_u_prescribed(d, j) = .true.
                        u_prescribed(d, j)    = prob%bc(d, k, ie)
                    end do
                end if
            end do
        end do

        ! Passo 2: Distribui colunas de [H]{u} entre [A] e {f}
        do j = 1, prob%np
            do d = 1, NDOF_NODE
                col_a = NDOF_NODE * (j - 1) + d
                if (is_u_prescribed(d, j)) then
                    rhs_vec(:) = rhs_vec(:) - h_mat(:, col_a) * u_prescribed(d, j)
                else
                    a_mat(:, col_a) = a_mat(:, col_a) + h_mat(:, col_a)
                end if
            end do
        end do

        ! Passo 3: Distribui colunas de [G]{t} entre [A] e {f}
        do ie = 1, prob%ne
            ncone = prob%nconec(ie)
            do d = 1, NDOF_NODE
                if (prob%kode(d, ie) == 0) then
                    do k = 1, ncone
                        j     = prob%conec(k, ie)
                        col_a = NDOF_NODE * (j - 1) + d
                        col_g = NDOF_NODE * (k - 1) + d
                        a_mat(:, col_a) = a_mat(:, col_a) - g_mat(:, col_g, ie) * scale_sec(d)
                    end do
                else
                    do k = 1, ncone
                        col_g      = NDOF_NODE * (k - 1) + d
                        rhs_vec(:) = rhs_vec(:) + g_mat(:, col_g, ie) * prob%bc(d, k, ie)
                    end do
                end if
            end do
        end do

        deallocate(is_u_prescribed, u_prescribed)
    end subroutine apply_boundary_conditions

    !---------------------------------------------------------------------------
    ! 5.11 Recuperacao de tensoes poroelasticas complexas TOTAIS e EFETIVAS no
    !      contorno via Traction-Recovery 3D de Biot (S_xx, S_yy, S_zz, S_xy,
    !      S_yz, S_zx; com sigma'_{ij} = sigma_{ij} + alpha * p * delta_{ij}).
    !---------------------------------------------------------------------------
    pure subroutine boundary_stresses_elem_complex(prob, ie, u_node, p_node, t_elem, &
                                                   sig_tot_elem, sig_eff_elem)
        type(poro_problem_t), intent(in)  :: prob
        integer,              intent(in)  :: ie
        complex(dp),          intent(in)  :: u_node(:, :)
        complex(dp),          intent(in)  :: p_node(:)
        complex(dp),          intent(in)  :: t_elem(:, :, :)
        complex(dp),          intent(out) :: sig_tot_elem(6, MAX_ELEM_NODES)
        complex(dp),          intent(out) :: sig_eff_elem(6, MAX_ELEM_NODES)

        integer     :: ncone, k, a, ik
        real(dp)    :: coords(3, MAX_ELEM_NODES)
        real(dp)    :: gi1(MAX_ELEM_NODES), gi2(MAX_ELEM_NODES), g1, g2
        real(dp)    :: ff(MAX_ELEM_NODES), fd1(MAX_ELEM_NODES), fd2(MAX_ELEM_NODES)
        real(dp)    :: L_mat(3, 3), CL_mat(2, 2), v1, v2
        real(dp)    :: dN_dx1(MAX_ELEM_NODES), dN_dx2(MAX_ELEM_NODES)
        real(dp)    :: c_eps, c_nu, c_sig3, c_p
        complex(dp) :: u_elem(3, MAX_ELEM_NODES), t_el(3, MAX_ELEM_NODES), p_elem(MAX_ELEM_NODES)
        complex(dp) :: u_loc(3, MAX_ELEM_NODES), t_loc(3)
        complex(dp) :: u1_1, u2_2, u1_2, u2_1, eps11, eps22, eps12, p_k, ap_k
        complex(dp) :: S_loc(3, 3), S_glob(3, 3), L_c(3, 3)

        ncone        = prob%nconec(ie)
        sig_tot_elem = CZERO
        sig_eff_elem = CZERO
        coords       = 0.0_dp
        u_elem       = CZERO
        t_el         = CZERO
        p_elem       = CZERO

        do a = 1, ncone
            ik           = prob%conec(a, ie)
            coords(1, a) = prob%x(ik)
            coords(2, a) = prob%y(ik)
            coords(3, a) = prob%z(ik)
            u_elem(:, a) = u_node(:, ik)
            p_elem(a)    = p_node(ik)
            t_el(:, a)   = t_elem(:, a, ie)
        end do

        if (ncone == 9) then
            gi1 = [-1.0_dp,  0.0_dp,  1.0_dp,  1.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, -1.0_dp, 0.0_dp]
            gi2 = [-1.0_dp, -1.0_dp, -1.0_dp,  0.0_dp, 1.0_dp, 1.0_dp,  1.0_dp,  0.0_dp, 0.0_dp]
        else
            gi1      = 0.0_dp
            gi2      = 0.0_dp
            gi1(1:6) = [1.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.0_dp, 0.5_dp]
            gi2(1:6) = [0.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.0_dp]
        end if

        c_eps  = 2.0_dp * prob%mat%ge / (1.0_dp - prob%mat%nu)
        c_nu   = 2.0_dp * prob%mat%ge * prob%mat%nu / (1.0_dp - prob%mat%nu)
        c_sig3 = prob%mat%nu / (1.0_dp - prob%mat%nu)
        c_p    = 2.0_dp * prob%mat%ge * prob%mat%beta_p

        do k = 1, ncone
            g1 = gi1(k)
            g2 = gi2(k)

            call eval_shape_functions(ncone, g1, g2, ff, fd1, fd2)
            call axes_cos_lagrange(ncone, fd1, fd2, coords, L_mat, CL_mat, v1, v2)

            do a = 1, ncone
                dN_dx1(a) = CL_mat(1, 1) * fd1(a) + CL_mat(2, 1) * fd2(a)
                dN_dx2(a) = CL_mat(1, 2) * fd1(a) + CL_mat(2, 2) * fd2(a)
            end do

            do a = 1, ncone
                u_loc(1, a) = sum(L_mat(1, :) * u_elem(:, a))
                u_loc(2, a) = sum(L_mat(2, :) * u_elem(:, a))
                u_loc(3, a) = sum(L_mat(3, :) * u_elem(:, a))
            end do

            u1_1 = CZERO; u2_2 = CZERO; u1_2 = CZERO; u2_1 = CZERO
            do a = 1, ncone
                u1_1 = u1_1 + dN_dx1(a) * u_loc(1, a)
                u2_2 = u2_2 + dN_dx2(a) * u_loc(2, a)
                u1_2 = u1_2 + dN_dx2(a) * u_loc(1, a)
                u2_1 = u2_1 + dN_dx1(a) * u_loc(2, a)
            end do

            eps11 = u1_1
            eps22 = u2_2
            eps12 = 0.5_dp * (u1_2 + u2_1)
            p_k   = p_elem(k)
            ap_k  = prob%mat%alpha_b * p_k

            t_loc(1) = sum(L_mat(1, :) * t_el(:, k))
            t_loc(2) = sum(L_mat(2, :) * t_el(:, k))
            t_loc(3) = sum(L_mat(3, :) * t_el(:, k))

            S_loc(1, 3) = t_loc(1); S_loc(3, 1) = t_loc(1)
            S_loc(2, 3) = t_loc(2); S_loc(3, 2) = t_loc(2)
            S_loc(3, 3) = t_loc(3)

            S_loc(1, 1) = c_eps * eps11 + c_nu * eps22 + c_sig3 * S_loc(3, 3) - c_p * p_k
            S_loc(2, 2) = c_eps * eps22 + c_nu * eps11 + c_sig3 * S_loc(3, 3) - c_p * p_k
            S_loc(1, 2) = 2.0_dp * prob%mat%ge * eps12
            S_loc(2, 1) = S_loc(1, 2)

            L_c    = cmplx(L_mat, 0.0_dp, kind=dp)
            S_glob = matmul(transpose(L_c), matmul(S_loc, L_c))

            sig_tot_elem(1, k) = S_glob(1, 1)
            sig_tot_elem(2, k) = S_glob(2, 2)
            sig_tot_elem(3, k) = S_glob(3, 3)
            sig_tot_elem(4, k) = 0.5_dp * (S_glob(1, 2) + S_glob(2, 1))
            sig_tot_elem(5, k) = 0.5_dp * (S_glob(2, 3) + S_glob(3, 2))
            sig_tot_elem(6, k) = 0.5_dp * (S_glob(3, 1) + S_glob(1, 3))

            ! Tensoes efetivas de Biot: sigma'_{ij} = sigma_{ij} + alpha * p * delta_{ij}
            sig_eff_elem(1:3, k) = sig_tot_elem(1:3, k) + ap_k
            sig_eff_elem(4:6, k) = sig_tot_elem(4:6, k)
        end do
    end subroutine boundary_stresses_elem_complex

    subroutine compute_boundary_stresses_complex(prob, u_node, p_node, t_elem, &
                                                 sigma_elem, sigma_node, &
                                                 sigma_eff_elem, sigma_eff_node)
        type(poro_problem_t), intent(in)  :: prob
        complex(dp),          intent(in)  :: u_node(:, :)
        complex(dp),          intent(in)  :: p_node(:)
        complex(dp),          intent(in)  :: t_elem(:, :, :)
        complex(dp),          intent(out) :: sigma_elem(:, :, :)
        complex(dp),          intent(out) :: sigma_node(:, :)
        complex(dp),          intent(out) :: sigma_eff_elem(:, :, :)
        complex(dp),          intent(out) :: sigma_eff_node(:, :)

        integer :: ie, k, in_idx, j, n_shared

        sigma_elem     = CZERO
        sigma_node     = CZERO
        sigma_eff_elem = CZERO
        sigma_eff_node = CZERO

        !$omp parallel do default(none) &
        !$omp shared(prob, u_node, p_node, t_elem, sigma_elem, sigma_eff_elem) &
        !$omp private(ie) schedule(dynamic)
        do ie = 1, prob%ne
            call boundary_stresses_elem_complex(prob, ie, u_node, p_node, t_elem, &
                                                sigma_elem(:, :, ie), sigma_eff_elem(:, :, ie))
        end do
        !$omp end parallel do

        do in_idx = 1, prob%np
            n_shared = prob%node_elem_count(in_idx)
            if (n_shared > 0) then
                do j = 1, n_shared
                    ie = prob%node_elements(j, in_idx)
                    do k = 1, prob%nconec(ie)
                        if (prob%conec(k, ie) == in_idx) then
                            sigma_node(:, in_idx)     = sigma_node(:, in_idx)     + sigma_elem(:, k, ie)
                            sigma_eff_node(:, in_idx) = sigma_eff_node(:, in_idx) + sigma_eff_elem(:, k, ie)
                            exit
                        end if
                    end do
                end do
                sigma_node(:, in_idx)     = sigma_node(:, in_idx)     / real(n_shared, dp)
                sigma_eff_node(:, in_idx) = sigma_eff_node(:, in_idx) / real(n_shared, dp)
            end if
        end do
    end subroutine compute_boundary_stresses_complex

    !---------------------------------------------------------------------------
    ! 5.12 Reconstrucao dos campos completos no contorno ([u_1, u_2, u_3, p]
    !      nodais continuos e [t_1, t_2, t_3, q_n] descontinuos por elemento),
    !      avaliacao dos pontos internos pela Identidade Integral 3D e calculo
    !      opcional das tensoes totais e efetivas no contorno (Traction-Recovery).
    !---------------------------------------------------------------------------
    subroutine recover_boundary_and_internal(prob, elem_gauss, wave, sol_vec, &
                                             u_node, p_node, t_elem, qn_elem, &
                                             u_intern, p_intern, &
                                             compute_stress, sigma_elem, sigma_node, &
                                             sigma_eff_elem, sigma_eff_node)
        type(poro_problem_t),    intent(in)  :: prob
        type(elem_gauss_data_t), intent(in)  :: elem_gauss(:)
        type(poro_wave_t),       intent(in)  :: wave
        complex(dp),             intent(in)  :: sol_vec(:)
        complex(dp),             intent(out) :: u_node(:, :)
        complex(dp),             intent(out) :: p_node(:)
        complex(dp),             intent(out) :: t_elem(:, :, :)
        complex(dp),             intent(out) :: qn_elem(:, :)
        complex(dp),             intent(out) :: u_intern(:, :)
        complex(dp),             intent(out) :: p_intern(:)
        logical,                 intent(in)  :: compute_stress
        complex(dp),             intent(out) :: sigma_elem(:, :, :)
        complex(dp),             intent(out) :: sigma_node(:, :)
        complex(dp),             intent(out) :: sigma_eff_elem(:, :, :)
        complex(dp),             intent(out) :: sigma_eff_node(:, :)

        integer     :: j, ie, k, m, d, p, ncone, elem_j
        real(dp)    :: xi(3), hs_mech_dum(3, 3, MAX_ELEM_NODES), hs_hyd_dum(MAX_ELEM_NODES)
        complex(dp) :: hw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        complex(dp) :: gw(NDOF_NODE, NDOF_NODE, MAX_ELEM_NODES)
        complex(dp) :: u_k(NDOF_NODE), t_k(NDOF_NODE), acc(NDOF_NODE)

        t_elem  = CZERO
        qn_elem = CZERO

        ! 1. Inicializa campos primarios com o vetor solucao {x}
        do j = 1, prob%np
            u_node(1, j) = sol_vec(NDOF_NODE * (j - 1) + 1)
            u_node(2, j) = sol_vec(NDOF_NODE * (j - 1) + 2)
            u_node(3, j) = sol_vec(NDOF_NODE * (j - 1) + 3)
            p_node(j)    = sol_vec(NDOF_NODE * (j - 1) + 4)
        end do

        ! 2. Recupera tracoes t_elem e fluxos qn_elem por elemento (desfaz escalonamento)
        do ie = 1, prob%ne
            ncone = prob%nconec(ie)
            do d = 1, 3
                if (prob%kode(d, ie) == 0) then
                    do k = 1, ncone
                        j = prob%conec(k, ie)
                        t_elem(d, k, ie) = sol_vec(NDOF_NODE * (j - 1) + d) * prob%mat%ge
                    end do
                else
                    t_elem(d, 1:ncone, ie) = prob%bc(d, 1:ncone, ie)
                end if
            end do

            if (prob%kode(4, ie) == 0) then
                do k = 1, ncone
                    j = prob%conec(k, ie)
                    qn_elem(k, ie) = sol_vec(NDOF_NODE * (j - 1) + 4) * prob%mat%kappa
                end do
            else
                qn_elem(1:ncone, ie) = prob%bc(4, 1:ncone, ie)
            end if
        end do

        ! 3. Restaura valores prescritos das variaveis primarias nos nos Dirichlet
        do j = 1, prob%np
            do d = 1, NDOF_NODE
                elem_loop: do k = 1, prob%node_elem_count(j)
                    elem_j = prob%node_elements(k, j)
                    if (prob%kode(d, elem_j) == 0) then
                        do m = 1, prob%nconec(elem_j)
                            if (prob%conec(m, elem_j) == j) then
                                if (d <= 3) then
                                    u_node(d, j) = prob%bc(d, m, elem_j)
                                else
                                    p_node(j) = prob%bc(4, m, elem_j)
                                end if
                                exit elem_loop
                            end if
                        end do
                    end if
                end do elem_loop
            end do
        end do

        ! 4. Tensoes totais e efetivas no contorno (Traction-Recovery 3D), se solicitado
        if (compute_stress) then
            call compute_boundary_stresses_complex(prob, u_node, p_node, t_elem, &
                                                   sigma_elem, sigma_node, &
                                                   sigma_eff_elem, sigma_eff_node)
        end if

        ! 5. Avaliacao dos pontos internos via Identidade Integral 3D (c(xi) = 1 em Omega)
        if (prob%ln <= 0) return

        !$omp parallel do default(none) &
        !$omp shared(prob, elem_gauss, wave, u_node, p_node, t_elem, qn_elem, &
        !$omp        u_intern, p_intern) &
        !$omp private(p, xi, acc, ie, ncone, hw, gw, hs_mech_dum, hs_hyd_dum, k, j, u_k, t_k) &
        !$omp schedule(dynamic)
        do p = 1, prob%ln
            xi  = [prob%cx(p), prob%cy(p), prob%cz(p)]
            acc = CZERO

            do ie = 1, prob%ne
                ncone = prob%nconec(ie)
                call integrate_off_diagonal_element(xi, ncone, elem_gauss(ie), &
                                                    prob%mat, wave, hw, gw, &
                                                    hs_mech_dum, hs_hyd_dum)
                do k = 1, ncone
                    j        = prob%conec(k, ie)
                    u_k(1:3) = u_node(:, j)
                    u_k(4)   = p_node(j)
                    t_k(1:3) = t_elem(:, k, ie)
                    t_k(4)   = qn_elem(k, ie)

                    acc = acc + matmul(gw(:, :, k), t_k) - matmul(hw(:, :, k), u_k)
                end do
            end do

            u_intern(:, p) = acc(1:3)
            p_intern(p)    = acc(4)
        end do
        !$omp end parallel do
    end subroutine recover_boundary_and_internal

end module poro_bem_mod


!-------------------------------------------------------------------------------
! MODULO 6: Rotinas de Entrada e Saida de Dados (I/O)
!-------------------------------------------------------------------------------
module poro_io_mod
    use poro_kinds_mod, only: dp, stderr, CZERO, NDOF_NODE, MAX_ELEM_NODES
    use poro_types_mod, only: poro_problem_t, elem_gauss_data_t
    implicit none
    private
    public :: read_and_echo_input, echo_derived_constants, write_frequency_output, &
              write_boundary_history_header, write_boundary_history_row, &
              write_snapshot_tables

contains

    pure function to_upper(str) result(up)
        character(len=*), intent(in) :: str
        character(len=len(str))      :: up
        integer :: i, ic

        up = str
        do i = 1, len(str)
            ic = iachar(str(i:i))
            if (ic >= iachar('a') .and. ic <= iachar('z')) then
                up(i:i) = achar(ic - 32)
            end if
        end do
    end function to_upper

    !---------------------------------------------------------------------------
    ! Le 'poro3d.dat' (dominios FREQ ou LAPLACE) e faz eco em 'saidaPoro3D.dat'
    !---------------------------------------------------------------------------
    subroutine read_and_echo_input(inp, ipr, prob)
        integer,              intent(in)  :: inp, ipr
        type(poro_problem_t), intent(out) :: prob

        integer :: i, ie, j, d, node_id, elem_id, ncone, bc_code, max_adj, ios
        character(len=32) :: mode_raw
        character(len=1), parameter :: dof_lbl(4) = ['X', 'Y', 'Z', 'P']

        write(ipr, '(1X, 79("*"))')

        ! 1. Titulo e modo de dominio ('FREQ' ou 'LAPLACE')
        read(inp, '(A)') prob%title
        write(ipr, '(1X, A)') trim(prob%title)

        read(inp, '(A)') mode_raw
        prob%domain_mode = trim(adjustl(to_upper(mode_raw)))
        if (prob%domain_mode /= 'FREQ' .and. prob%domain_mode /= 'LAPLACE') then
            write(stderr, '(A, A)') 'ERRO: domain_mode invalido (use FREQ ou LAPLACE): ', trim(mode_raw)
            error stop 1
        end if

        ! 2. Dimensoes da malha e 9 propriedades fisicas de Biot
        read(inp, *) prob%np, prob%ne, prob%ln, prob%nfr
        read(inp, *) prob%mat%ge, prob%mat%nu, prob%mat%rhos, prob%mat%rhof, &
                     prob%mat%rhoad, prob%mat%phi, prob%mat%sb, prob%mat%bq, prob%mat%br

        write(ipr, 300) trim(prob%domain_mode), prob%np, prob%ne, prob%ln, prob%nfr, &
                        prob%mat%ge, prob%mat%nu, prob%mat%rhos, prob%mat%rhof, &
                        prob%mat%rhoad, prob%mat%phi, prob%mat%sb, prob%mat%bq, prob%mat%br
300     format(//' DATA (COUPLED 3D BIOT POROELASTODYNAMICS - QUAD9/TRI6)'// &
               2X, 'SPECTRAL DOMAIN MODE                 = ', A / &
               2X, 'NUMBER OF BOUNDARY NODES             =', I6 / &
               2X, 'NUMBER OF BOUNDARY ELEMENTS          =', I6 / &
               2X, 'NUMBER OF INTERNAL POINTS            =', I6 / &
               2X, 'NUMBER OF SPECTRAL POINTS            =', I6 / &
               2X, 'DRAINED SHEAR MODULUS G              =', ES15.7 / &
               2X, 'DRAINED POISSON RATIO nu             =', F12.6 / &
               2X, 'SOLID GRAIN DENSITY rho_s            =', ES15.7 / &
               2X, 'PORE FLUID DENSITY rho_f             =', ES15.7 / &
               2X, 'APPARENT ADDED MASS DENSITY rho_a    =', ES15.7 / &
               2X, 'POROSITY phi                         =', F12.6 / &
               2X, 'BIOT VISCOUS DISSIPATION b           =', ES15.7 / &
               2X, 'BIOT COUPLING CONSTANT Q             =', ES15.7 / &
               2X, 'BIOT FLUID CONSTANT R                =', ES15.7 /)

        ! Alocacao dinamica exata
        allocate(prob%s_list(prob%nfr), prob%afr(prob%nfr))
        allocate(prob%x(prob%np), prob%y(prob%np), prob%z(prob%np))
        allocate(prob%nconec(prob%ne))
        allocate(prob%conec(MAX_ELEM_NODES, prob%ne))
        allocate(prob%kode(NDOF_NODE, prob%ne))
        allocate(prob%bc(NDOF_NODE, MAX_ELEM_NODES, prob%ne))
        allocate(prob%cx(max(1, prob%ln)), prob%cy(max(1, prob%ln)), prob%cz(max(1, prob%ln)))
        allocate(prob%node_elem_count(prob%np))

        prob%conec = 0
        prob%kode  = 0
        prob%bc    = CZERO

        ! 3. Lista de frequencias omega (FREQ) ou parametros complexos s (LAPLACE)
        if (prob%domain_mode == 'FREQ') then
            read(inp, *) (prob%afr(i), i = 1, prob%nfr)
            do i = 1, prob%nfr
                prob%s_list(i) = cmplx(0.0_dp, prob%afr(i), kind=dp)
            end do
            write(ipr, '(/2X, "ANGULAR FREQUENCIES (OMEGA, s = +i*omega)" / 5(2X, ES14.6))') &
                (prob%afr(i), i = 1, prob%nfr)
        else
            read(inp, *) (prob%s_list(i), i = 1, prob%nfr)
            do i = 1, prob%nfr
                prob%afr(i) = abs(prob%s_list(i))
            end do
            write(ipr, '(/2X, "LAPLACE PARAMETERS (s = sigma + i*omega)")')
            do i = 1, prob%nfr
                write(ipr, '(4X, I5, 2X, "(", ES15.7, ",", ES15.7, ")")') &
                    i, real(prob%s_list(i), dp), aimag(prob%s_list(i))
            end do
        end if

        ! 4. Coordenadas dos nos de contorno (1-based)
        write(ipr, '(//2X, "BOUNDARY NODES COORDINATES"//4X, &
                     &"NODE", 12X, "X", 18X, "Y", 18X, "Z"/)')
        do i = 1, prob%np
            read(inp, *) node_id, prob%x(node_id), prob%y(node_id), prob%z(node_id)
        end do
        do i = 1, prob%np
            write(ipr, '(3X, I5, 3(4X, ES15.7))') i, prob%x(i), prob%y(i), prob%z(i)
        end do

        ! 5. Conectividades dos elementos (quad9 ou tri6)
        write(ipr, '(//2X, "ELEMENT CONNECTIVITIES"//2X, &
                     &"ELEMENT", 1X, "NO.CON.", 24X, "NODES"/)')
        do i = 1, prob%ne
            read(inp, *) elem_id, ncone, (prob%conec(j, elem_id), j = 1, ncone)
            if (ncone /= 9 .and. ncone /= 6) then
                write(stderr, '(A,I0,A,I0)') 'ERRO: ncone nao suportado (use 6 ou 9) no elem ', elem_id, ': ', ncone
                error stop 2
            end if
            prob%nconec(elem_id) = ncone
            write(ipr, '(3X, I5, 4X, I2, 2X, 9(2X, I5))') &
                elem_id, ncone, (prob%conec(j, elem_id), j = 1, ncone)
        end do

        ! 6. Condicoes de contorno complexas por elemento (4 linhas: X, Y, Z, P)
        write(ipr, '(//2X, "BOUNDARY CONDITIONS (0=PRIMARY u/p, 1=SECONDARY t/q_n)"// &
                     &1X, "ELEM", 2X, "DOF", 1X, "CODE", 10X, "NODE-1 VALUE"/)')
        do i = 1, prob%ne
            do d = 1, NDOF_NODE
                read(inp, *) elem_id, bc_code, &
                             (prob%bc(d, j, elem_id), j = 1, prob%nconec(elem_id))
                prob%kode(d, elem_id) = bc_code
            end do
            do d = 1, NDOF_NODE
                write(ipr, '(1X, I5, 2X, A1, 3X, I2, 4X, "(", ES13.5, ",", ES13.5, ")")') &
                    elem_id, dof_lbl(d), prob%kode(d, elem_id), &
                    real(prob%bc(d, 1, elem_id), dp), aimag(prob%bc(d, 1, elem_id))
            end do
        end do

        ! 7. Coordenadas dos pontos internos
        if (prob%ln > 0) then
            read(inp, *) (prob%cx(i), prob%cy(i), prob%cz(i), i = 1, prob%ln)
            write(ipr, '(//2X, "INTERNAL POINTS COORDINATES"//4X, &
                         &"POINT", 11X, "X", 18X, "Y", 18X, "Z"/)')
            do i = 1, prob%ln
                write(ipr, '(3X, I5, 3(4X, ES15.7))') i, prob%cx(i), prob%cy(i), prob%cz(i)
            end do
        end if

        ! 8. Ultima linha opcional: no de contorno monitorado em disptra_bound.dat
        prob%node_out = 1
        read(inp, *, iostat=ios) prob%node_out
        if (ios /= 0 .or. prob%node_out < 1 .or. prob%node_out > prob%np) then
            prob%node_out = 1
        end if
        write(ipr, '(/2X, A, I6/)') 'SELECTED BOUNDARY NODE FOR SPECTRAL HISTORY =', prob%node_out

        ! 9. Tabela dinamica de adjacencia no -> elementos
        prob%node_elem_count = 0
        do ie = 1, prob%ne
            do j = 1, prob%nconec(ie)
                node_id = prob%conec(j, ie)
                prob%node_elem_count(node_id) = prob%node_elem_count(node_id) + 1
            end do
        end do

        max_adj = max(1, maxval(prob%node_elem_count))
        allocate(prob%node_elements(max_adj, prob%np))
        prob%node_elements   = 0
        prob%node_elem_count = 0

        do ie = 1, prob%ne
            do j = 1, prob%nconec(ie)
                node_id = prob%conec(j, ie)
                prob%node_elem_count(node_id) = prob%node_elem_count(node_id) + 1
                prob%node_elements(prob%node_elem_count(node_id), node_id) = ie
            end do
        end do
    end subroutine read_and_echo_input

    subroutine echo_derived_constants(ipr, prob)
        integer,              intent(in) :: ipr
        type(poro_problem_t), intent(in) :: prob

        write(ipr, 110) prob%mat%young, prob%mat%xlame, prob%mat%p_mod, &
                        prob%mat%ro11, prob%mat%ro12, prob%mat%ro22, prob%mat%rho_tot, &
                        prob%mat%alpha_b, prob%mat%m_biot, prob%mat%kappa, prob%mat%beta_p, &
                        prob%mat%p_mod_u, prob%mat%nu_u, prob%mat%cf0, prob%mat%eps_p0
110     format(2X, 'DERIVED 3D BIOT CONSTITUTIVE PARAMETERS:' / &
               4X, 'DRAINED YOUNG MODULUS E              =', ES15.7 / &
               4X, 'DRAINED LAME CONSTANT lambda         =', ES15.7 / &
               4X, 'DRAINED OEDOMETRIC MODULUS M_d       =', ES15.7 / &
               4X, 'BIOT DENSITY rho_11                  =', ES15.7 / &
               4X, 'BIOT DENSITY rho_12                  =', ES15.7 / &
               4X, 'BIOT DENSITY rho_22                  =', ES15.7 / &
               4X, 'TOTAL MIXTURE DENSITY rho            =', ES15.7 / &
               4X, 'BIOT EFFECTIVE STRESS COEFF alpha    =', ES15.7 / &
               4X, 'BIOT STORAGE MODULUS M               =', ES15.7 / &
               4X, 'STATIC DARCY PERMEABILITY kappa      =', ES15.7 / &
               4X, 'STATIC COUPLING FACTOR beta_p        =', ES15.7 / &
               4X, 'UNDRAINED OEDOMETRIC MODULUS M_u     =', ES15.7 / &
               4X, 'UNDRAINED POISSON RATIO nu_u         =', F12.6 / &
               4X, 'STATIC HYDRAULIC DIFFUSIVITY c_{f,0} =', ES15.7 / &
               4X, 'STATIC BIOT COUPLING NUMBER eps_{P0} =', ES15.7 /)
    end subroutine echo_derived_constants

    !---------------------------------------------------------------------------
    ! Calcula media nodal das variaveis secundarias (t_1, t_2, t_3, q_n) em um
    ! no de contorno (privilegiando faces Dirichlet caso existam no GDL).
    !---------------------------------------------------------------------------
    pure subroutine nodal_secondary_average(prob, node_id, t_elem, qn_elem, sec_avg, bc_code)
        type(poro_problem_t), intent(in)  :: prob
        integer,              intent(in)  :: node_id
        complex(dp),          intent(in)  :: t_elem(:, :, :), qn_elem(:, :)
        complex(dp),          intent(out) :: sec_avg(NDOF_NODE)
        integer,              intent(out) :: bc_code(NDOF_NODE)

        integer     :: n_adj, j, ie, k, d, n_dir(NDOF_NODE)
        complex(dp) :: sec_dir(NDOF_NODE), sec_all(NDOF_NODE)

        n_adj   = prob%node_elem_count(node_id)
        n_dir   = 0
        sec_dir = CZERO
        sec_all = CZERO

        do j = 1, n_adj
            ie = prob%node_elements(j, node_id)
            do k = 1, prob%nconec(ie)
                if (prob%conec(k, ie) == node_id) then
                    do d = 1, 3
                        sec_all(d) = sec_all(d) + t_elem(d, k, ie)
                        if (prob%kode(d, ie) == 0) then
                            n_dir(d)   = n_dir(d) + 1
                            sec_dir(d) = sec_dir(d) + t_elem(d, k, ie)
                        end if
                    end do
                    sec_all(4) = sec_all(4) + qn_elem(k, ie)
                    if (prob%kode(4, ie) == 0) then
                        n_dir(4)   = n_dir(4) + 1
                        sec_dir(4) = sec_dir(4) + qn_elem(k, ie)
                    end if
                    exit
                end if
            end do
        end do

        do d = 1, NDOF_NODE
            if (n_dir(d) > 0) then
                bc_code(d) = 0
                sec_avg(d) = sec_dir(d) / real(n_dir(d), dp)
            else
                bc_code(d) = 1
                sec_avg(d) = sec_all(d) / real(max(1, n_adj), dp)
            end if
        end do
    end subroutine nodal_secondary_average

    !---------------------------------------------------------------------------
    ! Grava resultados detalhados para o parametro espectral s_val (incluindo
    ! verificacao integral de balanco de forcas, momentos e fluxo de Darcy).
    !---------------------------------------------------------------------------
    subroutine write_frequency_output(ipr, prob, elem_gauss, s_val, &
                                      u_node, p_node, t_elem, qn_elem, &
                                      u_intern, p_intern)
        integer,                 intent(in) :: ipr
        type(poro_problem_t),    intent(in) :: prob
        type(elem_gauss_data_t), intent(in) :: elem_gauss(:)
        complex(dp),             intent(in) :: s_val
        complex(dp),             intent(in) :: u_node(:, :), p_node(:)
        complex(dp),             intent(in) :: t_elem(:, :, :), qn_elem(:, :)
        complex(dp),             intent(in) :: u_intern(:, :), p_intern(:)

        integer     :: i, ie, k, j, gp, ncone
        real(dp)    :: area_tot, wg, ff_val, xg(3)
        complex(dp) :: force_res(3), mom_res(3), q_net, tg(3), qng

        ! Verificacao integral de balanco no contorno
        area_tot  = 0.0_dp
        force_res = CZERO
        mom_res   = CZERO
        q_net     = CZERO

        do ie = 1, prob%ne
            ncone = prob%nconec(ie)
            do gp = 1, elem_gauss(ie)%n_gp
                wg  = elem_gauss(ie)%weight_jac(gp)
                xg  = elem_gauss(ie)%xg(:, gp)
                tg  = CZERO
                qng = CZERO
                do k = 1, ncone
                    ff_val = elem_gauss(ie)%shape_fn(k, gp)
                    tg     = tg  + ff_val * t_elem(:, k, ie)
                    qng    = qng + ff_val * qn_elem(k, ie)
                end do
                area_tot   = area_tot + wg
                force_res  = force_res + tg * wg
                mom_res(1) = mom_res(1) + (xg(2) * tg(3) - xg(3) * tg(2)) * wg
                mom_res(2) = mom_res(2) + (xg(3) * tg(1) - xg(1) * tg(3)) * wg
                mom_res(3) = mom_res(3) + (xg(1) * tg(2) - xg(2) * tg(1)) * wg
                q_net      = q_net + qng * wg
            end do
        end do

        write(ipr, '(/1X, 79("*")/)')
        if (prob%domain_mode == 'FREQ') then
            write(ipr, '(22X, "FREQUENCY omega = ", ES15.7, "  (s = +i*omega)"/)') aimag(s_val)
        else
            write(ipr, '(16X, "LAPLACE PARAMETER s = (", ES15.7, ", ", ES15.7, ")"/)') &
                real(s_val, dp), aimag(s_val)
        end if
        write(ipr, '(1X, 79("*")/)')
        write(ipr, '(2X, "BOUNDARY INTEGRAL BALANCE CHECK:")')
        write(ipr, '(4X, "Total Boundary Area          =", ES15.7)') area_tot
        write(ipr, '(4X, "int t_1 dGamma               = (", ES14.6, ",", ES14.6, ")")') &
            real(force_res(1), dp), aimag(force_res(1))
        write(ipr, '(4X, "int t_2 dGamma               = (", ES14.6, ",", ES14.6, ")")') &
            real(force_res(2), dp), aimag(force_res(2))
        write(ipr, '(4X, "int t_3 dGamma               = (", ES14.6, ",", ES14.6, ")")') &
            real(force_res(3), dp), aimag(force_res(3))
        write(ipr, '(4X, "int (x x t)_1 dGamma         = (", ES14.6, ",", ES14.6, ")")') &
            real(mom_res(1), dp), aimag(mom_res(1))
        write(ipr, '(4X, "int (x x t)_2 dGamma         = (", ES14.6, ",", ES14.6, ")")') &
            real(mom_res(2), dp), aimag(mom_res(2))
        write(ipr, '(4X, "int (x x t)_3 dGamma         = (", ES14.6, ",", ES14.6, ")")') &
            real(mom_res(3), dp), aimag(mom_res(3))
        write(ipr, '(4X, "int q_n dGamma               = (", ES14.6, ",", ES14.6, ")"/)') &
            real(q_net, dp), aimag(q_net)

        write(ipr, '(2X, "BOUNDARY NODES - DISPLACEMENTS (u_1, u_2, u_3) AND PORE PRESSURE (p)"// &
                     &2X, "NODE", 10X, "u_1 (Re,Im)", 16X, "u_2 (Re,Im)", 16X, &
                     &"u_3 (Re,Im)", 16X, "p (Re,Im)"/)')
        do i = 1, prob%np
            write(ipr, '(1X, I5, 4(2X, ES12.4, ",", ES12.4))') &
                i, real(u_node(1, i), dp), aimag(u_node(1, i)), &
                   real(u_node(2, i), dp), aimag(u_node(2, i)), &
                   real(u_node(3, i), dp), aimag(u_node(3, i)), &
                   real(p_node(i), dp),    aimag(p_node(i))
        end do

        write(ipr, '(//2X, "BOUNDARY ELEMENTS - TOTAL TRACTIONS (t_1, t_2, t_3) AND DARCY FLUX (q_n)"// &
                     &1X, "ELEM", 2X, "NODE", 9X, "t_1 (Re,Im)", 16X, "t_2 (Re,Im)", 16X, &
                     &"t_3 (Re,Im)", 15X, "q_n (Re,Im)"/)')
        do ie = 1, prob%ne
            write(ipr, '(1X, I5)') ie
            do k = 1, prob%nconec(ie)
                j = prob%conec(k, ie)
                write(ipr, '(6X, I5, 4(2X, ES12.4, ",", ES12.4))') &
                    j, real(t_elem(1, k, ie), dp), aimag(t_elem(1, k, ie)), &
                       real(t_elem(2, k, ie), dp), aimag(t_elem(2, k, ie)), &
                       real(t_elem(3, k, ie), dp), aimag(t_elem(3, k, ie)), &
                       real(qn_elem(k, ie), dp),   aimag(qn_elem(k, ie))
            end do
        end do

        if (prob%ln > 0) then
            write(ipr, '(//2X, "INTERNAL POINTS - DISPLACEMENTS (u_1, u_2, u_3) AND PORE PRESSURE (p)"// &
                         &2X, "PT", 11X, "u_1 (Re,Im)", 16X, "u_2 (Re,Im)", 16X, &
                         &"u_3 (Re,Im)", 16X, "p (Re,Im)"/)')
            do i = 1, prob%ln
                write(ipr, '(1X, I4, 1X, 4(2X, ES14.6E3, ",", ES14.6E3))') &
                    i, real(u_intern(1, i), dp), aimag(u_intern(1, i)), &
                       real(u_intern(2, i), dp), aimag(u_intern(2, i)), &
                       real(u_intern(3, i), dp), aimag(u_intern(3, i)), &
                       real(p_intern(i), dp),    aimag(p_intern(i))
            end do
        end if

        write(ipr, '(/1X, 79("*"))')
    end subroutine write_frequency_output

    subroutine write_boundary_history_header(ibnd, prob)
        integer,              intent(in) :: ibnd
        type(poro_problem_t), intent(in) :: prob

        integer :: nid
        nid = prob%node_out

        write(ibnd, '(A)') &
            '# Boundary node displacements, tractions, pore pressure and Darcy flux vs s / omega (POROBEM3D)'
        write(ibnd, '(A, A)') '# Domain: ', trim(prob%domain_mode)
        write(ibnd, '(A, I0, A, ES16.8E3, A, ES16.8E3, A, ES16.8E3)') &
            '# Node: ', nid, '   X: ', prob%x(nid), '   Y: ', prob%y(nid), '   Z: ', prob%z(nid)
        write(ibnd, '(A)') &
            '# Columns: Re(s)  Im(s)  Re(u1)  Im(u1)  Re(u2)  Im(u2)  Re(u3)  Im(u3)  ' // &
            'Re(t1)  Im(t1)  Re(t2)  Im(t2)  Re(t3)  Im(t3)  Re(p)  Im(p)  Re(qn)  Im(qn)'
    end subroutine write_boundary_history_header

    subroutine write_boundary_history_row(ibnd, prob, s_val, u_node, p_node, t_elem, qn_elem)
        integer,              intent(in) :: ibnd
        type(poro_problem_t), intent(in) :: prob
        complex(dp),          intent(in) :: s_val
        complex(dp),          intent(in) :: u_node(:, :), p_node(:)
        complex(dp),          intent(in) :: t_elem(:, :, :), qn_elem(:, :)

        integer     :: nid, bc_code(NDOF_NODE)
        complex(dp) :: sec_avg(NDOF_NODE)

        nid = prob%node_out
        call nodal_secondary_average(prob, nid, t_elem, qn_elem, sec_avg, bc_code)

        write(ibnd, '(18(1X, ES17.9E3))') &
            real(s_val, dp),          aimag(s_val), &
            real(u_node(1, nid), dp), aimag(u_node(1, nid)), &
            real(u_node(2, nid), dp), aimag(u_node(2, nid)), &
            real(u_node(3, nid), dp), aimag(u_node(3, nid)), &
            real(sec_avg(1), dp),     aimag(sec_avg(1)), &
            real(sec_avg(2), dp),     aimag(sec_avg(2)), &
            real(sec_avg(3), dp),     aimag(sec_avg(3)), &
            real(p_node(nid), dp),    aimag(p_node(nid)), &
            real(sec_avg(4), dp),     aimag(sec_avg(4))
    end subroutine write_boundary_history_row

    !---------------------------------------------------------------------------
    ! Exporta arquivos tabulares de contorno, tensoes poroelasticas complexas
    ! totais e efetivas (Traction-Recovery 3D) e pontos internos (ultimo s).
    !---------------------------------------------------------------------------
    subroutine write_snapshot_tables(file_bnd_tab, file_str_tab, file_int_tab, prob, s_val, &
                                     u_node, p_node, t_elem, qn_elem, &
                                     sigma_node, sigma_eff_node, u_intern, p_intern)
        character(len=*),     intent(in) :: file_bnd_tab, file_str_tab, file_int_tab
        type(poro_problem_t), intent(in) :: prob
        complex(dp),          intent(in) :: s_val
        complex(dp),          intent(in) :: u_node(:, :), p_node(:)
        complex(dp),          intent(in) :: t_elem(:, :, :), qn_elem(:, :)
        complex(dp),          intent(in) :: sigma_node(:, :), sigma_eff_node(:, :)
        complex(dp),          intent(in) :: u_intern(:, :), p_intern(:)

        integer     :: u_b, u_s, u_i, i, bc_code(NDOF_NODE)
        complex(dp) :: sec_avg(NDOF_NODE)

        ! 1. Contorno tabular
        open(newunit=u_b, file=trim(file_bnd_tab), status='replace', action='write')
        write(u_b, '(A, A, A, ES15.7, A, ES15.7, A)') &
            '# POROBEM3D BOUNDARY SNAPSHOT (', trim(prob%domain_mode), ', s = (', &
            real(s_val, dp), ', ', aimag(s_val), '))'
        write(u_b, '(A)') &
            '# Col 1: NODE | 2-4: X Y Z | 5-12: Re/Im(u1,u2,u3,p) | 13-20: Re/Im(t1,t2,t3,qn) | 21-24: BC'
        do i = 1, prob%np
            call nodal_secondary_average(prob, i, t_elem, qn_elem, sec_avg, bc_code)
            write(u_b, '(I6, 3(1X, ES16.8E3), 16(1X, ES17.9E3), 4(1X, I2))') &
                i, prob%x(i), prob%y(i), prob%z(i), &
                real(u_node(1, i), dp), aimag(u_node(1, i)), &
                real(u_node(2, i), dp), aimag(u_node(2, i)), &
                real(u_node(3, i), dp), aimag(u_node(3, i)), &
                real(p_node(i), dp),    aimag(p_node(i)), &
                real(sec_avg(1), dp),   aimag(sec_avg(1)), &
                real(sec_avg(2), dp),   aimag(sec_avg(2)), &
                real(sec_avg(3), dp),   aimag(sec_avg(3)), &
                real(sec_avg(4), dp),   aimag(sec_avg(4)), bc_code(:)
        end do
        close(u_b)

        ! 2. Tensoes complexas totais e efetivas no contorno (Traction-Recovery 3D)
        open(newunit=u_s, file=trim(file_str_tab), status='replace', action='write')
        write(u_s, '(A, A, A, ES15.7, A, ES15.7, A)') &
            '# POROBEM3D BOUNDARY STRESSES - TRACTION-RECOVERY 3D (', trim(prob%domain_mode), &
            ', s = (', real(s_val, dp), ', ', aimag(s_val), '))'
        write(u_s, '(A)') &
            '# Col 1: NODE | 2-4: X Y Z | 5-16: Re/Im(Total Sxx..Szx) | ' // &
            '17-28: Re/Im(Effective S''xx..S''zx) | 29-30: Re/Im(p)'
        do i = 1, prob%np
            write(u_s, '(I6, 3(1X, ES16.8E3), 26(1X, ES17.9E3))') &
                i, prob%x(i), prob%y(i), prob%z(i), &
                real(sigma_node(1, i), dp),     aimag(sigma_node(1, i)), &
                real(sigma_node(2, i), dp),     aimag(sigma_node(2, i)), &
                real(sigma_node(3, i), dp),     aimag(sigma_node(3, i)), &
                real(sigma_node(4, i), dp),     aimag(sigma_node(4, i)), &
                real(sigma_node(5, i), dp),     aimag(sigma_node(5, i)), &
                real(sigma_node(6, i), dp),     aimag(sigma_node(6, i)), &
                real(sigma_eff_node(1, i), dp), aimag(sigma_eff_node(1, i)), &
                real(sigma_eff_node(2, i), dp), aimag(sigma_eff_node(2, i)), &
                real(sigma_eff_node(3, i), dp), aimag(sigma_eff_node(3, i)), &
                real(sigma_eff_node(4, i), dp), aimag(sigma_eff_node(4, i)), &
                real(sigma_eff_node(5, i), dp), aimag(sigma_eff_node(5, i)), &
                real(sigma_eff_node(6, i), dp), aimag(sigma_eff_node(6, i)), &
                real(p_node(i), dp),            aimag(p_node(i))
        end do
        close(u_s)

        ! 3. Pontos internos
        open(newunit=u_i, file=trim(file_int_tab), status='replace', action='write')
        write(u_i, '(A, A, A, ES15.7, A, ES15.7, A)') &
            '# POROBEM3D INTERNAL POINTS SNAPSHOT (', trim(prob%domain_mode), ', s = (', &
            real(s_val, dp), ', ', aimag(s_val), '))'
        write(u_i, '(A)') '# Col 1: PT | 2-4: X Y Z | 5-12: Re/Im(u1,u2,u3,p)'
        do i = 1, prob%ln
            write(u_i, '(I6, 3(1X, ES16.8E3), 8(1X, ES17.9E3))') &
                i, prob%cx(i), prob%cy(i), prob%cz(i), &
                real(u_intern(1, i), dp), aimag(u_intern(1, i)), &
                real(u_intern(2, i), dp), aimag(u_intern(2, i)), &
                real(u_intern(3, i), dp), aimag(u_intern(3, i)), &
                real(p_intern(i), dp),    aimag(p_intern(i))
        end do
        close(u_i)
    end subroutine write_snapshot_tables

end module poro_io_mod


!===============================================================================
! PROGRAMA PRINCIPAL: porobem3d
!   Fluxo didatico:
!     BEGIN -> INPUT -> PRECOMPUTE_GAUSS ->
!     [Laco espectral s_m: WAVE -> ASSEMBLE_GH -> APPLY_BC -> ZGESV ->
!                          RECOVER + INTERNAL -> OUTPUT] -> SNAPSHOT -> END
!===============================================================================
program porobem3d
    !$ use omp_lib,      only: omp_get_max_threads, omp_get_wtime
    use poro_kinds_mod,  only: dp, stdout, stderr, NDOF_NODE, MAX_ELEM_NODES
    use poro_types_mod,  only: poro_problem_t, poro_wave_t, elem_gauss_data_t, free_problem
    use poro_geometry_mod, only: precompute_elements_gauss
    use poro_bem_mod,    only: init_material_constants, compute_wave_parameters, &
                               assemble_gh_matrices, apply_boundary_conditions, &
                               recover_boundary_and_internal
    use poro_solver_mod, only: solve_complex_system_static_safe
    use poro_io_mod,     only: read_and_echo_input, echo_derived_constants, &
                               write_frequency_output, write_boundary_history_header, &
                               write_boundary_history_row, write_snapshot_tables
    implicit none

    character(len=256) :: filein, fileout, filebnd, file_bnd_tab, file_str_tab, file_int_tab
    integer            :: inp, ipr, ibnd, ios, nargs, ndof, ifr, n_threads, n_int_alloc
    integer            :: clock_start, clock_end, clock_rate
    real(dp)           :: elapsed_sec
    !$ real(dp)        :: t_omp_start
    logical            :: do_stress
    complex(dp)        :: s_val

    type(poro_problem_t)                 :: prob
    type(poro_wave_t)                    :: wave
    type(elem_gauss_data_t), allocatable :: elem_gauss(:)

    complex(dp), allocatable :: h_mat(:, :)
    complex(dp), allocatable :: g_mat(:, :, :)
    complex(dp), allocatable :: a_mat(:, :)
    complex(dp), allocatable :: rhs_sol(:)

    complex(dp), allocatable :: u_node(:, :), p_node(:)
    complex(dp), allocatable :: t_elem(:, :, :), qn_elem(:, :)
    complex(dp), allocatable :: u_intern(:, :), p_intern(:)
    complex(dp), allocatable :: sigma_elem(:, :, :), sigma_node(:, :)
    complex(dp), allocatable :: sigma_eff_elem(:, :, :), sigma_eff_node(:, :)

    ! 1. Arquivos padrao (sobrescrita opcional via linha de comando)
    filein       = 'poro3d.dat'
    fileout      = 'saidaPoro3D.dat'
    filebnd      = 'disptra_bound.dat'
    file_bnd_tab = 'bound_results_3d.dat'
    file_str_tab = 'stresses_3d.dat'
    file_int_tab = 'internal_points_3d.dat'

    nargs = command_argument_count()
    if (nargs >= 1) call get_command_argument(1, filein)
    if (nargs >= 2) call get_command_argument(2, fileout)
    if (nargs >= 3) call get_command_argument(3, filebnd)
    if (nargs >= 4) call get_command_argument(4, file_bnd_tab)
    if (nargs >= 5) call get_command_argument(5, file_str_tab)
    if (nargs >= 6) call get_command_argument(6, file_int_tab)

    n_threads = 1
    !$ n_threads = omp_get_max_threads()

    call system_clock(clock_start, clock_rate)
    !$ t_omp_start = omp_get_wtime()

    open(newunit=inp, file=trim(filein), status='old', action='read', iostat=ios)
    if (ios /= 0) then
        write(stderr, '(A,A)') 'ERRO: Nao foi possivel abrir o arquivo de entrada: ', trim(filein)
        error stop 1
    end if

    open(newunit=ipr, file=trim(fileout), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
        write(stderr, '(A,A)') 'ERRO: Nao foi possivel criar o arquivo de saida: ', trim(fileout)
        error stop 1
    end if

    ! 2. Leitura da malha 3D, propriedades de Biot e CCs
    call read_and_echo_input(inp, ipr, prob)
    close(inp)

    ! 3. Pre-calculo de constantes constitutivas e geometria de Gauss (1x fora do loop!)
    call init_material_constants(prob%mat)
    call echo_derived_constants(ipr, prob)

    allocate(elem_gauss(prob%ne))
    call precompute_elements_gauss(prob, elem_gauss)

    open(newunit=ibnd, file=trim(filebnd), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
        write(stderr, '(A,A)') 'ERRO: Nao foi possivel criar o arquivo: ', trim(filebnd)
        error stop 1
    end if
    call write_boundary_history_header(ibnd, prob)

    ! 4. Alocacao dinamica das matrizes e vetores globais (4*NP GDL)
    ndof        = NDOF_NODE * prob%np
    n_int_alloc = max(1, prob%ln)
    allocate(h_mat(ndof, ndof))
    allocate(g_mat(ndof, NDOF_NODE * MAX_ELEM_NODES, prob%ne))
    allocate(a_mat(ndof, ndof), rhs_sol(ndof))
    allocate(u_node(3, prob%np), p_node(prob%np))
    allocate(t_elem(3, MAX_ELEM_NODES, prob%ne), qn_elem(MAX_ELEM_NODES, prob%ne))
    allocate(u_intern(3, n_int_alloc), p_intern(n_int_alloc))
    allocate(sigma_elem(6, MAX_ELEM_NODES, prob%ne), sigma_node(6, prob%np))
    allocate(sigma_eff_elem(6, MAX_ELEM_NODES, prob%ne), sigma_eff_node(6, prob%np))

    write(stdout, '(A)')          ' ===================================================================='
    write(stdout, '(A)')          '  POROBEM3D - MEC 3D Poroelastodinamico de Biot (F2008 + OpenMP)'
    write(stdout, '(A, A, A, A)') '  Entrada -> Saida : ', trim(filein), ' -> ', trim(fileout)
    write(stdout, '(A, A)')       '  Modo espectral   : ', trim(prob%domain_mode)
    write(stdout, '(A, I0, A, I0, A, I0, A, I0)') &
        '  Nos: ', prob%np, ' | Elems: ', prob%ne, ' | GDL: ', ndof, ' | Pontos s/w: ', prob%nfr
    write(stdout, '(A, I0, A, I0)') &
        '  No monitorado: ', prob%node_out, ' | OpenMP threads: ', n_threads
    write(stdout, '(A)')          ' ===================================================================='

    ! 5. Laco principal sobre todos os parametros espectrais s_m (Frequencia ou Laplace)
    do ifr = 1, prob%nfr
        s_val = prob%s_list(ifr)

        ! Passo 5.1: Parametros dinamicos de Darcy-Biot, zeta_l e coeficientes modais
        call compute_wave_parameters(prob%mat, s_val, wave)

        ! Passo 5.2: Montagem paralela (OpenMP) das matrizes [H] e [G]
        call assemble_gh_matrices(prob, elem_gauss, wave, h_mat, g_mat)

        ! Passo 5.3: Aplicacao das condicoes de contorno -> [A]{x} = {f}
        call apply_boundary_conditions(prob, h_mat, g_mat, a_mat, rhs_sol)

        ! Passo 5.4: Resolucao do sistema complexo equilibrado via LAPACK ZGESV
        call solve_complex_system_static_safe(prob, elem_gauss, wave%is_static, a_mat, rhs_sol)

        ! Passo 5.5: Recuperacao no contorno, pontos internos e Traction-Recovery 3D (ultimo s)
        do_stress = (ifr == prob%nfr)
        call recover_boundary_and_internal(prob, elem_gauss, wave, rhs_sol, &
                                           u_node, p_node, t_elem, qn_elem, &
                                           u_intern, p_intern, &
                                           do_stress, sigma_elem, sigma_node, &
                                           sigma_eff_elem, sigma_eff_node)

        ! Passo 5.6: Gravacao dos resultados espectrais
        call write_frequency_output(ipr, prob, elem_gauss, s_val, &
                                    u_node, p_node, t_elem, qn_elem, &
                                    u_intern, p_intern)
        call write_boundary_history_row(ibnd, prob, s_val, u_node, p_node, t_elem, qn_elem)
    end do

    ! 6. Tabelas de contorno, tensoes totais/efetivas (Traction-Recovery 3D) e internos
    if (prob%nfr > 0) then
        call write_snapshot_tables(file_bnd_tab, file_str_tab, file_int_tab, prob, s_val, &
                                   u_node, p_node, t_elem, qn_elem, &
                                   sigma_node, sigma_eff_node, u_intern, p_intern)
    end if

    ! 7. Encerramento e liberacao limpa de memoria
    close(ibnd)
    close(ipr)
    deallocate(elem_gauss, h_mat, g_mat, a_mat, rhs_sol)
    deallocate(u_node, p_node, t_elem, qn_elem, u_intern, p_intern)
    deallocate(sigma_elem, sigma_node, sigma_eff_elem, sigma_eff_node)
    call free_problem(prob)

    call system_clock(clock_end)
    elapsed_sec = real(clock_end - clock_start, dp) / real(max(1, clock_rate), dp)
    !$ elapsed_sec = omp_get_wtime() - t_omp_start

    write(stdout, '(A, F10.4, A)') '  Analysis completed successfully in ', elapsed_sec, ' s.'
end program porobem3d
