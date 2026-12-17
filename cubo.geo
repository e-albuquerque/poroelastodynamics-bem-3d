// ==============================================================================
// GEOMETRIA 3D: Cubo poroelastico saturado [0, L]^3 (L = 3.0) para o solver
// POROBEM3D (Poroelastodinamica Linear 3D Acoplada de Biot nos Dominios da
// Frequencia e de Laplace — Dominguez, 1993, Fig. 9.4 / Schanz & Cheng, 2000)
//
// Superficies fisicas (Physical Surfaces):
//   - "botton" : base z = 0        (apoio liso u_3 = 0, impermeavel q_n = 0)
//   - "top"    : topo z = L        (tracao t_3 = -P0, drenado p = 0)
//   - "left"   : face x = 0        (confinamento u_1 = 0, impermeavel q_n = 0)
//   - "right"  : face x = L        (confinamento u_1 = 0, impermeavel q_n = 0)
//   - "front"  : face y = 0        (confinamento u_2 = 0, impermeavel q_n = 0)
//   - "back"   : face y = L        (confinamento u_2 = 0, impermeavel q_n = 0)
//
// Malha estruturada de quadrilateros isoparametricos biquadraticos (quad9).
// Para testar elementos triangulares quadraticos (tri6), basta comentar a
// linha "Recombine Surface {:};" abaixo.
// ==============================================================================

SetFactory("OpenCASCADE");

L = 3.0;        // Aresta do cubo poroelastico saturado [0, L]^3
n_div = 3;      // Numero de elementos quadraticos por aresta (3x3 = 9 quad9/face)

Box(1) = {0, 0, 0, L, L, L};

// Identificacao robusta das 6 faces via caixas envolventes
eps = 1.0e-4;
s_botton() = Surface In BoundingBox{-eps, -eps, -eps, L+eps, L+eps,   eps};
s_top()    = Surface In BoundingBox{-eps, -eps, L-eps, L+eps, L+eps, L+eps};
s_left()   = Surface In BoundingBox{-eps, -eps, -eps,   eps, L+eps, L+eps};
s_right()  = Surface In BoundingBox{L-eps, -eps, -eps, L+eps, L+eps, L+eps};
s_front()  = Surface In BoundingBox{-eps, -eps, -eps, L+eps,   eps, L+eps};
s_back()   = Surface In BoundingBox{-eps, L-eps, -eps, L+eps, L+eps, L+eps};

Physical Surface("botton", 1) = {s_botton(0)};
Physical Surface("top",    2) = {s_top(0)};
Physical Surface("left",   3) = {s_left(0)};
Physical Surface("right",  4) = {s_right(0)};
Physical Surface("front",  5) = {s_front(0)};
Physical Surface("back",   6) = {s_back(0)};

// Discretizacao estruturada quadratica (quad9)
Transfinite Curve {:} = n_div + 1;
Transfinite Surface {:};
Recombine Surface {:};

Mesh.ElementOrder = 2;          // Elementos isoparametricos quadraticos (2a ordem)
Mesh.SecondOrderLinear = 0;     // Mantem nos medios/centrais sobre geometria curva exata
