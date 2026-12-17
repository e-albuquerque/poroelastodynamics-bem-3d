// ==============================================================================
// GEOMETRIA 3D OPCIONAL (Validacao Estatica / Radial s = 0 — Lame-Biot 3D):
// Oitante simetrico de uma esfera porosa espessa vazada (a <= r <= b, x,y,z >= 0)
// com malha mista conforme: tri6 nas cascas esfericas + quad9 nos planos de simetria.
//
// Superficies fisicas (Physical Surfaces):
//   - "inner" : cavidade interna r = a  (tracao nula, poropressao p = p_a)
//   - "outer" : casca externa   r = b   (tracao nula, poropressao p = p_b)
//   - "sym_x" : plano x = 0             (u_1 = 0, t_2 = t_3 = 0, impermeavel q_n = 0)
//   - "sym_y" : plano y = 0             (u_2 = 0, t_1 = t_3 = 0, impermeavel q_n = 0)
//   - "sym_z" : plano z = 0             (u_3 = 0, t_1 = t_2 = 0, impermeavel q_n = 0)
// ==============================================================================

SetFactory("OpenCASCADE");

a = 1.0;        // Raio interno da cavidade esferica [m]
b = 2.0;        // Raio externo da esfera espessa [m]
n_arc = 3;      // Divisoes ao longo de cada arco de 90 graus
n_rad = 4;      // Divisoes ao longo da espessura radial (b - a)

Sphere(1) = {0, 0, 0, b};
Sphere(2) = {0, 0, 0, a};
Box(3)    = {0, 0, 0, 2.0*b, 2.0*b, 2.0*b};

shell_full() = BooleanDifference{ Volume{1}; Delete; }{ Volume{2}; Delete; };
octant()     = BooleanIntersection{ Volume{shell_full(0)}; Delete; }{ Volume{3}; Delete; };

eps = 1.0e-4;
s_sym_x() = Surface In BoundingBox{-eps, -eps, -eps,  eps, b+eps, b+eps};
s_sym_y() = Surface In BoundingBox{-eps, -eps, -eps, b+eps,  eps, b+eps};
s_sym_z() = Surface In BoundingBox{-eps, -eps, -eps, b+eps, b+eps,  eps};

all_s()     = Boundary{ Volume{octant(0)}; };
s_in_cand() = Surface In BoundingBox{-eps, -eps, -eps, a+eps, a+eps, a+eps};
s_inner()   = s_in_cand();
s_inner()  -= s_sym_x();
s_inner()  -= s_sym_y();
s_inner()  -= s_sym_z();

s_outer()   = all_s();
s_outer()  -= s_sym_x();
s_outer()  -= s_sym_y();
s_outer()  -= s_sym_z();
s_outer()  -= s_inner();

Physical Surface("inner", 1) = {s_inner(0)};
Physical Surface("outer", 2) = {s_outer(0)};
Physical Surface("sym_x", 3) = {s_sym_x(0)};
Physical Surface("sym_y", 4) = {s_sym_y(0)};
Physical Surface("sym_z", 5) = {s_sym_z(0)};

c_inner() = Abs(Boundary{ Surface{s_inner(0)}; });
c_outer() = Abs(Boundary{ Surface{s_outer(0)}; });
c_rad_x() = Curve In BoundingBox{a-eps, -eps, -eps, b+eps,  eps,  eps};
c_rad_y() = Curve In BoundingBox{-eps, a-eps, -eps,  eps, b+eps,  eps};
c_rad_z() = Curve In BoundingBox{-eps, -eps, a-eps,  eps,  eps, b+eps};

Transfinite Curve {c_inner()} = n_arc + 1;
Transfinite Curve {c_outer()} = n_arc + 1;
Transfinite Curve {c_rad_x(), c_rad_y(), c_rad_z()} = n_rad + 1 Using Progression 1.25;

Transfinite Surface {s_sym_x(0), s_sym_y(0), s_sym_z(0)};
Recombine Surface   {s_sym_x(0), s_sym_y(0), s_sym_z(0)};

Mesh.CharacteristicLengthMin = (Pi * a / 2.0) / (n_arc * 1.35);
Mesh.CharacteristicLengthMax = (Pi * b / 2.0) / (n_arc * 0.90);
Mesh.Algorithm = 6;
Mesh.ElementOrder = 2;
Mesh.SecondOrderLinear = 0;
Mesh.HighOrderOptimize = 2;
