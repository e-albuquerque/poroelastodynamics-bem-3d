# Fluxograma didático do programa POROBEM3D (Fortran 2008 + OpenMP + LAPACK)
import os
import graphviz

msys_bin = r"C:\msys64\ucrt64\bin"
if os.path.isdir(msys_bin) and msys_bin.lower() not in os.environ.get("PATH", "").lower():
    os.environ["PATH"] = os.environ.get("PATH", "") + os.pathsep + msys_bin

dot = graphviz.Digraph(comment='Flowchart 3D Coupled Biot Poroelastodynamics BEM', format='png')
dot.attr(rankdir='LR', compound='true')

node_attr = {
    'shape': 'box',
    'style': 'filled,rounded',
    'fillcolor': '#d4edda',
    'color': '#c3e6cb',
    'fontname': 'sans-serif',
    'fontsize': '10',
}
circle_attr = {
    'shape': 'circle',
    'width': '0.15',
    'style': 'filled',
    'fillcolor': '#e8e8ff',
    'color': '#c3c6d8',
    'label': '',
}
oval_attr = {
    'shape': 'ellipse',
    'style': 'filled',
    'fillcolor': '#e8e8ff',
    'color': '#c3c6d8',
    'fontname': 'sans-serif',
}
file_attr = {
    'shape': 'parallelogram',
    'style': 'filled',
    'fillcolor': '#fff3cd',
    'color': '#ffeeba',
    'fontname': 'sans-serif',
    'fontsize': '10',
}

dot.node('AA', 'BEGIN', **oval_attr)
dot.node('G', 'END', **oval_attr)

with dot.subgraph(name='cluster_main') as c:
    c.attr(
        label='PROGRAM POROBEM3D (Fortran 2008 + OpenMP + LAPACK ZGESV)',
        fontname='sans-serif',
        style='dashed,rounded',
        color='gray',
        bgcolor='#fafafa',
    )
    c.node('B', 'read_and_echo_input\n+ init_material_constants (Biot)\n+ precompute_elements_gauss\n(quad9 / tri6)', **node_attr)
    c.node('BB', 'poro3d.dat\n(FREQ / LAPLACE)', **file_attr)
    c.node('preF', **circle_attr)
    c.node('W', 'compute_wave_parameters\n(s -> kappa_dyn, rho_dyn, alpha_dyn\nzeta_1 [P2], zeta_2 [P1], zeta_3 [S])', **node_attr)
    c.node('C', 'assemble_gh_matrices (OpenMP)\n6x6/4x4, 12x12 near, 8x8 polar\n+ apply_boundary_conditions', **node_attr)
    c.node('D', 'solve_complex_system_static_safe\n(Equilibration + ZGESV\n+ RBM / p-null check if s = 0)', **node_attr)
    c.node('E', 'recover_boundary_and_internal\n(u_1..3, p, t_1..3, q_n)\n+ Traction-Recovery 3D (tot & eff)', **node_attr)
    c.node('F', 'write_frequency_output\n+ write_boundary_history\n+ write_snapshot_tables', **node_attr)
    c.node('FF', 'saidaPoro3D.dat,\ndisptra_bound.dat &\n*_3d.dat', **file_attr)
    c.node('postOUT', **circle_attr)

    c.edge('BB', 'B')
    c.edge('B', 'preF')
    c.edge('preF', 'W')
    c.edge('W', 'C')
    c.edge('C', 'D')
    c.edge('D', 'E')
    c.edge('E', 'F')
    c.edge('F', 'FF')
    c.edge('F', 'postOUT')
    c.edge('postOUT', 'preF', label='NEXT s / omega', fontname='sans-serif', fontsize='9')

dot.edge('AA', 'B', lhead='cluster_main')
dot.edge('postOUT', 'G', ltail='cluster_main')

with dot.subgraph(name='cluster_legend') as leg:
    leg.attr(label='Legend', fontname='sans-serif', color='black', style='solid', bgcolor='#ffffff')
    leg.node('leg_se', 'Start / End', **oval_attr)
    leg.node('leg_sub', 'Module Subroutine', **node_attr)
    leg.node('leg_file', 'Data / File', **file_attr)
    leg.edge('leg_se', 'leg_sub', style='invis')
    leg.edge('leg_sub', 'leg_file', style='invis')

dot.render('diagrama_graphviz', format='png', cleanup=True)
print("O diagrama foi exportado com sucesso como 'diagrama_graphviz.png'!")
