"""
Pré-processador didático para o solver POROBEM3D
(MEC 3D Poroelastodinâmico Linear Acoplado de Biot nos domínios da Frequência e
de Laplace — elementos superficiais isoparamétricos quadráticos quad9 e tri6).

Funções principais:
  1. Lê a malha superficial quadrática 3D gerada pelo Gmsh (<file_name>.msh) via meshio.
  2. Converte a numeração local de nós do Gmsh (quad9) para a convenção anti-horária
     do MEC ([0, 4, 1, 5, 2, 6, 3, 7, 8]) e preserva tri6 ([0, 1, 2, 3, 4, 5]).
  3. Verifica automaticamente a topologia fechada 2-manifold e orienta todos os
     elementos para que a normal unitária externa aponte rigorosamente para FORA
     do sólido (BFS + volume orientado / ângulo sólido de Gauss, suportando cavidades).
  4. Seleciona automaticamente o nó monitorado (get_midpoint) na superfície alvo.
  5. Salva a visualização 3D em duas vistas das faces físicas (indicando drenagem
     ou impermeabilidade), normais externas, nó monitorado e pontos internos em
     'malha_cc.png'.
  6. Grava o arquivo de entrada 'poro3d.dat' compatível com porobem3d.f90
     (tanto para domain_type = 'frequency' quanto para 'laplace').
"""

from collections import deque
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import meshio
import input_data


# Permutações nodais Gmsh -> MEC e inversão de orientação (troca sinal da normal)
GMSH_TO_BEM_QUAD9 = np.array([0, 4, 1, 5, 2, 6, 3, 7, 8], dtype=int)
FLIP_BEM_QUAD9 = np.array([0, 7, 6, 5, 4, 3, 2, 1, 8], dtype=int)
FLIP_BEM_TRI6 = np.array([0, 2, 1, 5, 4, 3], dtype=int)

# Quadratura leve (3x3 para quad9, 3 pontos para tri6) para verificação de volume/ângulo sólido
_GL3_X = np.array([-np.sqrt(0.6), 0.0, np.sqrt(0.6)])
_GL3_W = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0])
_TRI3_XI1 = np.array([1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0])
_TRI3_XI2 = np.array([1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0])
_TRI3_W = np.array([1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0])


def _extract_complex_bc(val) -> complex:
    """Converte [Re, Im], complex ou float para número complexo Python."""
    if isinstance(val, (list, tuple, np.ndarray)):
        if len(val) >= 2:
            return complex(float(val[0]), float(val[1]))
        return complex(float(val[0]), 0.0)
    return complex(val)


def _eval_shape_and_derivs(ncone, xi1, xi2):
    """Avalia funções de forma e derivadas intrínsecas (mesma convenção do Fortran)."""
    if ncone == 9:
        N = np.array([
            0.25 * xi1 * xi2 * (xi1 - 1.0) * (xi2 - 1.0),
            0.50 * (1.0 - xi1**2) * xi2 * (xi2 - 1.0),
            0.25 * xi1 * xi2 * (xi1 + 1.0) * (xi2 - 1.0),
            0.50 * xi1 * (xi1 + 1.0) * (1.0 - xi2**2),
            0.25 * xi1 * xi2 * (xi1 + 1.0) * (xi2 + 1.0),
            0.50 * (1.0 - xi1**2) * xi2 * (xi2 + 1.0),
            0.25 * xi1 * xi2 * (xi1 - 1.0) * (xi2 + 1.0),
            0.50 * xi1 * (xi1 - 1.0) * (1.0 - xi2**2),
            (1.0 - xi1**2) * (1.0 - xi2**2),
        ])
        dN1 = np.array([
            0.25 * xi2 * (xi2 - 1.0) * (2.0 * xi1 - 1.0),
            -xi1 * xi2 * (xi2 - 1.0),
            0.25 * xi2 * (xi2 - 1.0) * (2.0 * xi1 + 1.0),
            0.50 * (1.0 - xi2**2) * (2.0 * xi1 + 1.0),
            0.25 * xi2 * (xi2 + 1.0) * (2.0 * xi1 + 1.0),
            -xi1 * xi2 * (xi2 + 1.0),
            0.25 * xi2 * (xi2 + 1.0) * (2.0 * xi1 - 1.0),
            0.50 * (1.0 - xi2**2) * (2.0 * xi1 - 1.0),
            -2.0 * xi1 * (1.0 - xi2**2),
        ])
        dN2 = np.array([
            0.25 * xi1 * (xi1 - 1.0) * (2.0 * xi2 - 1.0),
            0.50 * (1.0 - xi1**2) * (2.0 * xi2 - 1.0),
            0.25 * xi1 * (xi1 + 1.0) * (2.0 * xi2 - 1.0),
            -xi1 * xi2 * (xi1 + 1.0),
            0.25 * xi1 * (xi1 + 1.0) * (2.0 * xi2 + 1.0),
            0.50 * (1.0 - xi1**2) * (2.0 * xi2 + 1.0),
            0.25 * xi1 * (xi1 - 1.0) * (2.0 * xi2 + 1.0),
            -xi1 * xi2 * (xi1 - 1.0),
            -2.0 * xi2 * (1.0 - xi1**2),
        ])
    else:
        xi3 = 1.0 - xi1 - xi2
        N = np.array([
            xi1 * (2.0 * xi1 - 1.0),
            xi2 * (2.0 * xi2 - 1.0),
            xi3 * (2.0 * xi3 - 1.0),
            4.0 * xi1 * xi2,
            4.0 * xi2 * xi3,
            4.0 * xi3 * xi1,
        ])
        dN1 = np.array([
            4.0 * xi1 - 1.0,
            0.0,
            1.0 - 4.0 * xi3,
            4.0 * xi2,
            -4.0 * xi2,
            4.0 * (xi3 - xi1),
        ])
        dN2 = np.array([
            0.0,
            4.0 * xi2 - 1.0,
            1.0 - 4.0 * xi3,
            4.0 * xi1,
            4.0 * (xi3 - xi2),
            -4.0 * xi1,
        ])
    return N, dN1, dN2


def element_center_and_normal(elem_nodes, coordinates):
    """Retorna o ponto central físico e o vetor normal unitário externo do elemento MEC."""
    ncone = len(elem_nodes)
    pts = coordinates[elem_nodes]
    xi1, xi2 = (0.0, 0.0) if ncone == 9 else (1.0 / 3.0, 1.0 / 3.0)
    N, dN1, dN2 = _eval_shape_and_derivs(ncone, xi1, xi2)
    x_c = N @ pts
    t1 = dN1 @ pts
    t2 = dN2 @ pts
    cross = np.cross(t1, t2)
    jac = np.linalg.norm(cross)
    return x_c, cross / jac


def _elem_gauss_samples(elem_nodes, coordinates):
    """Gera amostras (x_gp, cross_vec * w) para integrais superficiais de volume/ângulo sólido."""
    ncone = len(elem_nodes)
    pts = coordinates[elem_nodes]
    samples_x = []
    samples_dA = []
    if ncone == 9:
        for i, xi1 in enumerate(_GL3_X):
            for j, xi2 in enumerate(_GL3_X):
                N, dN1, dN2 = _eval_shape_and_derivs(9, xi1, xi2)
                samples_x.append(N @ pts)
                samples_dA.append(np.cross(dN1 @ pts, dN2 @ pts) * (_GL3_W[i] * _GL3_W[j]))
    else:
        for k in range(3):
            N, dN1, dN2 = _eval_shape_and_derivs(6, _TRI3_XI1[k], _TRI3_XI2[k])
            samples_x.append(N @ pts)
            samples_dA.append(np.cross(dN1 @ pts, dN2 @ pts) * _TRI3_W[k])
    return np.asarray(samples_x), np.asarray(samples_dA)


def _directed_corner_edges(elem_nodes):
    """Retorna as arestas orientadas entre vértices de canto do elemento MEC."""
    if len(elem_nodes) == 9:
        corners = [elem_nodes[0], elem_nodes[2], elem_nodes[4], elem_nodes[6]]
    else:
        corners = [elem_nodes[0], elem_nodes[1], elem_nodes[2]]
    m = len(corners)
    return [(int(corners[i]), int(corners[(i + 1) % m])) for i in range(m)]


def _flip_element(elem_nodes):
    """Inverte a orientação nodal de um elemento MEC (invertendo sua normal externa)."""
    arr = np.asarray(elem_nodes, dtype=int)
    if len(arr) == 9:
        return arr[FLIP_BEM_QUAD9]
    return arr[FLIP_BEM_TRI6]


def orient_surface_elements(elements_bem, coordinates):
    """
    Garante que todas as superfícies fechadas da malha 3D tenham orientação
    consistente com normais apontando rigorosamente para FORA do sólido:
      1. Verifica topologia fechada 2-manifold (cada aresta compartilhada por 2 elementos).
      2. Propaga orientação consistente por BFS em cada componente conexa.
      3. Calcula o volume orientado V_c = (1/3) int (x . n) dGamma de cada casca.
      4. Detecta automaticamente cascas externas (V_c > 0) e eventuais cavidades
         internas (aninhamento ímpar via ângulo sólido de Gauss -> V_c < 0).
    """
    n_elem = len(elements_bem)
    oriented = [np.array(el, dtype=int, copy=True) for el in elements_bem]

    edge_map = {}
    for ie, el in enumerate(oriented):
        for u, v in _directed_corner_edges(el):
            key = (u, v) if u < v else (v, u)
            edge_map.setdefault(key, []).append((ie, u, v))

    open_edges = [k for k, lst in edge_map.items() if len(lst) != 2]
    if open_edges:
        raise ValueError(
            f"Malha superficial não fechada ou não-variedade: {len(open_edges)} arestas "
            f"não possuem exatamente 2 elementos adjacentes."
        )

    visited = np.zeros(n_elem, dtype=bool)
    components = []
    n_flipped_bfs = 0

    for start in range(n_elem):
        if visited[start]:
            continue
        comp = []
        queue = deque([start])
        visited[start] = True
        while queue:
            curr = queue.popleft()
            comp.append(curr)
            for u, v in _directed_corner_edges(oriented[curr]):
                key = (u, v) if u < v else (v, u)
                for nb, nu, nv in edge_map[key]:
                    if nb == curr or visited[nb]:
                        continue
                    if nu == u and nv == v:
                        oriented[nb] = _flip_element(oriented[nb])
                        n_flipped_bfs += 1
                    visited[nb] = True
                    queue.append(nb)
        components.append(comp)

    comp_samples = []
    comp_volumes = []
    comp_areas = []
    for comp in components:
        xs_list = []
        dA_list = []
        for ie in comp:
            sx, sdA = _elem_gauss_samples(oriented[ie], coordinates)
            xs_list.append(sx)
            dA_list.append(sdA)
        xs = np.vstack(xs_list)
        dA = np.vstack(dA_list)
        vol = float(np.sum(np.einsum('ij,ij->i', xs, dA)) / 3.0)
        area = float(np.sum(np.linalg.norm(dA, axis=1)))
        comp_samples.append((xs, dA))
        comp_volumes.append(vol)
        comp_areas.append(area)

    n_flipped_shell = 0
    for ic, comp in enumerate(components):
        xs_i, _ = comp_samples[ic]
        p_test = xs_i[0]
        nesting = 0
        for jc in range(len(components)):
            if jc == ic:
                continue
            xs_j, dA_j = comp_samples[jc]
            r_vec = xs_j - p_test[None, :]
            r_norm = np.linalg.norm(r_vec, axis=1)
            sign_j = 1.0 if comp_volumes[jc] >= 0.0 else -1.0
            omega = sign_j * float(np.sum(np.einsum('ij,ij->i', r_vec, dA_j) / (r_norm**3))) / (4.0 * np.pi)
            if abs(omega) > 0.5:
                nesting += 1

        desired_sign = 1.0 if (nesting % 2 == 0) else -1.0
        if comp_volumes[ic] * desired_sign < 0.0:
            for ie in comp:
                oriented[ie] = _flip_element(oriented[ie])
                n_flipped_shell += 1
            comp_volumes[ic] = -comp_volumes[ic]

    return oriented, {
        'n_components': len(components),
        'n_flipped_bfs': n_flipped_bfs,
        'n_flipped_shell': n_flipped_shell,
        'total_volume': float(sum(comp_volumes)),
        'total_area': float(sum(comp_areas)),
    }


def compute_inodes(file_name, bound_cond):
    """
    Lê <file_name>.msh, extrai todos os elementos quadráticos ('quad9' e 'triangle6'),
    converte a conectividade para o MEC, orienta automaticamente as normais externas
    e associa as condições de contorno complexas das Physical Surfaces.
    """
    msh_file = file_name if file_name.endswith('.msh') else file_name + '.msh'
    mesh = meshio.read(msh_file)
    coordinates = np.asarray(mesh.points, dtype=float)
    field_data = mesh.field_data

    elements_bem = []
    segments_list = []
    cell_types = []

    for ctype in ('quad9', 'triangle6'):
        if ctype in mesh.cells_dict and ctype in mesh.cell_data_dict.get('gmsh:physical', {}):
            cells = mesh.cells_dict[ctype]
            segs = mesh.cell_data_dict['gmsh:physical'][ctype]
            for cell, seg in zip(cells, segs):
                if ctype == 'quad9':
                    elements_bem.append(cell[GMSH_TO_BEM_QUAD9])
                else:
                    elements_bem.append(np.asarray(cell, dtype=int))
                segments_list.append(int(seg))
                cell_types.append(ctype)

    if not elements_bem:
        raise ValueError(
            f"Nenhum elemento quadrático ('quad9' ou 'triangle6') encontrado em '{msh_file}'."
        )

    bc_info = {}
    for key, value in bound_cond.items():
        if key not in field_data:
            raise KeyError(
                f"Physical Surface '{key}' definida em input_data() não encontrada em '{msh_file}'. "
                f"Grupos disponíveis: {list(field_data.keys())}"
            )
        bc_info[key] = {
            'segment': int(field_data[key][0]),
            'type_x': int(value['type_x']),
            'value_x': _extract_complex_bc(value['value_x']),
            'type_y': int(value['type_y']),
            'value_y': _extract_complex_bc(value['value_y']),
            'type_z': int(value['type_z']),
            'value_z': _extract_complex_bc(value['value_z']),
            'type_p': int(value['type_p']),
            'value_p': _extract_complex_bc(value['value_p']),
        }

    oriented_elements, orient_stats = orient_surface_elements(elements_bem, coordinates)
    unique_nodes = np.unique(np.concatenate([el for el in oriented_elements]))
    old_to_new = {int(old_idx): new_id for new_id, old_idx in enumerate(unique_nodes, start=1)}

    return {
        'nodes': unique_nodes,
        'old_to_new': old_to_new,
        'coordinates': coordinates,
        'elements_bem': oriented_elements,
        'segments': np.asarray(segments_list, dtype=int),
        'cell_types': cell_types,
        'bc_info': bc_info,
        'field_data': field_data,
        'orient_stats': orient_stats,
    }


def mount_bcs(segments, bc_info):
    """
    Associa a cada elemento superficial os 4 códigos (X, Y, Z, P) e valores
    complexos prescritos das condições de contorno.
    """
    num_elements = len(segments)
    type_bcs = np.zeros((num_elements, 4), dtype=np.int64)
    val_bcs = np.zeros((num_elements, 4), dtype=np.complex128)

    seg_to_bc = {d['segment']: d for d in bc_info.values()}
    for i, seg in enumerate(segments):
        if int(seg) not in seg_to_bc:
            raise KeyError(f"Elemento {i + 1} possui tag física {seg} sem condição de contorno.")
        d = seg_to_bc[int(seg)]
        type_bcs[i, :] = [d['type_x'], d['type_y'], d['type_z'], d['type_p']]
        val_bcs[i, :] = [d['value_x'], d['value_y'], d['value_z'], d['value_p']]

    return type_bcs, val_bcs


def get_midpoint(surface_name, computed_data_arg, target_coord=None):
    """
    Retorna o índice 1-based (usado no Fortran) do nó de contorno mais próximo ao
    centro geométrico da Physical Surface especificada (ou à coordenada explícita
    'target_coord', se informada).
    """
    coords = computed_data_arg['coordinates']
    old_to_new = computed_data_arg['old_to_new']

    if target_coord is not None:
        b_nodes = computed_data_arg['nodes']
        pts = coords[b_nodes]
        dists = np.linalg.norm(pts - np.asarray(target_coord, dtype=float), axis=1)
        best_gmsh = int(b_nodes[int(np.argmin(dists))])
        return old_to_new[best_gmsh], coords[best_gmsh]

    bc_info = computed_data_arg['bc_info']
    key = surface_name.strip().lower()
    if key == 'bottom' and 'botton' in bc_info and 'bottom' not in bc_info:
        key = 'botton'

    if key not in bc_info:
        matches = [k for k in bc_info if k.lower() == key]
        if matches:
            key = matches[0]
        else:
            raise ValueError(
                f"Superfície física '{surface_name}' inválida. Disponíveis: {list(bc_info.keys())}"
            )

    seg_tag = bc_info[key]['segment']
    elem_indices = np.where(computed_data_arg['segments'] == seg_tag)[0]
    if elem_indices.size == 0:
        raise ValueError(f"Nenhum elemento encontrado na superfície '{surface_name}'.")

    surf_nodes = np.unique(
        np.concatenate([computed_data_arg['elements_bem'][ie] for ie in elem_indices])
    )
    pts = coords[surf_nodes]
    surf_center = 0.5 * (pts.min(axis=0) + pts.max(axis=0))
    dists = np.linalg.norm(pts - surf_center, axis=1)
    best_gmsh = int(surf_nodes[int(np.argmin(dists))])
    return old_to_new[best_gmsh], coords[best_gmsh]


def _hydraulic_bc_label(bc_entry) -> str:
    """Formata etiqueta didática de drenagem/impermeabilidade para a legenda 3D."""
    if bc_entry is None:
        return ""
    tp = int(bc_entry['type_p'])
    vp = bc_entry['value_p']
    if tp == 0:
        if abs(vp) < 1e-14:
            return "drenado $p=0$"
        if abs(vp.imag) < 1e-14:
            return f"$p={vp.real:g}$"
        return f"$p$ prescr."
    if abs(vp) < 1e-14:
        return "impermeável $q_n=0$"
    if abs(vp.imag) < 1e-14:
        return f"$q_n={vp.real:g}$"
    return f"$q_n$ prescr."


def plot_mesh_physical_entities(
    computed_data,
    int_points=None,
    tracked_coord=None,
    save_filename='malha_cc.png',
    show_normals=True,
):
    """
    Renderiza em 3D (duas vistas complementares) todas as faces físicas da malha
    quadrática preservando nós de borda (8 nós em quad9 e 6 em tri6), indicando
    drenagem/impermeabilidade, vetores normais externos, o nó monitorado e os
    pontos internos no domínio.
    """
    coords = computed_data['coordinates']
    elements_bem = computed_data['elements_bem']
    segments = computed_data['segments']
    field_data = computed_data['field_data']
    bc_info = computed_data.get('bc_info', {})
    tag_to_name = {int(val[0]): name for name, val in field_data.items()}

    fig = plt.figure(figsize=(15.4, 7.0))
    views = [
        (121, 24, 38, '(a) Vista Isométrica Frontal (Faces + Normais)'),
        (122, 22, 218, '(b) Vista Isométrica Posterior (Faces Opostas)'),
    ]

    cmap = plt.get_cmap('tab10')
    unique_tags = sorted(set(int(s) for s in segments))
    b_coords = coords[computed_data['nodes']]
    mins = b_coords.min(axis=0)
    maxs = b_coords.max(axis=0)
    span = float(max(np.max(maxs - mins), 1e-6))
    pad = 0.14 * span

    centers = []
    normals = []
    if show_normals:
        for el in elements_bem:
            xc, nvec = element_center_and_normal(el, coords)
            centers.append(xc)
            normals.append(nvec)
        centers = np.asarray(centers)
        normals = np.asarray(normals)

    handles = []
    for v_idx, (subplot_spec, elev, azim, sub_title) in enumerate(views):
        ax = fig.add_subplot(subplot_spec, projection='3d')

        for idx_t, tag in enumerate(unique_tags):
            name = tag_to_name.get(tag, f'Tag {tag}')
            color = cmap(idx_t % 10)
            tag_verts = []
            n_q9 = 0
            n_t6 = 0

            for el, seg in zip(elements_bem, segments):
                if int(seg) != tag:
                    continue
                if len(el) == 9:
                    tag_verts.append(coords[el[:8]])
                    n_q9 += 1
                else:
                    tag_verts.append(coords[el[[0, 3, 1, 4, 2, 5]]])
                    n_t6 += 1

            if tag_verts:
                bc_entry = bc_info.get(name, None)
                is_drained = (bc_entry is not None and int(bc_entry['type_p']) == 0)
                face_alpha = 0.65 if is_drained else (0.32 if name.lower() in ('outer', 'front', 'right') else 0.50)
                edge_col = '#003f5c' if is_drained else '#222222'
                poly = Poly3DCollection(
                    tag_verts,
                    facecolors=color,
                    edgecolors=edge_col,
                    linewidths=0.75 if is_drained else 0.55,
                    alpha=face_alpha,
                )
                ax.add_collection3d(poly)
                if v_idx == 0:
                    parts = []
                    if n_q9 > 0:
                        parts.append(f"{n_q9} quad9")
                    if n_t6 > 0:
                        parts.append(f"{n_t6} tri6")
                    hyd_str = _hydraulic_bc_label(bc_entry)
                    desc = f"{', '.join(parts)}" + (f" | {hyd_str}" if hyd_str else "")
                    handles.append(
                        mpatches.Patch(
                            facecolor=color,
                            edgecolor=edge_col,
                            alpha=max(face_alpha, 0.55),
                            label=f"{name} ({desc})",
                        )
                    )

        if show_normals and len(centers) > 0:
            arrow_len = 0.095 * span
            ax.quiver(
                centers[:, 0], centers[:, 1], centers[:, 2],
                normals[:, 0] * arrow_len, normals[:, 1] * arrow_len, normals[:, 2] * arrow_len,
                color='#2b2b2b', linewidth=0.75, arrow_length_ratio=0.30, alpha=0.85,
            )
            if v_idx == 0:
                handles.append(
                    Line2D([0], [0], color='#2b2b2b', lw=1.2, label=r'Normais externas $\mathbf{n}$')
                )

        if tracked_coord is not None:
            tc = np.asarray(tracked_coord, dtype=float)
            ax.scatter(
                [tc[0]], [tc[1]], [tc[2]],
                color='gold', edgecolors='black', linewidths=0.9,
                marker='*', s=170, depthshade=False, zorder=12,
            )
            if v_idx == 0:
                handles.append(
                    Line2D(
                        [0], [0], marker='*', color='w',
                        markerfacecolor='gold', markeredgecolor='black', markersize=10.5,
                        label='Nó monitorado',
                    )
                )

        if int_points is not None and len(int_points) > 0:
            ipts = np.asarray(int_points, dtype=float)
            ax.scatter(
                ipts[:, 0], ipts[:, 1], ipts[:, 2],
                color='#b30000', edgecolors='white', linewidths=0.5,
                s=52, depthshade=False, zorder=10,
            )
            if v_idx == 0:
                handles.append(
                    Line2D(
                        [0], [0], marker='o', color='w',
                        markerfacecolor='#b30000', markeredgecolor='white', markersize=7.5,
                        label=f"Pontos internos ({len(ipts)} pt{'s' if len(ipts) > 1 else ''})",
                    )
                )

        ax.set_xlim(mins[0] - pad, maxs[0] + pad)
        ax.set_ylim(mins[1] - pad, maxs[1] + pad)
        ax.set_zlim(mins[2] - pad, maxs[2] + pad)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.zaxis.set_major_locator(MaxNLocator(5))
        ax.set_box_aspect([1, 1, 1])
        ax.view_init(elev=elev, azim=azim)
        ax.set_xlabel('$x_1$', fontsize=10.5, labelpad=6)
        ax.set_ylabel('$x_2$', fontsize=10.5, labelpad=6)
        ax.set_zlabel('$x_3$', fontsize=10.5, labelpad=6)
        ax.set_title(sub_title, fontsize=11.2, pad=10)

    n_q9_tot = sum(1 for t in computed_data['cell_types'] if t == 'quad9')
    n_t6_tot = sum(1 for t in computed_data['cell_types'] if t == 'triangle6')
    fig.suptitle(
        f"POROBEM3D — Malha 3D Quadrática ({len(computed_data['nodes'])} nós, "
        f"{n_q9_tot} quad9 + {n_t6_tot} tri6) — Condições Hidromecânicas, Normais e Pontos Internos",
        fontsize=12.4, y=0.98,
    )

    if handles:
        fig.legend(
            handles=handles,
            loc='lower center',
            bbox_to_anchor=(0.5, -0.04),
            ncol=min(len(handles), 3),
            title='Entidades Físicas (Gmsh — Drenagem / Impermeabilidade), Normais e Monitoramento',
            fontsize=8.8,
            title_fontsize=9.6,
            frameon=True,
        )

    plt.tight_layout(rect=[0.0, 0.12, 1.0, 0.94])
    if save_filename:
        plt.savefig(save_filename, dpi=300, bbox_inches='tight')
        print(f"Visualização 3D da malha e condições de contorno salva em '{save_filename}'!")
    plt.close(fig)


def show_problem(computed_data, int_points=None, tracked_coord=None, output_file='malha_cc.png'):
    """Alias compatível com a nomenclatura dos repositórios do MEC para plot_mesh_physical_entities."""
    plot_mesh_physical_entities(
        computed_data,
        int_points=int_points,
        tracked_coord=tracked_coord,
        save_filename=output_file,
        show_normals=True,
    )


def _fmt_real(val: float) -> str:
    v = 0.0 if abs(float(val)) < 1e-15 else float(val)
    return f"{v:.12e}"


def _fmt_complex(cval: complex) -> str:
    return f"({_fmt_real(np.real(cval))},{_fmt_real(np.imag(cval))})"


def create_poroelastic_input_file(
    filename,
    inp_data,
    bound_node=None,
    surface_name="top",
    computed_data_arg=None,
    type_bcs_arg=None,
    val_bcs_arg=None,
    frequencies=None,
    laplace_s=None,
    int_points=None,
    title=None,
):
    """
    Grava o arquivo de entrada 'poro3d.dat' para o solver Fortran 2008 (porobem3d.f90):
      1. TITLE
      2. DOMAIN_MODE ('FREQ' ou 'LAPLACE')
      3. NP  NE  LN  NFR
      4. G  NU  RHOS  RHOF  RHOAD  PORO  B  Q  R  (9 constantes físicas de Biot)
      5. AFR(1..NFR) em modo FREQ, ou pares complexos (Re(s),Im(s)) em modo LAPLACE
      6. NODE_ID  X  Y  Z  (1..NP)
      7. ELEM_ID  NCONE  CONN(1..NCONE)  (1..NE; quad9=9 ou tri6=6)
      8. Condições de contorno complexas (4 linhas por elemento: X, Y, Z, P)
      9. Coordenadas dos pontos internos CX  CY  CZ  (se LN > 0)
     10. Última linha: NODE_OUT (índice 1-based monitorado em disptra_bound.dat)
    """
    data = (
        computed_data_arg
        if computed_data_arg is not None
        else compute_inodes(inp_data['file_name'], inp_data['bound_cond'])
    )

    coordinates = data['coordinates']
    boundary_nodes = data['nodes']
    old_to_new = data['old_to_new']
    elements_bem = data['elements_bem']
    segments = data['segments']

    num_nodes = len(boundary_nodes)
    num_elements = len(elements_bem)

    if type_bcs_arg is None or val_bcs_arg is None:
        tbcs, vbcs = mount_bcs(segments, data['bc_info'])
    else:
        tbcs, vbcs = type_bcs_arg, val_bcs_arg

    if bound_node is not None:
        node_to_save = int(bound_node)
    else:
        node_to_save, _ = get_midpoint(
            inp_data.get('target_surface', surface_name),
            data,
            target_coord=inp_data.get('target_coord', None),
        )

    domain_type = str(inp_data.get('domain_type', 'frequency')).strip().lower()
    if domain_type in ('laplace', 'lapl'):
        domain_mode = 'LAPLACE'
        s_vals = np.asarray(
            laplace_s if laplace_s is not None else inp_data['laplace_s'],
            dtype=np.complex128,
        ).ravel()
        num_spec = s_vals.size
    else:
        domain_mode = 'FREQ'
        freqs = np.asarray(
            frequencies if frequencies is not None else inp_data['frequencies'],
            dtype=float,
        ).ravel()
        num_spec = freqs.size

    raw_ipts = int_points if int_points is not None else inp_data.get('int_points', [])
    if raw_ipts is None or len(raw_ipts) == 0:
        ipts = np.empty((0, 3), dtype=float)
    else:
        ipts = np.atleast_2d(np.asarray(raw_ipts, dtype=float))[:, :3]
    num_internal = ipts.shape[0]

    job_title = (title if title is not None else inp_data.get('title', 'POROBEM3D ANALYSIS')).strip()[:120]

    poisson_ratio = float(inp_data['nu'])
    shear_modulus = (
        float(inp_data['G'])
        if 'G' in inp_data
        else float(inp_data['E']) / (2.0 * (1.0 + poisson_ratio))
    )
    rhos = float(inp_data['rhos'])
    rhof = float(inp_data['rhof'])
    rhoad = float(inp_data['rhoad'])
    poro = float(inp_data['poro'])
    sb = float(inp_data['b'])
    bq = float(inp_data['Q'])
    br = float(inp_data['R'])

    with open(filename, 'w', encoding='utf-8', newline='\n') as f:
        # 1. Título e domínio espectral
        f.write(f"{job_title}\n")
        f.write(f"{domain_mode}\n")

        # 2. Dimensões da malha e espectro
        f.write(f" {num_nodes} {num_elements} {num_internal} {num_spec}\n")

        # 3. 9 propriedades físicas poroelásticas de Biot
        mat_vals = [shear_modulus, poisson_ratio, rhos, rhof, rhoad, poro, sb, bq, br]
        f.write(" " + "  ".join(_fmt_real(v) for v in mat_vals) + "\n")

        # 4. Frequências angulares ou parâmetros complexos de Laplace s
        if domain_mode == 'FREQ':
            for i in range(0, num_spec, 5):
                chunk = freqs[i : i + 5]
                f.write(" " + "  ".join(_fmt_real(fr) for fr in chunk) + "\n")
        else:
            for s_v in s_vals:
                f.write(f" {_fmt_complex(s_v)}\n")

        # 5. Coordenadas cartesianas dos NP nós de contorno (1-based)
        for old_idx in boundary_nodes:
            nid = old_to_new[int(old_idx)]
            x, y, z = coordinates[old_idx]
            f.write(f" {nid:6d} {_fmt_real(x)} {_fmt_real(y)} {_fmt_real(z)}\n")

        # 6. Conectividades dos elementos (quad9 ou tri6)
        for ie, el in enumerate(elements_bem, start=1):
            ncone = len(el)
            nodes_str = " ".join(str(old_to_new[int(idx)]) for idx in el)
            f.write(f" {ie:5d} {ncone:2d} {nodes_str}\n")

        # 7. Condições de contorno complexas por elemento (4 linhas: X, Y, Z, P)
        for ie, el in enumerate(elements_bem, start=1):
            ncone = len(el)
            for dof in range(4):
                cstr = _fmt_complex(vbcs[ie - 1, dof])
                val_str = " ".join(cstr for _ in range(ncone))
                f.write(f" {ie:5d} {int(tbcs[ie - 1, dof]):1d} {val_str}\n")

        # 8. Pontos internos (se LN > 0)
        for cx, cy, cz in ipts:
            f.write(f" {_fmt_real(cx)} {_fmt_real(cy)} {_fmt_real(cz)}\n")

        # 9. Última linha: nó monitorado em disptra_bound.dat
        f.write(f" {node_to_save}\n")

    print(
        f"Arquivo '{filename}' gerado com sucesso "
        f"({domain_mode}, {num_nodes} nós, {num_elements} elementos, "
        f"{num_spec} pontos espectrais, nó monitorado = {node_to_save})!"
    )
    return node_to_save


if __name__ == "__main__":
    inp_data = input_data.input_data()

    # Gera ou atualiza automaticamente o arquivo .msh caso o .geo seja mais recente
    _stem = (
        inp_data['file_name'][:-4]
        if inp_data['file_name'].endswith(('.geo', '.msh'))
        else inp_data['file_name']
    )
    _geo_path = Path(f"{_stem}.geo")
    _msh_path = Path(f"{_stem}.msh")
    if _geo_path.exists() and (not _msh_path.exists() or _geo_path.stat().st_mtime > _msh_path.stat().st_mtime):
        import gen_mesh
        gen_mesh.generate_mesh(_stem)

    computed_data = compute_inodes(inp_data['file_name'], inp_data['bound_cond'])
    type_bcs, val_bcs = mount_bcs(computed_data['segments'], computed_data['bc_info'])

    target_surface = inp_data.get('target_surface', 'top')
    selected_node, selected_coord = get_midpoint(
        target_surface,
        computed_data,
        target_coord=inp_data.get('target_coord', None),
    )

    st = computed_data['orient_stats']
    n_q9 = sum(1 for t in computed_data['cell_types'] if t == 'quad9')
    n_t6 = sum(1 for t in computed_data['cell_types'] if t == 'triangle6')
    int_points = np.asarray(inp_data.get('int_points', []), dtype=float)
    if int_points.size == 0:
        int_points = np.empty((0, 3), dtype=float)

    print("=" * 76)
    print(" Pré-processamento POROBEM3D (MEC 3D Poroelastodinâmico Acoplado de Biot)")
    print(f"   Modo espectral       : {inp_data.get('domain_type', 'frequency').upper()}")
    print(f"   Nós de contorno      : {len(computed_data['nodes'])} ({4 * len(computed_data['nodes'])} GDL)")
    print(f"   Elementos quadráticos: {len(type_bcs)} ({n_q9} quad9 + {n_t6} tri6)")
    print(f"   Pontos internos      : {len(int_points)}")
    print(
        f"   Cascas fechadas      : {st['n_components']} "
        f"(reorientados: {st['n_flipped_bfs']} BFS, {st['n_flipped_shell']} casca)"
    )
    print(f"   Área / Volume        : {st['total_area']:.6f} / {st['total_volume']:.6f}")
    print(
        f"   Superfície '{target_surface}' -> Nó monitorado = {selected_node} em "
        f"({selected_coord[0]:.4f}, {selected_coord[1]:.4f}, {selected_coord[2]:.4f})"
    )
    if 'alpha' in inp_data and 'M_u' in inp_data:
        print(
            f"   Biot (dren / não-dr) : alpha = {inp_data['alpha']:.5f} | M_d = {inp_data['M_d']:.3f} | "
            f"M_u = {inp_data['M_u']:.3f} | w1 = {inp_data['w1']:.6f}"
        )
    print("=" * 76)

    show_problem(
        computed_data,
        int_points=int_points,
        tracked_coord=selected_coord,
        output_file='malha_cc.png',
    )

    input_dat_name = inp_data.get('dat_file', 'poro3d.dat')
    create_poroelastic_input_file(
        input_dat_name,
        inp_data,
        bound_node=selected_node,
        computed_data_arg=computed_data,
        type_bcs_arg=type_bcs,
        val_bcs_arg=val_bcs,
    )
