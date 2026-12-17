"""
Gera a malha superficial quadrática 3D (.msh) no Gmsh a partir do arquivo .geo
definido em input_data.py (ou informado via argumento de linha de comando).
"""
import sys
from pathlib import Path
import gmsh


def generate_mesh(base_name: str | None = None) -> Path:
    if base_name is None:
        if len(sys.argv) > 1:
            base_name = sys.argv[1]
        else:
            try:
                import input_data
                base_name = input_data.input_data().get("file_name", "cubo")
            except Exception:
                base_name = "cubo"

    stem = base_name[:-4] if base_name.endswith((".geo", ".msh")) else base_name
    geo_path = Path(f"{stem}.geo")
    msh_path = Path(f"{stem}.msh")

    if not geo_path.exists():
        raise FileNotFoundError(f"Arquivo de geometria '{geo_path}' não encontrado.")

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.open(str(geo_path))
        # Malha superficial 2D imersa em 3D (quad9 e/ou tri6) para o MEC 3D
        gmsh.model.mesh.generate(2)
        gmsh.write(str(msh_path))
    finally:
        gmsh.finalize()

    print(f"Malha 3D '{msh_path}' gerada com sucesso a partir de '{geo_path}'!")
    return msh_path


if __name__ == "__main__":
    generate_mesh()
