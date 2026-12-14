"""Execute the actual seven-pin notebook through meshing in a Jupyter kernel.

No reduced geometry, seed settings, refinement budget, or plot substitutions.
The subsequent CFD cells are deliberately excluded.
Run directly with Python from an installed repository environment.
"""
from pathlib import Path
import nbformat
from nbclient import NotebookClient

NOTEBOOK = Path(__file__).with_name("sevenPinBundle.ipynb")
STOP_HEADING = "## 4. Boundary conditions and solver settings"


def check():
    notebook = nbformat.read(NOTEBOOK, as_version=4)
    stop = next(i for i, cell in enumerate(notebook.cells)
                if cell.cell_type == "markdown" and cell.source.startswith(STOP_HEADING))
    notebook.cells = notebook.cells[:stop]
    notebook.cells.append(nbformat.v4.new_code_cell("""
assert len(section_meshes) == 4
assert len(layers.layers) >= 5
assert mesh.cellCount == layers.template.cellCount * (len(layers.layers) - 1)
assert np.array_equal(mesh.points, np.vstack([
    layer.nodeCoordinates(np.arange(layer.nodeCount)) for layer in layers.layers
]))
for elevation, layer in section_meshes.items():
    q = qualityDiagnostics(layer)
    assert np.all(np.isfinite(q['quality'])) and np.all(q['measure'] > 0)
    assert layer.faceTopology().componentCount == 1
    assert len(layer.metrics['inflationZones']) == 7
    assert all(z['acceptedColumns'] > 0 for z in layer.metrics['inflationZones'])
    print(f'CHECK independent z={elevation*1000:.3f} mm: '
          f'nodes={layer.nodeCount}, triangles={layer.cellCount}, '
          f'q_min={q["quality"].min():.8g}, q_p01={np.quantile(q["quality"], .01):.8g}, '
          f'accepted_columns={sum(z["acceptedColumns"] for z in layer.metrics["inflationZones"])}, '
          f'rejected_columns={sum(z["rejectedColumns"] for z in layer.metrics["inflationZones"])}')
for layer in layers.layers:
    q = qualityDiagnostics(layer)
    assert np.all(q['measure'] > 0)
    assert np.array_equal(layer.cells, layers.template.cells)
    print(f'CHECK matching z={layer.coordinate*1000:.3f} mm: '
          f'triangles={layer.cellCount}, q_min={q["quality"].min():.8g}')
assert np.all(np.isfinite(quality['quality']))
assert np.all(quality['minimumDeterminant'] > 0)
assert mesh.faceTopology().componentCount == 1
assert all(len(mesh.surface(wire).facets) > 0 for wire in wires)
assert all(len(mesh.surface(pin).facets) > 0 for pin in pins)
print(f'CHECK prism: nodes={mesh.nodeCount}, cells={mesh.cellCount}, '
      f'layers={len(layers.layers)}, q_min={quality["quality"].min():.8g}, '
      f'q_p01={np.quantile(quality["quality"], .01):.8g}, '
      f'min_jacobian={quality["minimumDeterminant"].min():.8g}, '
      f'target_met={mesh.metrics["qualityTargetMet"]}')
assert min(layer.metrics['minimumTriangleQuality'] for layer in layers.layers) > 0.3
print('SEVEN_PIN_NOTEBOOK_MESHING_PASS')
"""))
    try:
        NotebookClient(notebook, timeout=600, kernel_name="python3",
                       resources={"metadata": {"path": str(NOTEBOOK.parent)}}).execute()
    finally:
        for i, cell in enumerate(notebook.cells):
            if cell.cell_type != "code":
                continue
            for output in cell.get("outputs", []):
                if output.output_type == "stream":
                    print(output.text, end="")
                elif output.output_type == "error":
                    print(f"Notebook cell {i}: {output.ename}: {output.evalue}")
            images = sum("image/png" in o.get("data", {}) or "image/svg+xml" in o.get("data", {})
                         for o in cell.get("outputs", []))
            if images:
                print(f"Notebook cell {i}: rendered {images} figures")


if __name__ == "__main__":
    check()
