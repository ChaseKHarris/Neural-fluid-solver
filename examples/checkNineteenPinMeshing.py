"""Run the actual 19-pin mesh-only notebook and preserve numerical diagnostics."""
from pathlib import Path
import nbformat
from nbclient import NotebookClient

if __name__=="__main__":
    path=Path(__file__).with_name("nineteenPinBundle.ipynb")
    nb=nbformat.read(path,as_version=4)
    try:
        NotebookClient(nb,timeout=900,kernel_name="python3",resources={"metadata":{"path":str(path.parent)}}).execute()
    finally:
        for i,c in enumerate(nb.cells):
            for o in c.get("outputs",[]):
                if o.output_type=="stream": print(o.text,end="")
                elif o.output_type=="error": print(f"Notebook cell {i}: {o.ename}: {o.evalue}")
