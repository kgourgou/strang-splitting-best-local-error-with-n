"""Run exact Singular certificates: uv run --with modal modal run modal_runs.py."""
from pathlib import Path
import modal
app=modal.App('strang-m67-exact-certificates')
image=modal.Image.debian_slim(python_version='3.12').apt_install('singular','--no-install-recommends')
@app.function(image=image,cpu=2,memory=16384,timeout=1800,max_containers=4)
def check(tag: str,program: str):
    import subprocess,time
    started=time.time()
    result=subprocess.run(['Singular','-q'],input=program,text=True,capture_output=True,timeout=1700)
    return tag,{'elapsed_seconds':time.time()-started,'returncode':result.returncode,
               'stdout':result.stdout,'stderr':result.stderr}
@app.local_entrypoint()
def main(prefix: str = ''):
    import json
    out=Path(__file__).resolve().parent
    tasks=[(p.stem,p.read_text()) for p in sorted(out.glob('*.sing')) if p.stem.startswith(prefix)]
    for tag,result in check.starmap(tasks,order_outputs=False):
        (out/f'{tag}_modal.json').write_text(json.dumps(result,indent=2)+'\n')
        print(tag,result['elapsed_seconds'],result['stdout'][-300:])
