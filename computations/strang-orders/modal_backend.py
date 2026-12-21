"""Modal adapter: one isolated task per preparation or exact existence query."""
from pathlib import Path
import time
import modal

ROOT=Path(__file__).resolve().parent
app=modal.App('strang-orders-parallel')
image=(modal.Image.debian_slim(python_version='3.12')
       .uv_pip_install('sympy==1.14.0','z3-solver==5.1.0','python-flint')
       .add_local_file(ROOT/'mk.py','/root/mk.py')
       .add_local_file(ROOT/'parallel_engine.py','/root/parallel_engine.py'))

@app.function(image=image,cpu=2,memory=16384,timeout=3600)
def preparation(parts):
    import parallel_engine as engine
    return engine.prepare_packed(parts)

@app.function(image=image,cpu=2,memory=16384,timeout=3600)
def query(data,job,timeout,seed):
    import parallel_engine as engine
    print('Exact query',engine.job_tag(job),flush=True)
    return engine.solve_memory(data,job,timeout,seed)

class ModalBackend:
    def __init__(self,args):
        self.args=args;self.context=app.run();self.context.__enter__()
        options={'cpu':args.cpus,'memory':args.memory,'max_containers':args.workers}
        self.prep=preparation.with_options(**options);self.query=query.with_options(**options)
        self.handles={}
    def prepare(self,parts,path):
        handle=self.prep.spawn(parts);self.handles[handle]=('prep',None);return handle
    def submit(self,path,job,args,out):
        import json
        handle=self.query.spawn(json.loads(Path(path).read_text()),job,args.timeout,args.seed)
        self.handles[handle]=('query',out);return handle
    def ready(self,handles):
        ready=[]
        for handle in handles:
            try:
                value=handle.get(timeout=0)
                kind,out=self.handles[handle];self.handles[handle]=(kind,out,value);ready.append(handle)
            except modal.exception.FunctionTimeoutError as error:
                self.handles[handle]=('error',None,error);ready.append(handle)
            except TimeoutError:pass
            except Exception as error:
                self.handles[handle]=('error',None,error);ready.append(handle)
        if not ready:time.sleep(.1)
        return ready
    def result(self,handle):
        from parallel_engine import commit_result
        kind,out,value=self.handles.pop(handle)
        if kind=='error':raise value
        return value if kind=='prep' else commit_result(out,value)
    def close(self):
        try:
            for handle in self.handles:
                try:handle.cancel(terminate_containers=True)
                except Exception:pass
        finally:self.context.__exit__(None,None,None)
