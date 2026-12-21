"""Cached rational operators and independent process/Modal searches for mk.py."""
import argparse,collections,hashlib,json,math,os,time,traceback,uuid
from concurrent.futures import ProcessPoolExecutor,wait,FIRST_COMPLETED
import multiprocessing as mp
from pathlib import Path
import sympy as sp
import z3
import mk

CASE_VERSION='cyclic-projection-v1'
QUERY_VERSION='coordinate-krylov-v1'

def atomic_text(path,text):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name(path.name+f'.{os.getpid()}.{uuid.uuid4().hex}.tmp')
    temporary.write_text(text);os.replace(temporary,path)

def save_json(path,data):atomic_text(path,json.dumps(data,indent=2)+'\n')
def digest(data):return hashlib.sha256(json.dumps(data,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def matrix_data(M):return {'rows':M.rows,'cols':M.cols,'entries':list(map(str,M))}
def matrix_from(data):return sp.Matrix(data['rows'],data['cols'],[sp.Rational(x) for x in data['entries']])

def optimize_case(case):
    """K_i is projected ad_bi; E_i detects leaving the centralizer in W."""
    d=sum(case['parts']);Z=sp.Matrix.hstack(*(sp.Matrix(list(v)) for v in case['zs']))
    W=case['W'];rows=list(Z.T.rref()[1])
    inverse=Z.extract(rows,range(Z.cols)).inv(method='DM')
    HW=sp.Matrix.hstack(*(sp.Matrix(list(mk.comm(case['N'],sp.Matrix(d,d,W[:,j]))))
                           for j in range(W.cols)))
    exit_rows=list(HW.T.rref()[1])
    K=[];E=[]
    for b in case['bs']:
        TZ=sp.Matrix.hstack(*(sp.Matrix(list(mk.comm(b,v))) for v in case['zs']))
        K.append(inverse*TZ.extract(rows,range(Z.cols)))
        HTZ=sp.Matrix.hstack(*(sp.Matrix(list(mk.comm(case['N'],sp.Matrix(d,d,TZ[:,j]))))
                             for j in range(TZ.cols)))
        E.append(HTZ.extract(exit_rows,range(Z.cols)))
    case.update(K=K,E=E,x0=inverse*sp.Matrix(list(case['N'])).extract(rows,[0]),
                projection_rows=rows,exit_rows=exit_rows)
    assert len(exit_rows)==W.cols-case['c']
    return case

def pack_case(case):
    data={'schema':CASE_VERSION,'sympy_version':sp.__version__,
            'parts':list(case['parts']),'upper':case['upper'],'c':case['c'],'Wdim':case['Wdim'],
            'N':matrix_data(case['N']),'W':matrix_data(case['W']),'x0':matrix_data(case['x0']),
            **{key:[matrix_data(M) for M in case[key]] for key in ['bs','zs','K','E']},
            'projection_rows':case['projection_rows'],'exit_rows':case['exit_rows']}
    data['case_hash']=digest(data)
    return data

def unpack_case(data):
    assert data['schema']==CASE_VERSION and data['sympy_version']==sp.__version__
    return {**data,**{key:matrix_from(data[key]) for key in ['N','W','x0']},
            **{key:[matrix_from(M) for M in data[key]] for key in ['bs','zs','K','E']}}

def case_path(cache,parts):
    key=digest([CASE_VERSION,sp.__version__,parts])[:16]
    return Path(cache)/('_'.join(map(str,parts))+'_'+key+'.json')

def read_cached_case(path):
    if not path.exists():return None
    try:
        data=json.loads(path.read_text())
        valid_hash=('case_hash' not in data or data['case_hash']==digest({k:v for k,v in data.items() if k!='case_hash'}))
        if valid_hash and data['schema']==CASE_VERSION and data['sympy_version']==sp.__version__:return data
    except (OSError,ValueError,KeyError):pass
    return None

def prepare_local(parts,path,force=False):
    data=None if force else read_cached_case(Path(path))
    if data is None:
        data=prepare_packed(parts)
        save_json(path,data)
    return data

def prepare_packed(parts):
    case=mk.prepare(tuple(parts));n=sum(parts)+1
    lower=max(2*(n//2)+1,9 if n>=7 else 0)
    if case['upper']<=lower:
        # No query above the known lower bound can use this case; skip its tensors.
        case.update(K=[],E=[],x0=sp.zeros(0,1),projection_rows=[],exit_rows=[])
    else:optimize_case(case)
    return pack_case(case)

def operator_expression(matrices,variables):
    """Precompute sparse linear entries once; share their Z3 ASTs across stages."""
    r=matrices[0].rows;c=matrices[0].cols;rows=[]
    for i in range(r):
        row=[]
        for j in range(c):
            terms=[mk.rational(M[i,j])*v for M,v in zip(matrices,variables) if M[i,j]!=0]
            if terms:row.append((j,z3.simplify(mk.sum_expr(terms))))
        rows.append(row)
    return rows

def action(operator,vector):
    return [z3.simplify(mk.sum_expr(coefficient*vector[j] for j,coefficient in row))
            for row in operator]

def build_query(case,p,timeout,seed=0):
    d=sum(case['parts']);variables=[z3.Real(f'b{i}') for i in range(len(case['bs']))]
    B=mk.linear_matrix(case['bs'],variables,d)
    N=[[mk.rational(case['N'][i,j]) for j in range(d)] for i in range(d)]
    solver=z3.SolverFor('QF_NRA');solver.set(random_seed=seed)
    if timeout:solver.set(timeout=round(timeout*1000))
    K=operator_expression(case['K'],variables);E=operator_expression(case['E'],variables)
    previous=action(K,[mk.rational(x) for x in case['x0']])
    for r in range(2,p-2):
        # H T^2 N=0 follows from H T N=0 by Jacobi; no constraint needed at r=2.
        if r>=3:
            solver.add(*[x==0 for x in action(E,previous) if not mk.exact_true(x==0)])
        current=[z3.Real(f'k{r}_{i}') for i in range(case['c'])]
        solver.add(*[x==y for x,y in zip(current,action(K,previous))])
        previous=current
    solver.add(z3.Or(*[x!=0 for x in action(E,previous)]))
    return solver,B,N

def job_tag(job):return f"p{job['order']}_"+'_'.join(map(str,job['parts']))
def job_fingerprint(data,p):return digest([QUERY_VERSION,z3.get_version_string(),data.get('case_hash') or digest(data),p])

_QUERY_CASES={}
def query_case(data):
    key=data.get('case_hash') or digest(data)
    if key not in _QUERY_CASES:
        if 'case_hash' in data:
            assert key==digest({k:v for k,v in data.items() if k!='case_hash'})
        if len(_QUERY_CASES)>=32:_QUERY_CASES.pop(next(iter(_QUERY_CASES)))
        _QUERY_CASES[key]={**data,**{k:matrix_from(data[k]) for k in ['N','x0']},
                           **{k:[matrix_from(M) for M in data[k]] for k in ['bs','K','E']}}
    return _QUERY_CASES[key]

def solve_memory(data,job,timeout,seed,on_query=None):
    """No numerical candidates: a SAT record is emitted only after exact verification."""
    started=time.monotonic();artifacts={}
    record={'order':job['order'],'partition':job['parts'],'tag':job_tag(job),
            'fingerprint':job_fingerprint(data,job['order']),
            'timeout_limit':timeout,'seed':seed,'solver_version':z3.get_version_string()}
    try:
        case=query_case(data)
        solver,B,N=build_query(case,job['order'],timeout,seed)
        artifacts['smt2']=solver.to_smt2()
        record['query_hash']=hashlib.sha256(artifacts['smt2'].encode()).hexdigest()
        if on_query is not None:on_query(artifacts['smt2'])
        record['build_seconds']=time.monotonic()-started
        before=time.monotonic();result=solver.check();record['solve_seconds']=time.monotonic()-before
        record['result']=str(result)
        if result==z3.unknown:record['reason']=solver.reason_unknown()
        elif result==z3.sat:
            model=solver.model()
            b=[[z3.simplify(model.eval(x,model_completion=True)) for x in row] for row in B]
            before=time.monotonic();mk.verify_reduced(b,N,job['order'])
            witness=mk.markov_witness(b,N,job['order'])
            artifacts['witness']=witness;artifacts['model']=model.sexpr()+'\n'
            record['witness_verified']=True;record['witness_hash']=digest(witness)
            record['verify_seconds']=time.monotonic()-before
        record['statistics']=str(solver.statistics())
    except Exception as error:
        record.update(result='error',reason=str(error),traceback=traceback.format_exc())
    record['seconds']=time.monotonic()-started
    return {'record':record,'artifacts':artifacts}

def exact_record_valid(out,record):
    try:
        query=(Path(out)/(record['tag']+'.smt2')).read_bytes()
        if hashlib.sha256(query).hexdigest()!=record['query_hash']:return False
        if record['result']=='unsat':return True
        if record['result']=='sat' and record.get('witness_verified'):
            witness=json.loads((Path(out)/record['witness']).read_text())
            return digest(witness)==record['witness_hash']
    except (OSError,ValueError,KeyError):pass
    return False

def write_query_before_solver(out,job,text):
    out=Path(out);tag=job_tag(job);path=out/(tag+'.smt2')
    try:
        previous=json.loads((out/(tag+'_result.json')).read_text())
        if exact_record_valid(out,previous):
            path=out/f'{tag}_building_retry_{uuid.uuid4().hex}.smt2'
    except (OSError,ValueError):pass
    atomic_text(path,text)

def commit_result(out,result):
    record=result['record'];tag=record['tag'];artifacts=result['artifacts'];out=Path(out)
    previous_path=out/f'{tag}_result.json'
    if previous_path.exists():
        try:
            previous=json.loads(previous_path.read_text())
            exact=exact_record_valid(out,previous)
            if exact and previous.get('fingerprint')==record.get('fingerprint') and record['result'] in ['unknown','error']:
                stem=f'{tag}_attempt_{uuid.uuid4().hex}'
                if 'smt2' in artifacts:atomic_text(out/(stem+'.smt2'),artifacts['smt2'])
                save_json(out/(stem+'.json'),record)
                return previous # A stalled retry cannot erase an existing exact answer.
        except (OSError,ValueError):pass
    if 'smt2' in artifacts:atomic_text(out/f'{tag}.smt2',artifacts['smt2'])
    if 'model' in artifacts:atomic_text(out/f'{tag}_model.smt2',artifacts['model'])
    if 'witness' in artifacts:
        save_json(out/f'{tag}_witness.json',artifacts['witness'])
        record['witness']=f'{tag}_witness.json'
    # Commit record last: interrupted writes never count as completed queries.
    save_json(out/f'{tag}_result.json',record)
    return record

def solve_local(path,job,timeout,seed,out):
    return commit_result(out,solve_memory(json.loads(Path(path).read_text()),job,timeout,seed,
                         on_query=lambda text:write_query_before_solver(out,job,text)))

class LocalBackend:
    def __init__(self,args):
        self.force=not args.use_cache
        self.pool=ProcessPoolExecutor(max_workers=args.workers,mp_context=mp.get_context('spawn'))
    def prepare(self,parts,path):return self.pool.submit(prepare_local,parts,str(path),self.force)
    def submit(self,path,job,args,out):
        return self.pool.submit(solve_local,str(path),job,args.timeout,args.seed,str(out))
    def ready(self,handles):return list(wait(handles,timeout=.1,return_when=FIRST_COMPLETED).done)
    def result(self,handle):return handle.result()
    def close(self):
        # Public worker termination on Python 3.14; scoped fallback for earlier runtimes.
        if hasattr(self.pool,'terminate_workers'):self.pool.terminate_workers();return
        processes=list((self.pool._processes or {}).values())
        self.pool.shutdown(wait=False,cancel_futures=True)
        for process in processes:
            if process.is_alive():process.terminate()
        for process in processes:process.join(timeout=1)

def reusable_record(out,job,data,args):
    path=Path(out)/(job_tag(job)+'_result.json')
    if not args.resume or not path.exists():return None
    try:
        record=json.loads(path.read_text())
        if record['fingerprint']!=job_fingerprint(data,job['order']):return None
        status=record['result']
        if status in ['sat','unsat']:
            if not exact_record_valid(out,record):return None
        elif status=='unknown':
            old=record['timeout_limit'];new=args.timeout
            longer=(old!=0 and (new==0 or new>old))
            if record.get('interrupted') or args.retry_unknown or longer or args.seed!=record['seed']:return None
        else:return None
        return record
    except (OSError,ValueError,KeyError):return None

def aggregate(n,lower,jobs,records,pruned,cases):
    sats=[record for record in records.values() if record['result']=='sat' and record.get('witness_verified')]
    best=max([lower]+[record['order'] for record in sats])
    unresolved=[job['order'] for job in jobs if job['order']>best and
                records.get(job_tag(job),{}).get('result')!='unsat']
    upper=max([best]+unresolved)
    exact=(upper==best)
    answer={'n':n,'M':best if exact else None,'status':
            ('exact_solver_result' if records else 'exact_linear_algebra') if exact else 'unknown',
            'lower_bound':best,'upper_bound':upper,'formal_proof':False,
            'queries':sorted(records.values(),key=lambda r:(-r['order'],r['partition'])),
            'pruned_partitions':pruned,
            'partition_bounds':[{'partition':case['parts'],'upper_order':case['upper']} for case in cases],
            'counts':dict(collections.Counter(record['result'] for record in records.values())),
            'unresolved_above_lower_bound':len(unresolved),
            'unstarted_or_running':sum(job_tag(job) not in records and job['order']>best for job in jobs),
            'solver_version':z3.get_version_string()}
    if sats:
        witness=max(sats,key=lambda r:r['order']);answer['witness']=witness['witness']
    return answer

def order_jobs(jobs,data_by_part,strategy):
    def complexity(job):return len(data_by_part[tuple(job['parts'])][1]['bs'])
    descending=sorted(jobs,key=lambda j:(-j['order'],complexity(j),j['parts']))
    if strategy=='descending':return descending
    ascending=sorted(jobs,key=lambda j:(j['order'],complexity(j),j['parts']))
    if strategy=='ascending':return ascending
    # Alternate proof of upper bounds with discovery at the next possible order.
    queues=[collections.deque(descending),collections.deque(ascending)];seen=set();ordered=[]
    while any(queues):
        for queue in queues:
            while queue and job_tag(queue[0]) in seen:queue.popleft()
            if queue:
                job=queue.popleft();seen.add(job_tag(job));ordered.append(job)
    return ordered

def run(args,out):
    n=args.n;lower=2*(n//2)+1
    if n>=7:lower=max(lower,9)
    parts=[];pruned=[]
    for part in mk.partitions(n-1):
        rank=sum(x-1 for x in part)
        if rank==0 or len(part)==1 or all(x==2 for x in part):
            pruned.append({'partition':part,'reason':'exact after first cancellation'});continue
        if rank==1:
            pruned.append({'partition':part,'reason':'rank-one moment theorem',
                           'maximum_order':2*((n-2)//2)+3});continue
        parts.append(part)
    data_by_part={};cases=[];needed=[];cache=args.cache
    for part in parts:
        path=case_path(cache,part);data=read_cached_case(path) if args.use_cache else None
        if data is not None:
            print('Cached preparation',part,flush=True);data_by_part[part]=(path,data);cases.append(data)
        else:needed.append(part)
    backend=None
    try:
        if needed:
            backend=create_backend(args)
            pending={};queue=collections.deque(needed)
            while queue or pending:
                while queue and len(pending)<args.workers:
                    part=queue.popleft();path=case_path(cache,part)
                    pending[backend.prepare(part,path)]=(part,path)
                for handle in backend.ready(list(pending)):
                    part,path=pending.pop(handle);data=backend.result(handle)
                    save_json(path,data);data_by_part[part]=(path,data);cases.append(data)
                    print('Prepared',part,'parameters',len(data['bs']),'W',data['Wdim'],
                          'centralizer',data['c'],'upper',data['upper'],flush=True)
        cases.sort(key=lambda case:tuple(case['parts']),reverse=True)
        useful=[case for case in cases if case['upper']>lower]
        jobs=[{'parts':case['parts'],'order':p} for case in useful
              for p in range(case['upper'],lower,-2)]
        jobs=order_jobs(jobs,data_by_part,args.strategy)
        save_json(out/'plan.json',{'n':n,'base_lower_bound':lower,
                  'cases':[{'parts':case['parts'],'upper':case['upper'],
                            'cache':str(data_by_part[tuple(case['parts'])][0])} for case in cases],
                  'jobs':jobs})
        records={}
        for job in jobs:
            record=reusable_record(out,job,data_by_part[tuple(job['parts'])][1],args)
            if record is not None:records[job_tag(job)]=record
        answer=aggregate(n,lower,jobs,records,pruned,useful)
        save_json(out/'result.json',answer)
        if answer['M'] is not None:return answer
        if args.plan or args.aggregate_only:
            answer['stop_reason']='plan' if args.plan else 'aggregate_only';return answer
        queue=collections.deque(job for job in jobs if job_tag(job) not in records)
        if queue and backend is None:backend=create_backend(args)
        started=time.monotonic();pending={};stop='completed'
        while queue or pending:
            answer=aggregate(n,lower,jobs,records,pruned,useful)
            if answer['M'] is not None:stop='determined';break
            if args.budget and time.monotonic()-started>=args.budget:stop='wall_budget';break
            while queue and len(pending)<args.workers:
                job=queue.popleft()
                if job['order']<=answer['lower_bound']:continue
                path,_=data_by_part[tuple(job['parts'])]
                pending[backend.submit(path,job,args,out)]=job
                print('Started',job_tag(job),flush=True)
            if not pending:break
            for handle in backend.ready(list(pending)):
                job=pending.pop(handle)
                try:record=backend.result(handle)
                except Exception as error:
                    record={'tag':job_tag(job),'partition':job['parts'],'order':job['order'],
                            'result':'error','reason':str(error)}
                records[job_tag(job)]=record
                print('Finished',job_tag(job),record['result'],round(record.get('seconds',0),3),'s',flush=True)
                answer=aggregate(n,lower,jobs,records,pruned,useful)
                answer.update(backend=args.backend,workers=args.workers,stop_reason='running')
                save_json(out/'result.json',answer)
        answer=aggregate(n,lower,jobs,records,pruned,useful)
        if stop=='completed' and answer['M'] is None:stop='completed_with_unresolved_queries'
        answer.update(backend=args.backend,workers=args.workers,strategy=args.strategy,stop_reason=stop,
                      search_wall_seconds=time.monotonic()-started)
        return answer
    except KeyboardInterrupt:
        if 'jobs' in locals():
            answer=aggregate(n,lower,jobs,records,pruned,useful);answer['stop_reason']='interrupted'
            return answer
        return {'n':n,'M':None,'status':'unknown','lower_bound':lower,
                'upper_bound':n*(n-1)+1,'stop_reason':'preparation_interrupted'}
    except Exception as error:
        # A failed preparation is never silently omitted from the exhaustive list.
        if 'jobs' in locals():
            answer=aggregate(n,lower,jobs,records,pruned,useful)
            answer.update(stop_reason='error',reason=str(error),traceback=traceback.format_exc())
            return answer
        return {'n':n,'M':None,'status':'unknown','lower_bound':lower,
                'upper_bound':n*(n-1)+1,'stop_reason':'error','reason':str(error),
                'traceback':traceback.format_exc()}
    finally:
        if backend is not None:backend.close()

def create_backend(args):
    if args.backend=='modal':
        from modal_backend import ModalBackend
        return ModalBackend(args)
    return LocalBackend(args)

def run_single(args,out):
    parts=tuple(map(int,args.partition.split(',')));job={'parts':list(parts),'order':args.order}
    if all(size==1 for size in parts):
        record={'tag':job_tag(job),'partition':parts,'order':args.order,'result':'unsat',
                'reason':'N is zero; every commutator vanishes','arithmetic':'exact structural argument'}
        save_json(out/(record['tag']+'_result.json'),record);return record
    path=case_path(args.cache,parts);data=read_cached_case(path) if args.use_cache else None
    if data is None or not data['K']:
        # Single-job mode also accepts orders below the global lower bound.
        data=pack_case(optimize_case(mk.prepare(parts)));save_json(path,data)
    record=reusable_record(out,job,data,args)
    if record is not None:return record
    backend=create_backend(args)
    try:
        handle=backend.submit(path,job,args,out);started=time.monotonic()
        while True:
            if handle in backend.ready([handle]):return backend.result(handle)
            if args.budget and time.monotonic()-started>=args.budget:
                record={'tag':job_tag(job),'partition':parts,'order':args.order,'result':'unknown',
                        'interrupted':True,'reason':'wall_budget','fingerprint':job_fingerprint(data,args.order),
                        'timeout_limit':args.timeout,'seed':args.seed}
                return commit_result(out,{'record':record,'artifacts':{}})
    except (Exception,KeyboardInterrupt) as error:
        record={'tag':job_tag(job),'partition':parts,'order':args.order,
                'result':'unknown' if isinstance(error,KeyboardInterrupt) else 'error',
                'interrupted':isinstance(error,KeyboardInterrupt),'reason':str(error) or 'interrupted',
                'fingerprint':job_fingerprint(data,args.order),'timeout_limit':args.timeout,'seed':args.seed}
        return commit_result(out,{'record':record,'artifacts':{}})
    finally:backend.close()

def cli():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',type=int)
    parser.add_argument('--fresh',action='store_true')
    parser.add_argument('--workers',type=int,default=min(os.cpu_count() or 1,4))
    parser.add_argument('--backend',choices=['local','modal'],default='local')
    parser.add_argument('--strategy',choices=['balanced','ascending','descending'],default='balanced')
    parser.add_argument('--timeout',type=float,default=30,help='solver seconds per query, 0 unlimited')
    parser.add_argument('--budget',type=float,default=120,help='search wall seconds, excluding preparation; 0 unlimited')
    parser.add_argument('--cache',type=Path,default=Path(__file__).resolve().parent/'.cache')
    parser.add_argument('--no-cache',dest='use_cache',action='store_false')
    parser.add_argument('--no-resume',dest='resume',action='store_false')
    parser.add_argument('--retry-unknown',action='store_true')
    parser.add_argument('--plan',action='store_true',help='prepare/export independent jobs without solving')
    parser.add_argument('--aggregate-only',action='store_true',help='merge completed job records without solving')
    parser.add_argument('--partition',help='run one Jordan partition, e.g. 3,2,1')
    parser.add_argument('--order',type=int,help='exact order to test in single-job mode')
    parser.add_argument('--seed',type=int,default=0)
    parser.add_argument('--cpus',type=float,default=2,help='CPUs per Modal task')
    parser.add_argument('--memory',type=int,default=16384,help='MiB per Modal task')
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if args.n<1 or args.workers<1 or args.cpus<=0 or args.memory<=0 or args.seed<0:
        parser.error('dimensions, worker count, and resources must be positive; seed nonnegative')
    if any(not math.isfinite(x) or x<0 for x in [args.timeout,args.budget]):parser.error('invalid timeout/budget')
    if (args.partition is None)!=(args.order is None):parser.error('--partition and --order must be supplied together')
    if args.partition is not None:
        try:parts=tuple(map(int,args.partition.split(',')))
        except ValueError:parser.error('invalid partition')
        if sum(parts)!=args.n-1 or not parts or min(parts)<1:parser.error('partition must sum to n-1')
        if args.order<5 or args.order%2!=1:parser.error('single-job order must be odd and at least 5')
    out=(args.output or Path(__file__).resolve().parent/'runs'/f'n{args.n}').resolve()
    out.mkdir(parents=True,exist_ok=True);args.cache=args.cache.resolve()
    if args.partition is not None:
        print(json.dumps(run_single(args,out),indent=2));return
    if args.n==1:answer={'n':1,'M':None,'status':'no_nonexact_pairs'}
    elif args.n in mk.CERTIFIED and not args.fresh:
        answer={'n':args.n,'M':mk.CERTIFIED[args.n],'status':'certified_lookup','fresh_computation':False}
    else:answer=run(args,out)
    save_json(out/'result.json',answer)
    print(json.dumps(answer,indent=2))
