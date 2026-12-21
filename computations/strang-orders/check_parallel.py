"""Exact encoding equivalence, aggregation safety, caching, and build benchmarks."""
import json,time,tempfile,hashlib
from types import SimpleNamespace
from pathlib import Path
import sympy as sp
import z3
import mk
import parallel_engine as engine

out=Path(__file__).resolve().parent
benchmarks=[]
for parts in [(3,1),(3,1,1,1),(2,2,1,1)]:
    case=mk.prepare(parts);before=time.perf_counter();engine.optimize_case(case)
    prep=time.perf_counter()-before
    packed=engine.pack_case(case);decoded=engine.unpack_case(packed)
    assert engine.pack_case(decoded)==packed
    d=sum(parts);Z=sp.Matrix.hstack(*(sp.Matrix(list(v)) for v in case['zs']))
    projection=Z.extract(case['projection_rows'],range(Z.cols)).inv()
    for b,K,E in zip(case['bs'],case['K'],case['E']):
        TZ=sp.Matrix.hstack(*(sp.Matrix(list(mk.comm(b,v))) for v in case['zs']))
        assert K==projection*TZ.extract(case['projection_rows'],range(Z.cols))
        HTZ=sp.Matrix.hstack(*(sp.Matrix(list(mk.comm(case['N'],sp.Matrix(d,d,TZ[:,j]))))
                               for j in range(TZ.cols)))
        assert E==HTZ.extract(case['exit_rows'],range(Z.cols))
    for p in [5,9]:
        before=time.perf_counter();old,_,_=mk.build_query(case,p,1);old_smt=old.to_smt2()
        old_time=time.perf_counter()-before
        before=time.perf_counter();new,_,_=engine.build_query(decoded,p,1);new_smt=new.to_smt2()
        new_time=time.perf_counter()-before
        benchmarks.append({'partition':parts,'order':p,'projection_preparation_seconds':prep,
            'legacy_build_seconds':old_time,'optimized_build_seconds':new_time,
            'legacy_smt_bytes':len(old_smt),'optimized_smt_bytes':len(new_smt),
            'legacy_assertions':len(old.assertions()),'optimized_assertions':len(new.assertions())})
    print(parts,'exact projection maps and JSON round trip verified',flush=True)

# Both encodings must classify the same fixed integer pair by its EXACT order.
case=engine.optimize_case(mk.prepare((2,2,1,1)))
b=sp.zeros(6);b[1,2]=-1
for i,j in [(2,4),(4,1),(4,5),(5,4),(5,5)]:b[i,j]=1
b=b.extract([0,2,1,3,4,5],[0,2,1,3,4,5])-sp.eye(6)
for p,expected in [(7,z3.unsat),(9,z3.sat),(11,z3.unsat)]:
    for builder in [mk.build_query,engine.build_query]:
        solver,B,N=builder(case,p,10)
        solver.add(*[B[i][j]==mk.rational(b[i,j]) for i in range(6) for j in range(6)])
        assert solver.check()==expected
    print('Both encodings: fixed pair, order',p,expected,flush=True)

# An unproved higher-order query must block an exact determination despite SAT below.
jobs=[{'parts':[3,1],'order':11},{'parts':[3,1],'order':9}]
low={'order':9,'partition':[3,1],'result':'sat','witness_verified':True,'witness':'test.json'}
records={engine.job_tag(jobs[1]):low}
for status in ['unknown','error']:
    records[engine.job_tag(jobs[0])]={'order':11,'partition':[3,1],'result':status}
    answer=engine.aggregate(5,5,jobs,records,[],[])
    assert answer['M'] is None and (answer['lower_bound'],answer['upper_bound'])==(9,11)
    assert answer['unresolved_above_lower_bound']==1
records[engine.job_tag(jobs[0])]['result']='unsat'
assert engine.aggregate(5,5,jobs,records,[],[])['M']==9
print('Out-of-order result aggregation preserves unfinished upper bounds',flush=True)

# Cache metadata tests use temporary mock artifacts; no mock result is published.
with tempfile.TemporaryDirectory() as temporary:
    directory=Path(temporary);job={'parts':[2,2,1,1],'order':9}
    data=engine.pack_case(case);tag=engine.job_tag(job)
    witness={'mock_cache_artifact':True};smt='; mock cache artifact\n'
    record={'tag':tag,'order':9,'partition':job['parts'],'result':'sat',
            'fingerprint':engine.job_fingerprint(data,9),'witness_verified':True,
            'witness_hash':engine.digest(witness),'query_hash':hashlib.sha256(smt.encode()).hexdigest(),
            'timeout_limit':1,'seed':0}
    engine.commit_result(directory,{'record':record,'artifacts':{'smt2':smt,'witness':witness}})
    args=SimpleNamespace(resume=True,retry_unknown=False,timeout=1,seed=0)
    assert engine.reusable_record(directory,job,data,args)['result']=='sat'
    engine.write_query_before_solver(directory,job,'a different retry query')
    assert (directory/(tag+'.smt2')).read_text()==smt
    interrupted={**record,'result':'unknown','reason':'timeout'}
    assert engine.commit_result(directory,{'record':interrupted,'artifacts':{}})['result']=='sat'
    (directory/(tag+'_witness.json')).write_text('{}')
    assert engine.reusable_record(directory,job,data,args) is None
    assert engine.commit_result(directory,{'record':interrupted,'artifacts':{}})['result']=='unknown'
    assert engine.reusable_record(directory,job,data,args)['result']=='unknown'
    args.timeout=2
    assert engine.reusable_record(directory,job,data,args) is None
    bad={**data,'c':-1};engine.save_json(directory/'bad_case.json',bad)
    assert engine.read_cached_case(directory/'bad_case.json') is None
print('Resume hashes, corrupted-artifact rejection, and longer-timeout retries verified',flush=True)
jobset=[{'parts':[3,1],'order':p} for p in [13,11,9,7]]
priority=engine.order_jobs(jobset,{(3,1):(None,{'bs':[0]})},'balanced')
assert [j['order'] for j in priority]==[13,7,11,9]
print('Balanced queue covers every job exactly once',flush=True)
(out/'optimization_benchmark.json').write_text(json.dumps(benchmarks,indent=2)+'\n')
