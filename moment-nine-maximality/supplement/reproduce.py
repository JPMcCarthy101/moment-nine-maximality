"""Run each proof stage, recording complete output against a source/data manifest."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
import numpy

STAGES = ('coverage', 'verify', 'direct_check', 'worked_example', 'direct_nine',
          'higher_moments', 'nine_collisions', 'four_legs', 'nine_characters',
          'audit_additional', 'audit_revision', 'six_point_example')

def utc():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    if not __debug__:
        raise RuntimeError('Run without -O: assertions are part of the proof verifier.')
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=here.parent/'verification')
    output = parser.parse_args().output_dir.resolve()
    output.mkdir(parents=True, exist_ok=True)
    inputs = sorted(list(here.glob('*.py')) + list(here.glob('*.json')) + list(here.glob('*.txt')))
    hashes = {str(p.relative_to(here.parent)): digest(p) for p in inputs}
    hashes['VERSION'] = digest(here.parent/'VERSION')
    canonical = json.dumps(hashes, sort_keys=True, separators=(',',':')).encode()
    identity = hashlib.sha256(canonical).hexdigest()
    (output/'source_data_manifest.json').write_text(json.dumps({
        'manifest_rule': 'SHA256 of UTF-8 compact sorted-key JSON of files mapping',
        'identity_sha256': identity, 'files': hashes}, indent=2)+'\n')
    env = dict(os.environ)
    settings = {'PYTHONDONTWRITEBYTECODE':'1', 'OPENBLAS_NUM_THREADS':'1',
                'OMP_NUM_THREADS':'1', 'PYTHONHASHSEED':'0'}
    env.update(settings)
    receipt = {'version':(here.parent/'VERSION').read_text().strip(),
               'source_data_identity_sha256':identity,
               'started_utc':utc(), 'finished_utc':None,
               'python':sys.version, 'numpy':numpy.__version__,
               'platform':platform.platform(), 'machine':platform.machine(),
               'assertions_enabled':__debug__, 'environment_overrides':settings,
               'working_directory':str(here), 'success':False,
               'stages':[{'name':name, 'status':'unattempted'} for name in STAGES]}
    destination = output/'execution.json'
    def save():
        destination.write_text(json.dumps(receipt,indent=2)+'\n')
    save()
    print('Version:',receipt['version'], '\nSource/data identity:',identity,flush=True)
    for stage in receipt['stages']:
        name = stage['name']
        command = [sys.executable,'-u',str(here/(name+'.py'))]
        log = output/(name+'.log')
        stage.update(command=command, working_directory=str(here), status='started',
                     started_utc=utc(), source_data_identity_sha256=identity, log=log.name)
        save()
        print('Running',name,flush=True)
        start = time.monotonic()
        try:
            with log.open('w') as stream:
                process = subprocess.Popen(command,cwd=here,env=env,stdout=stream,stderr=subprocess.STDOUT)
                if hasattr(os,'wait4'):
                    _, status, usage = os.wait4(process.pid,0)
                    code = os.waitstatus_to_exitcode(status)
                    process.returncode = code
                    stage['resource_usage'] = {
                        'user_cpu_seconds':usage.ru_utime, 'system_cpu_seconds':usage.ru_stime,
                        'max_rss':usage.ru_maxrss,
                        'max_rss_unit':'KiB' if sys.platform.startswith('linux') else 'platform-dependent'}
                else:
                    code = process.wait()
        except BaseException as exc:
            stage.update(status='interrupted',finished_utc=utc(), exception=type(exc).__name__,
                         seconds=time.monotonic()-start)
            if log.exists():
                stage['log_sha256']=digest(log)
            save()
            raise
        stage.update(exit_code=code, seconds=round(time.monotonic()-start,6),
                     finished_utc=utc(),status='completed' if code==0 else 'failed',
                     log_sha256=digest(log))
        save()
        print(name,stage['status'],'exit',code,'seconds',stage['seconds'],flush=True)
        if code:
            receipt['finished_utc']=utc()
            save()
            raise SystemExit(code)
    assert hashes == {str(p.relative_to(here.parent)):digest(p) for p in inputs} | {'VERSION':digest(here.parent/'VERSION')}
    receipt.update(success=True,finished_utc=utc())
    save()
    print('PASS. Every proof stage, both interface audits and the worked certificate completed on the identified files.',flush=True)

if __name__ == '__main__':
    main()
