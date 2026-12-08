"""AI-assisted local execution receipts; no retries or silent experiment modification."""
import argparse
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--receipt',type=Path,required=True)
    parser.add_argument('--timeout',type=float,default=900)
    parser.add_argument('command',nargs=argparse.REMAINDER)
    args=parser.parse_args();command=args.command
    if command and command[0]=='--':command=command[1:]
    if not command:parser.error('Missing command')
    if args.receipt.exists():raise FileExistsError('Preserve prior receipt; choose a new attempt path')
    args.receipt.parent.mkdir(parents=True,exist_ok=True)
    stdout=args.receipt.with_suffix('.stdout.txt');stderr=args.receipt.with_suffix('.stderr.txt')
    started=time.time();checks=[];timed_out=False
    with stdout.open('w') as o,stderr.open('w') as e:
        process=subprocess.Popen(command,stdout=o,stderr=e)
        print(f'Running PID {process.pid}: {command}',flush=True)
        while process.poll() is None:
            elapsed=time.time()-started
            checks.append(dict(elapsed_seconds=elapsed,process_alive=True,
                               stdout_bytes=stdout.stat().st_size,stderr_bytes=stderr.stat().st_size))
            if elapsed>args.timeout:
                print('Declared hard timeout reached; terminating process.',flush=True)
                process.kill();timed_out=True;break
            try:process.wait(timeout=min(15,max(.1,args.timeout-elapsed)))
            except subprocess.TimeoutExpired:
                print(f'Still running: {elapsed:.1f}s; stdout {stdout.stat().st_size} bytes',flush=True)
        code=process.wait()
    receipt=dict(command=command,cwd=str(Path.cwd()),pid=process.pid,
                 start_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime(started)),
                 elapsed_seconds=time.time()-started,exit_code=code,timeout_seconds=args.timeout,
                 timed_out=timed_out,monitor_checks=checks,
                 status='timeout' if timed_out else ('completed' if code==0 else 'crashed'),
                 stdout=str(stdout),stderr=str(stderr),
                 stdout_sha256=hashlib.sha256(stdout.read_bytes()).hexdigest(),
                 stderr_sha256=hashlib.sha256(stderr.read_bytes()).hexdigest(),
                 runner_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    args.receipt.write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps({k:receipt[k] for k in ['status','exit_code','elapsed_seconds','stdout','stderr']}),flush=True)
    if code:print(stderr.read_text()[-4000:],file=sys.stderr)
    sys.exit(code if not timed_out else 124)


if __name__=='__main__':main()
