"""Publish the repository content through the GitHub REST API.

Git's HTTPS transport cannot traverse the local DNS-bypass proxy on this machine
(schannel / openssl TLS errors), while `gh` (Go HTTP stack) works.  This script
uploads every tracked file with the contents API, so the public repository gets
exactly the same tree that `git ls-files` reports.

Usage:  python3 scripts/gh_publish.py [--repo OWNER/NAME] [--branch BRANCH]
"""
import argparse
import base64
import json
import os
import subprocess
import sys


def gh(*args, check=True):
    proc = subprocess.run(['gh', *args], capture_output=True, text=True,
                        encoding='utf-8', errors='replace')
    if check and proc.returncode != 0:
        raise RuntimeError('gh ' + ' '.join(args) + ' failed: ' + (proc.stderr or proc.stdout))
    return proc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--repo', default='jiyideshenke/buthe-psi-cert')
    ap.add_argument('--branch', default='main')
    ap.add_argument('--message', default='Publish Buthe (2018) Theorem 2 formalisation and certificate')
    args = ap.parse_args()

    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    files = subprocess.run(['git', 'ls-files'], cwd=root, capture_output=True,
                          text=True, encoding='utf-8').stdout.split()
    ok, fail = 0, []
    for path in files:
        full = os.path.join(root, path)
        with open(full, 'rb') as fh:
            data = fh.read()
        b64 = base64.b64encode(data).decode('ascii')
        proc = gh('api', '--method', 'PUT',
                  'repos/%s/contents/%s' % (args.repo, path.replace(os.sep, '/')),
                  '-f', 'message=' + args.message,
                  '-f', 'content=' + b64,
                  '-f', 'branch=' + args.branch, check=False)
        if proc.returncode == 0:
            ok += 1
            print('ok   ' + path)
        else:
            fail.append((path, (proc.stderr or proc.stdout).strip()[:200]))
            print('FAIL ' + path + ' :: ' + fail[-1][1])
    print('uploaded %d/%d files to %s@%s' % (ok, len(files), args.repo, args.branch))
    return 1 if fail else 0


if __name__ == '__main__':
    sys.exit(main())