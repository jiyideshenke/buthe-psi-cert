"""Publish the repository content through the GitHub Git Data API.

Git's HTTPS transport cannot traverse the local DNS-bypass proxy on this machine
(schannel / openssl TLS errors), while `gh` (Go HTTP stack) works.  This script
creates one blob per tracked file, assembles a tree, writes a commit and moves the
branch ref — so the public repository receives exactly the tree `git ls-files`
reports, with a single commit.

Usage:  python3 scripts/gh_publish.py [--repo OWNER/NAME] [--branch BRANCH]
"""
import argparse
import base64
import json
import os
import subprocess
import sys


def gh(*args, payload=None):
    cmd = ['gh', 'api', *args]
    if payload is not None:
        cmd += ['--input', '-']
    if payload is None:
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', errors='replace')
    else:
        proc = subprocess.run(cmd, input=json.dumps(payload), capture_output=True, text=True,
                            encoding='utf-8', errors='replace')
    if proc.returncode != 0:
        raise RuntimeError('gh ' + ' '.join(args) + ' failed: ' + (proc.stderr or proc.stdout).strip()[:300])
    return json.loads(proc.stdout) if proc.stdout.strip() else {}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--repo', default='jiyideshenke/buthe-psi-cert')
    ap.add_argument('--branch', default='main')
    ap.add_argument('--message', default='Buthe (2018) Theorem 2: Lean formalisation + numerical certificate')
    args = ap.parse_args()

    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    files = subprocess.run(['git', 'ls-files'], cwd=root, capture_output=True,
                          text=True, encoding='utf-8').stdout.split()
    entries = []
    for path in files:
        with open(os.path.join(root, path), 'rb') as fh:
            data = fh.read()
        blob = gh('--method', 'POST', 'repos/%s/git/blobs' % args.repo,
                 payload={'content': base64.b64encode(data).decode('ascii'), 'encoding': 'base64'})
        entries.append({'path': path.replace(os.sep, '/'), 'mode': '100644',
                        'type': 'blob', 'sha': blob['sha']})
        print('blob %s %s' % (blob['sha'][:8], path))

    tree = gh('--method', 'POST', 'repos/%s/git/trees' % args.repo,
              payload={'tree': entries})
    commit = gh('--method', 'POST', 'repos/%s/git/commits' % args.repo,
                payload={'message': args.message, 'tree': tree['sha']})

    ref_path = 'repos/%s/git/refs/heads/%s' % (args.repo, args.branch)
    parents = []
    try:
        ref = gh('--method', 'GET', 'repos/%s/git/ref/heads/%s' % (args.repo, args.branch))
        parents = [ref['object']['sha']]
    except Exception:
        parents = []
    if parents:
        commit2 = gh('--method', 'POST', 'repos/%s/git/commits' % args.repo,
                     payload={'message': args.message, 'tree': tree['sha'], 'parents': parents})
        gh('--method', 'PATCH', ref_path, payload={'sha': commit2['sha'], 'force': False})
        commit = commit2
    else:
        gh('--method', 'POST', 'repos/%s/git/refs' % args.repo,
           payload={'ref': 'refs/heads/' + args.branch, 'sha': commit['sha']})
    print('commit %s -> %s@%s (%d files)' % (commit['sha'][:10], args.repo, args.branch, len(entries)))
    return 0


if __name__ == '__main__':
    sys.exit(main())