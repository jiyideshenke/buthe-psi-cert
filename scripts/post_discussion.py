import json, subprocess, sys
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
root = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert'
body = open(root + r'\docs\discussion-8060.md', encoding='utf-8').read()
lines, out, skip = body.split('\n'), [], False
for ln in lines:
    if ln.startswith('> 状态：'):
        skip = True; continue
    if skip and ln.startswith('>'):
        continue
    skip = False
    out.append(ln)
body = '\n'.join(out).strip()

def gh_graphql(query, **kw):
    args = ['gh','api','graphql','-f','query=' + query]
    for k, v in kw.items():
        args += ['-f', '%s=%s' % (k, v)]
    p = subprocess.run(args, capture_output=True, text=True, encoding='utf-8', errors='replace')
    if p.returncode != 0:
        raise SystemExit('graphql failed: ' + (p.stderr or p.stdout))
    return json.loads(p.stdout)

q = 'query { repository(owner: "CGandGameEngineLearner", name: "goldbach-proofs") { discussion(number: 8060) { id title } } }'
d = gh_graphql(q)['data']['repository']['discussion']
print('discussion id =', d['id'], '| title =', d['title'])

mutation = 'mutation($discussionId:ID!,$body:String!){ addDiscussionComment(input:{discussionId:$discussionId, body:$body}) { comment { url createdAt } } }'
res = gh_graphql(mutation, discussionId=d['id'], body=body)
print(json.dumps(res, ensure_ascii=False, indent=1)[:1200])