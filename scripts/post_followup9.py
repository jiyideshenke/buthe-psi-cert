# -*- coding: utf-8 -*-
import json, subprocess, sys
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
body = open(r'C:\Users\qin\Desktop\项目\歌德猜想\work\proof-work\psi-094\notes\_followup8060h.md', encoding='utf-8').read()

def gh_graphql(query, **kw):
    args = ['gh','api','graphql','-f','query=' + query]
    for k, v in kw.items():
        args += ['-f', '%s=%s' % (k, v)]
    p = subprocess.run(args, capture_output=True, text=True, encoding='utf-8', errors='replace')
    if p.returncode != 0:
        raise SystemExit('graphql failed: ' + (p.stderr or p.stdout))
    return json.loads(p.stdout)

q = 'query { repository(owner: "CGandGameEngineLearner", name: "goldbach-proofs") { discussion(number: 8060) { id } } }'
d = gh_graphql(q)['data']['repository']['discussion']['id']
mutation = 'mutation($discussionId:ID!,$body:String!){ addDiscussionComment(input:{discussionId:$discussionId, body:$body}) { comment { url createdAt } } }'
res = gh_graphql(mutation, discussionId=d, body=body)
print(json.dumps(res, ensure_ascii=False, indent=1)[:700])
