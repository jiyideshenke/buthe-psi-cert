import json, subprocess, sys
sys.stdout.reconfigure(encoding='utf-8', errors='replace')

body = '''**补充：仓库最终树 + 一处定义钉死（2026-12-06 15:20）**

- 新仓库最终树已推送：<https://github.com/jiyideshenke/buthe-psi-cert>（公开，26 个文件，
  最新 commit 见仓库首页；发布通道是 `gh api` 的 Git Data API，git over HTTPS 在本机代理下 TLS 失败）。
- Lean 侧新增 `ButheCert.buthe_theta_eq_sum_Icc`：把 Mathlib 的 `Chebyshev.theta` 钉死为
  `∑ p ∈ Finset.Icc 0 ⌊x⌋₊ with Nat.Prime p, Real.log ↑p`，即研究台冻结陈述里的那个素数对数和，
  避免「定义口径不同」这一类隐性风险。
- 实测：`lean` rc=0（26.6 s）；`#print axioms` 对 `buthe_goal` / `buthe_transfer_upper` /
  `buthe_transfer_lower` / `buthe_theta_eq_sum_Icc` 均为 `[propext, Classical.choice, Quot.sound]`，
  无 sorryAx、无额外受信公理。
- 仍需强调的边界：ψ 界 0.94√x（(1.5)）是**引用** Büthe 的显式公式计算（论文自述约 1,200 CPU·小时），
  本仓库只自产了 (6.11) 校正项的 0.0116 界与 ζ 零点管道；Büthe 全表尚未复现。'''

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
print(json.dumps(res, ensure_ascii=False, indent=1))