import os, shutil
root = r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert'
src = os.path.join(root, 'scripts', '_post_discussion.py')
dst = os.path.join(root, 'scripts', 'post_discussion.py')
if os.path.exists(src):
    shutil.move(src, dst)
probe = os.path.join(root, 'scripts', '_probe_discussion.py')
if os.path.exists(probe):
    shutil.move(probe, os.path.join(r'C:\Users\qin\Desktop\项目\歌德猜想\work\proof-work\psi-094\scripts', 'probe_discussion_8060.py'))
print('tidied (no deletion)')