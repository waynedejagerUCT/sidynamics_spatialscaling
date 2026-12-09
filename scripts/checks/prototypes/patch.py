# PROTOTYPE (not pipeline code): scratch code behind design-note numbers, kept for reference. Run from this folder; paths are hard-coded to ~/Data.
L=open('test_ops.py').read().split('\n')
i=[k for k,l in enumerate(L) if l.startswith('# ------')][0]
body=L[i:]; L=L[:i]+['if __name__ == "__main__":']+['    '+b if b.strip() else b for b in body]
open('test_ops.py','w').write('\n'.join(L))
s=open('final_stats.py').read()
a=s.index('# (1) Lagrangian vs Eulerian'); b=s.index('print("(1) Lagrangian - Eulerian')
new=open('lag_block.txt').read()
open('final_stats.py','w').write(s[:a]+new+s[b:])
