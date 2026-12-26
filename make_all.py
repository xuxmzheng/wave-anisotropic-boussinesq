"""Draws all figures and prints all tables from the stored data (about one minute). Results: output/"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FIG, OUT = os.path.join(HERE, 'figures'), os.path.join(HERE, 'output')
os.makedirs(OUT, exist_ok=True)
for i in range(1, 15):
    print('Figure %d' % i, flush=True); subprocess.run([sys.executable, 'fig%02d.py' % i], cwd=FIG, check=True)
text = ''
for title, script in (('', 'tables45.py'), ('Table 6\n', 'table6.py'), ('Table 7\n', 'table7.py'), ('Numbers in the text\n', 'text_values.py')):
    text += title + subprocess.run([sys.executable, script], cwd=FIG, check=True, stdout=subprocess.PIPE, universal_newlines=True).stdout + '\n'
print(text)
with open(os.path.join(OUT, 'tables.txt'), 'w') as f: f.write(text)
