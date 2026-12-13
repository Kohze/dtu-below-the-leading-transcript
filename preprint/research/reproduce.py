from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent
for name in 'length_test verify_lengths strata length_plot'.split():
    subprocess.run([sys.executable,'-B',str(p/(name+'.py'))],cwd=p,check=True)
