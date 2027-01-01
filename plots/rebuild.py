"""Regenerate 12 editable figures and verify their SVGs against the distributed files."""
import argparse, shutil, subprocess, sys
from pathlib import Path

def main():
    if sys.version_info < (3,9) or not __debug__:
        raise RuntimeError('Use Python 3.9+ with assertions enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path,help='New output directory')
    out=parser.parse_args().output.resolve()
    root=Path(__file__).resolve().parent
    if out.exists() or any((root/s) in out.parents for s in ('src','data','legends','figures','qa')):
        parser.error('Please choose a new directory outside the component folders')
    out.mkdir(parents=True)
    for d in ('src','data','legends'):
        shutil.copytree(root/d,out/d,ignore=shutil.ignore_patterns('__pycache__','.DS_Store'))
    for script in ('verify_main','fig1','fig2','fig3','fig4','matrices','counts','forests','audit'):
        args=['--out','qa'] if script=='verify_main' else []
        subprocess.run([sys.executable,'-B','src/'+script+'.py',*args],check=True,cwd=out)
    targets=sorted((out/'figures').glob('Fig_*.svg'))
    assert len(targets)==12
    for path in targets:
        if path.read_bytes()!=(root/'figures'/path.name).read_bytes():
            raise ValueError('Changed output '+path.name)
    print('All 12 SVGs reproduced exactly.')
if __name__=='__main__':
    main()
