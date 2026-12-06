"""Replay the complete A(25,12,10)=28 calculation from the extracted package.

Python 3.10+, NumPy, and a C++20 compiler. Run: python verify_exact.py
"""
from collections import Counter
from itertools import combinations
from pathlib import Path
import os
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
WORK=ROOT/'work'
SRC=ROOT/'src'
LOG=[]

def check(condition,message):
    if not condition:
        raise ValueError(message)

def run(args,description):
    print(description,flush=True)
    result=subprocess.run(list(map(str,args)),cwd=ROOT,capture_output=True,text=True,errors='replace')
    text=result.stdout+result.stderr
    LOG.append(description+'\n'+text+'exit '+str(result.returncode)+'\n')
    if result.returncode:
        raise RuntimeError(text)
    print(text.strip(),flush=True)
    return text

def build(name):
    exe=WORK/(name+('.exe' if os.name=='nt' else ''))
    gxx=shutil.which('g++') or shutil.which('clang++')
    if gxx:
        run([gxx,'-std=c++20','-O3',SRC/(name+'.cpp'),'-o',exe],'Compile '+name)
    else:
        args=['cl','/nologo','/O2','/std:c++20','/EHsc','/Fo:'+str(WORK/(name+'.obj')),
              '/Fe:'+str(exe),str(SRC/(name+'.cpp'))]
        if shutil.which('cl'):
            run(args,'Compile '+name)
        else:
            check(os.name=='nt','A C++20 compiler is required.')
            where=Path(os.environ.get('ProgramFiles(x86)','C:/Program Files (x86)'))/'Microsoft Visual Studio/Installer/vswhere.exe'
            installation=subprocess.check_output([str(where),'-latest','-products','*','-requires',
                'Microsoft.VisualStudio.Component.VC.Tools.x86.x64','-property','installationPath'],text=True).strip()
            environment=Path(installation)/'VC/Auxiliary/Build/vcvars64.bat'
            check(environment.is_file(),'MSVC C++ build environment missing.')
            batch=WORK/('compile_'+name+'.bat')
            batch.write_text('@echo off\ncall "'+str(environment)+'" >nul\nif errorlevel 1 exit /b 1\n'+
                             subprocess.list2cmdline(args)+'\n',encoding='mbcs')
            run(['cmd','/d','/c',str(batch)],'Compile '+name)
    return exe

def check_witness():
    words=(ROOT/'data/code28.txt').read_text(encoding='ascii').splitlines()
    check(len(set(words))==len(words)==28 and all(len(w)==25 and set(w)<={'0','1'} and
          w.count('1')==10 for w in words),'bad lower-bound witness')
    distances=Counter(sum(a!=b for a,b in zip(v,w)) for v,w in combinations(words,2))
    check(distances=={12:318,14:48,16:12},'wrong pair distances')
    return '28 distinct words; all weights 10; pair distances '+str(dict(sorted(distances.items())))

def classify():
    records=(WORK/'restore.hits').read_text().splitlines()
    histogram=Counter()
    for record in records:
        group,det,m,d,num=record.split()
        edges=[(i,j) for i in range(9) for j in range(i)]
        check(len(m)==28 and len(d)==8,'malformed survivor')
        adjacency=[set() for _ in range(9)]
        for z,(i,j) in zip(m+d,edges):
            if int(z):
                adjacency[i].add(j)
                adjacency[j].add(i)
        pending=set(range(9))
        sizes=[]
        while pending:
            seed=pending.pop()
            component={seed};stack=[seed]
            while stack:
                extra=adjacency[stack.pop()] & pending
                pending-=extra;component|=extra;stack.extend(extra)
            sizes.append(len(component))
        histogram[tuple(sorted(sizes))]+=1
    check(histogram=={(1,1,7):191},'Unexpected component pattern: '+str(histogram))
    return 'Final component types and counts: '+str(dict(histogram))

def compare_evidence():
    # The scans are deterministic. Compare token by token, so line endings do not matter.
    for name in ('scan8.hits','modscan.hits','restore.hits'):
        check((WORK/name).read_text().split()==(ROOT/'evidence'/name).read_text().split(),
              name+' differs from the archived copy in evidence/')
    return 'Replayed scan8.hits, modscan.hits and restore.hits equal the archived copies in evidence/.'

def main():
    WORK.mkdir(exist_ok=True)
    shutil.copyfile(ROOT/'data/graph8.g6',WORK/'graph8.g6')
    summary=check_witness();print(summary);LOG.append(summary)
    for script in ['verify_upper29.py','verify_seven.py','prep8.py']:
        run([sys.executable,'-B',SRC/script],script)
    for name in ('scan8','restore','simple8','modscan'):
        run([build(name)],'Run '+name)
    summary=classify();print(summary);LOG.append(summary)
    run([sys.executable,'-B',SRC/'check_last.py'],'Independent ninth-word and canonical-set check')
    summary=compare_evidence();print(summary);LOG.append(summary)
    conclusion='VERIFIED: A(25,12,10) = 28'
    print(conclusion);LOG.append(conclusion)
    (WORK/'run.log').write_text('\n'.join(LOG)+'\n',encoding='utf-8')

if __name__=='__main__':
    main()
