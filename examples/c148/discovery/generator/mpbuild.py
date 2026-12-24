"""Optional fast mixed-precision interpolation for wide external gaps.
Use the gmpy2 wheel headers and MPFR, with system headers as a fallback."""
from pathlib import Path
import platform,os,subprocess
import gmpy2
def build(bits=352,values=False):
    bits=int(bits)
    if bits<160 or bits>2048:raise ValueError(bits)
    path=Path(__file__).resolve().parent/'core'
    inc=Path(gmpy2.__file__).resolve().parent
    source=path.parent/'next'/'mpvalues.cpp' if values else path/'mpbits.cpp'
    target=source.with_name(('values' if values else 'mp')+str(bits)+'.so')
    tmp=target.with_name(target.name+'.'+str(os.getpid()))
    cmd=[os.environ.get('CXX','c++'),'-std=c++17','-O3','-ffp-contract=off','-fPIC','-shared',
            f'-DQBS_BITS={bits}',str(source),'-I'+str(inc),'-o',str(tmp)]
    bases=[inc.parent/'gmpy2.libs',inc/'.dylibs']
    lib=next((f for folder in bases for f in folder.glob('libmpfr*') if f.is_file()),None)
    if lib:cmd+=[str(lib),'-Wl,-rpath,'+str(lib.parent)]
    else:cmd+=['-lmpfr','-lgmp']
    subprocess.run(cmd,check=True)
    tmp.replace(target)
    return target
if __name__=='__main__':
    import sys
    print(build(*sys.argv[1:]))
