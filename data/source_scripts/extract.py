#!/usr/bin/env python3
"""Extract HF+pair-correlation, direct DLPNO and dimer-sum interaction energies.
Run from acetone_nbody_3_to_18 or its n03 directory:
    python3 extract_dlpno_hf_paircorr.py
No plotting or new ORCA jobs. Reads n03..n18/sample_*/geometry.out,
monomers/m*.out and dimer/m*_*.out, plus metadata and matching XYZ files.
Interaction references are monomers at their unchanged cluster geometries.
"""
import argparse
import csv
import json
import math
import re
from decimal import Decimal
from itertools import combinations
from pathlib import Path

CONVERSION = Decimal('627.509474')
NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'
FINAL = re.compile(r'FINAL SINGLE POINT ENERGY\s+('+NUMBER+r')',re.I)
SCF_TOTAL = re.compile(r'^\s*Total Energy\s*:\s*('+NUMBER+r')\s*Eh\b',re.I)
E0 = re.compile(r'^\s*E\(0\)\s*(?:[:=]\s*)?('+NUMBER+r')',re.I)


def decimal(text):
    return Decimal(text.replace('D','E').replace('d','e'))


def read_energies(path):
    hf = e0 = mp2 = None
    normal = False
    bad = False
    window = 0
    mp2_seen = False
    with path.open(errors='replace') as f:
        for line in f:
            if re.search(r'\*\s*O\s+R\s+C\s+A\s*\*',line):
                hf = e0 = mp2 = None
                normal = bad = mp2_seen = False
                window = 0
            upper = line.upper()
            if 'MP2' in upper:
                mp2_seen = True
            if 'TOTAL SCF ENERGY' in upper:
                window = 50
            if window:
                match = SCF_TOTAL.search(line)
                if match:
                    hf = decimal(match[1]); window = 0
                else:
                    window -= 1
            match = E0.search(line)
            if match:
                e0 = decimal(match[1])
            match = FINAL.search(line)
            if match:
                mp2 = decimal(match[1]); normal = False
            if 'ORCA TERMINATED NORMALLY' in upper and mp2 is not None:
                normal = True
            if any(s in upper for s in ['SCF NOT CONVERGED','SCF DID NOT CONVERGE',
                                         'ORCA FINISHED BY ERROR TERMINATION']):
                bad = True
    if bad or not normal:
        raise ValueError('ORCA failed or no normal termination after final energy')
    if hf is not None and e0 is not None and abs(hf-e0)>Decimal('0.000001'):
        raise ValueError('TOTAL SCF ENERGY and MP2 E(0) disagree; inspect output')
    if hf is None:
        hf = e0
    if hf is None:
        raise ValueError('HF reference not found (TOTAL SCF ENERGY / Total Energy or E(0)); inspect output')
    if not mp2_seen or mp2 is None:
        raise ValueError('MP2 calculation / final energy not found')
    if not hf.is_finite() or not mp2.is_finite():
        raise ValueError('nonfinite energy')
    if mp2>hf+Decimal('0.000001'):
        raise ValueError('MP2 energy exceeds HF reference; inspect parsed output')
    return hf,mp2,mp2-hf


def read_xyz(path):
    lines = path.read_text().splitlines()
    n = int(lines[0])
    if n<1 or len(lines)<n+2 or any(s.strip() for s in lines[n+2:]):
        raise ValueError(f'{path}: expected one XYZ frame')
    atoms=[]
    for line in lines[2:n+2]:
        fields=line.split()
        if len(fields)!=4 or fields[0].upper() not in {'C','H','O'}:
            raise ValueError(f'{path}: invalid acetone atom line')
        xyz=tuple(float(s) for s in fields[1:])
        if not all(math.isfinite(x) for x in xyz):
            raise ValueError(f'{path}: nonfinite coordinate')
        atoms.append((fields[0].upper(),xyz))
    return atoms


FIELDS=['n','sample','parent','molecule_ids','hf_interaction_kcal_mol',
        'pair_corr_interaction_kcal_mol','sotiris_interaction_kcal_mol',
        'direct_dlpno_interaction_kcal_mol','dimer_sum_interaction_kcal_mol',
        'full_corr_interaction_kcal_mol','approx_minus_direct_kcal_mol',
        'omitted_higher_corr_kcal_mol']
RAW_FIELDS=['n','sample','fragment','molecule_ids','output','status','HF_Eh','DLPNO_MP2_Eh','correlation_Eh','reason']


def geometry_matches(actual,expected,tol):
    return (len(actual)==len(expected) and all(a[0]==b[0] and
            all(abs(x-y)<=tol for x,y in zip(a[1],b[1])) for a,b in zip(actual,expected)))


def extract_sample(d,n,tol,writer):
    meta=json.loads((d/'metadata.json').read_text())
    ids=meta['molecule_ids_1based']
    if not isinstance(ids,list) or len(ids)!=n or len(set(ids))!=n or any(type(i) is not int or not 1<=i<=20 for i in ids):
        raise ValueError('invalid molecule IDs in metadata')
    if meta.get('size',n)!=n:
        raise ValueError('metadata size differs from directory size')
    cluster=read_xyz(d/'geometry.xyz')
    if len(cluster)!=10*n:
        raise ValueError('incorrect cluster atom count')
    blocks={i:cluster[10*j:10*(j+1)] for j,i in enumerate(ids)}
    fragments=[('cluster',tuple(ids),d/'geometry.out',d/'geometry.xyz')]
    fragments += [('monomer',(i,),d/'monomers'/f'm{i:03d}.out',d/'monomers'/f'm{i:03d}.xyz') for i in ids]
    for pair in combinations(ids,2):
        tag='m'+'_'.join(f'{i:03d}' for i in pair)
        fragments.append(('dimer',pair,d/'dimer'/f'{tag}.out',d/'dimer'/f'{tag}.xyz'))
    values={};errors=[]
    for kind,subset,output,xyz in fragments:
        row=dict(n=n,sample=d.name,fragment=kind,molecule_ids=';'.join(map(str,subset)),
                 output=str(output),status='FAIL',HF_Eh='',DLPNO_MP2_Eh='',correlation_Eh='',reason='')
        try:
            expected=[atom for i in subset for atom in blocks[i]]
            if not geometry_matches(read_xyz(xyz),expected,tol):
                raise ValueError('fragment coordinates differ from cluster')
            hf,total,corr=read_energies(output)
            values[subset]=(hf,total,corr)
            row.update(status='PASS',HF_Eh=str(hf),DLPNO_MP2_Eh=str(total),correlation_Eh=str(corr))
        except (OSError,ValueError,IndexError) as exc:
            row['reason']=str(exc);errors.append(f'{output}: {exc}')
        writer.writerow(row)
    if errors:
        raise ValueError(f'{len(errors)} failed components; first: {errors[0]}; see fragment_energies.csv for all')
    mhf=sum((values[(i,)][0] for i in ids),Decimal(0))
    mtot=sum((values[(i,)][1] for i in ids),Decimal(0))
    mcorr=sum((values[(i,)][2] for i in ids),Decimal(0))
    fullhf,fulltot,fullcorr=values[tuple(ids)]
    c2=sum((values[(i,j)][2]-values[(i,)][2]-values[(j,)][2] for i,j in combinations(ids,2)),Decimal(0))
    dimer_sum=sum((values[(i,j)][1]-values[(i,)][1]-values[(j,)][1] for i,j in combinations(ids,2)),Decimal(0))
    hf_int=fullhf-mhf
    approx=hf_int+c2
    direct=fulltot-mtot
    kcal=lambda value:float(value*CONVERSION)
    return dict(zip(FIELDS,[n,d.name,meta.get('parent','unknown'),';'.join(map(str,ids)),
            kcal(hf_int),kcal(c2),kcal(approx),kcal(direct),kcal(dimer_sum),
            kcal(fullcorr-mcorr),kcal(approx-direct),kcal(direct-approx)]))


def table(path,rows,fields,delimiter=','):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter=delimiter);w.writeheader();w.writerows(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('.'))
    p.add_argument('--sizes',type=int,nargs='+',default=list(range(3,19)))
    p.add_argument('--out',type=Path,default=None)
    p.add_argument('--tol',type=float,default=1e-6,help='fragment coordinate tolerance in Angstrom')
    a=p.parse_args()
    root=a.root.resolve()
    if re.fullmatch(r'n\d{2}',root.name):
        root=root.parent
    if not root.is_dir() or not any((root/f'n{n:02d}').is_dir() for n in a.sizes):
        p.error('No selected nXX directories found. Use --root /path/to/acetone_nbody_3_to_18')
    if not math.isfinite(a.tol) or a.tol<0 or any(n<3 or n>18 for n in a.sizes):
        p.error('Require nonnegative finite tolerance and sizes 3..18')
    out=a.out or root/'hf_paircorr_data'
    out.mkdir(parents=True,exist_ok=True)
    rows=[];statuses=[];failures=[];summaries=[]
    with (out/'fragment_energies.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=RAW_FIELDS);writer.writeheader()
        for n in sorted(set(a.sizes)):
            dirs=sorted(d for d in (root/f'n{n:02d}').glob('sample_*') if d.is_dir())
            passed=0
            for d in dirs:
                try:
                    rows.append(extract_sample(d,n,a.tol,writer));passed+=1
                    statuses.append(dict(n=n,sample=d.name,status='PASS'))
                except (OSError,ValueError,TypeError,KeyError,IndexError) as exc:
                    failures.append(dict(n=n,sample=d.name,reason=str(exc)))
                    statuses.append(dict(n=n,sample=d.name,status='FAIL'))
            summaries.append(dict(n=n,found=len(dirs),PASS=passed,FAIL=len(dirs)-passed,
                                  missing_of_expected_100=max(0,100-len(dirs))))
            print(f'n={n:02d}: found={len(dirs)} PASS={passed} FAIL={len(dirs)-passed}',flush=True)
    table(out/'cluster_interactions.dat',rows,FIELDS,delimiter='\t')
    table(out/'completion_by_size.csv',summaries,list(summaries[0]))
    table(out/'sample_status.csv',statuses,['n','sample','status'])
    table(out/'failed_samples.csv',failures,['n','sample','reason'])
    (out/'README.txt').write_text('All interaction energies in cluster_interactions.dat are kcal/mol.\n'
        'sotiris = full-cluster HF interaction + sum of pair correlation increments.\n'
        'Direct = full-cluster DLPNO-MP2 minus the sum of same-geometry monomer DLPNO-MP2.\n'
        'Dimer sum = sum over all pairs of (Eij - Ei - Ej), using DLPNO-MP2 totals.\n'
        'Data rows require every component to pass; raw fragment energies are Hartree.\n'
        'This is an interaction-energy reference, without isolated-monomer deformation energy.\n')
    print(f'Saved {len(rows)} complete samples: {out.resolve()}/cluster_interactions.dat')
    if not rows:
        return 1
    return 0


if __name__=='__main__':
    raise SystemExit(main())
#!/usr/bin/env python3
"""Extract HF+pair-correlation, direct DLPNO and dimer-sum interaction energies.
Run from acetone_nbody_3_to_18 or its n03 directory:
    python3 extract_dlpno_hf_paircorr.py
No plotting or new ORCA jobs. Reads n03..n18/sample_*/geometry.out,
monomers/m*.out and dimer/m*_*.out, plus metadata and matching XYZ files.
Interaction references are monomers at their unchanged cluster geometries.
"""
import argparse
import csv
import json
import math
import re
from decimal import Decimal
from itertools import combinations
from pathlib import Path

CONVERSION = Decimal('627.509474')
NUMBER = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'
FINAL = re.compile(r'FINAL SINGLE POINT ENERGY\s+('+NUMBER+r')',re.I)
SCF_TOTAL = re.compile(r'^\s*Total Energy\s*:\s*('+NUMBER+r')\s*Eh\b',re.I)
E0 = re.compile(r'^\s*E\(0\)\s*(?:[:=]\s*)?('+NUMBER+r')',re.I)


def decimal(text):
    return Decimal(text.replace('D','E').replace('d','e'))


def read_energies(path):
    hf = e0 = mp2 = None
    normal = False
    bad = False
    window = 0
    mp2_seen = False
    with path.open(errors='replace') as f:
        for line in f:
            if re.search(r'\*\s*O\s+R\s+C\s+A\s*\*',line):
                hf = e0 = mp2 = None
                normal = bad = mp2_seen = False
                window = 0
            upper = line.upper()
            if 'MP2' in upper:
                mp2_seen = True
            if 'TOTAL SCF ENERGY' in upper:
                window = 50
            if window:
                match = SCF_TOTAL.search(line)
                if match:
                    hf = decimal(match[1]); window = 0
                else:
                    window -= 1
            match = E0.search(line)
            if match:
                e0 = decimal(match[1])
            match = FINAL.search(line)
            if match:
                mp2 = decimal(match[1]); normal = False
            if 'ORCA TERMINATED NORMALLY' in upper and mp2 is not None:
                normal = True
            if any(s in upper for s in ['SCF NOT CONVERGED','SCF DID NOT CONVERGE',
                                         'ORCA FINISHED BY ERROR TERMINATION']):
                bad = True
    if bad or not normal:
        raise ValueError('ORCA failed or no normal termination after final energy')
    if hf is not None and e0 is not None and abs(hf-e0)>Decimal('0.000001'):
        raise ValueError('TOTAL SCF ENERGY and MP2 E(0) disagree; inspect output')
    if hf is None:
        hf = e0
    if hf is None:
        raise ValueError('HF reference not found (TOTAL SCF ENERGY / Total Energy or E(0)); inspect output')
    if not mp2_seen or mp2 is None:
        raise ValueError('MP2 calculation / final energy not found')
    if not hf.is_finite() or not mp2.is_finite():
        raise ValueError('nonfinite energy')
    if mp2>hf+Decimal('0.000001'):
        raise ValueError('MP2 energy exceeds HF reference; inspect parsed output')
    return hf,mp2,mp2-hf


def read_xyz(path):
    lines = path.read_text().splitlines()
    n = int(lines[0])
    if n<1 or len(lines)<n+2 or any(s.strip() for s in lines[n+2:]):
        raise ValueError(f'{path}: expected one XYZ frame')
    atoms=[]
    for line in lines[2:n+2]:
        fields=line.split()
        if len(fields)!=4 or fields[0].upper() not in {'C','H','O'}:
            raise ValueError(f'{path}: invalid acetone atom line')
        xyz=tuple(float(s) for s in fields[1:])
        if not all(math.isfinite(x) for x in xyz):
            raise ValueError(f'{path}: nonfinite coordinate')
        atoms.append((fields[0].upper(),xyz))
    return atoms


FIELDS=['n','sample','parent','molecule_ids','hf_interaction_kcal_mol',
        'pair_corr_interaction_kcal_mol','sotiris_interaction_kcal_mol',
        'direct_dlpno_interaction_kcal_mol','dimer_sum_interaction_kcal_mol',
        'full_corr_interaction_kcal_mol','approx_minus_direct_kcal_mol',
        'omitted_higher_corr_kcal_mol']
RAW_FIELDS=['n','sample','fragment','molecule_ids','output','status','HF_Eh','DLPNO_MP2_Eh','correlation_Eh','reason']


def geometry_matches(actual,expected,tol):
    return (len(actual)==len(expected) and all(a[0]==b[0] and
            all(abs(x-y)<=tol for x,y in zip(a[1],b[1])) for a,b in zip(actual,expected)))


def extract_sample(d,n,tol,writer):
    meta=json.loads((d/'metadata.json').read_text())
    ids=meta['molecule_ids_1based']
    if not isinstance(ids,list) or len(ids)!=n or len(set(ids))!=n or any(type(i) is not int or not 1<=i<=20 for i in ids):
        raise ValueError('invalid molecule IDs in metadata')
    if meta.get('size',n)!=n:
        raise ValueError('metadata size differs from directory size')
    cluster=read_xyz(d/'geometry.xyz')
    if len(cluster)!=10*n:
        raise ValueError('incorrect cluster atom count')
    blocks={i:cluster[10*j:10*(j+1)] for j,i in enumerate(ids)}
    fragments=[('cluster',tuple(ids),d/'geometry.out',d/'geometry.xyz')]
    fragments += [('monomer',(i,),d/'monomers'/f'm{i:03d}.out',d/'monomers'/f'm{i:03d}.xyz') for i in ids]
    for pair in combinations(ids,2):
        tag='m'+'_'.join(f'{i:03d}' for i in pair)
        fragments.append(('dimer',pair,d/'dimer'/f'{tag}.out',d/'dimer'/f'{tag}.xyz'))
    values={};errors=[]
    for kind,subset,output,xyz in fragments:
        row=dict(n=n,sample=d.name,fragment=kind,molecule_ids=';'.join(map(str,subset)),
                 output=str(output),status='FAIL',HF_Eh='',DLPNO_MP2_Eh='',correlation_Eh='',reason='')
        try:
            expected=[atom for i in subset for atom in blocks[i]]
            if not geometry_matches(read_xyz(xyz),expected,tol):
                raise ValueError('fragment coordinates differ from cluster')
            hf,total,corr=read_energies(output)
            values[subset]=(hf,total,corr)
            row.update(status='PASS',HF_Eh=str(hf),DLPNO_MP2_Eh=str(total),correlation_Eh=str(corr))
        except (OSError,ValueError,IndexError) as exc:
            row['reason']=str(exc);errors.append(f'{output}: {exc}')
        writer.writerow(row)
    if errors:
        raise ValueError(f'{len(errors)} failed components; first: {errors[0]}; see fragment_energies.csv for all')
    mhf=sum((values[(i,)][0] for i in ids),Decimal(0))
    mtot=sum((values[(i,)][1] for i in ids),Decimal(0))
    mcorr=sum((values[(i,)][2] for i in ids),Decimal(0))
    fullhf,fulltot,fullcorr=values[tuple(ids)]
    c2=sum((values[(i,j)][2]-values[(i,)][2]-values[(j,)][2] for i,j in combinations(ids,2)),Decimal(0))
    dimer_sum=sum((values[(i,j)][1]-values[(i,)][1]-values[(j,)][1] for i,j in combinations(ids,2)),Decimal(0))
    hf_int=fullhf-mhf
    approx=hf_int+c2
    direct=fulltot-mtot
    kcal=lambda value:float(value*CONVERSION)
    return dict(zip(FIELDS,[n,d.name,meta.get('parent','unknown'),';'.join(map(str,ids)),
            kcal(hf_int),kcal(c2),kcal(approx),kcal(direct),kcal(dimer_sum),
            kcal(fullcorr-mcorr),kcal(approx-direct),kcal(direct-approx)]))


def table(path,rows,fields,delimiter=','):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter=delimiter);w.writeheader();w.writerows(rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,default=Path('.'))
    p.add_argument('--sizes',type=int,nargs='+',default=list(range(3,19)))
    p.add_argument('--out',type=Path,default=None)
    p.add_argument('--tol',type=float,default=1e-6,help='fragment coordinate tolerance in Angstrom')
    a=p.parse_args()
    root=a.root.resolve()
    if re.fullmatch(r'n\d{2}',root.name):
        root=root.parent
    if not root.is_dir() or not any((root/f'n{n:02d}').is_dir() for n in a.sizes):
        p.error('No selected nXX directories found. Use --root /path/to/acetone_nbody_3_to_18')
    if not math.isfinite(a.tol) or a.tol<0 or any(n<3 or n>18 for n in a.sizes):
        p.error('Require nonnegative finite tolerance and sizes 3..18')
    out=a.out or root/'hf_paircorr_data'
    out.mkdir(parents=True,exist_ok=True)
    rows=[];statuses=[];failures=[];summaries=[]
    with (out/'fragment_energies.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=RAW_FIELDS);writer.writeheader()
        for n in sorted(set(a.sizes)):
            dirs=sorted(d for d in (root/f'n{n:02d}').glob('sample_*') if d.is_dir())
            passed=0
            for d in dirs:
                try:
                    rows.append(extract_sample(d,n,a.tol,writer));passed+=1
                    statuses.append(dict(n=n,sample=d.name,status='PASS'))
                except (OSError,ValueError,TypeError,KeyError,IndexError) as exc:
                    failures.append(dict(n=n,sample=d.name,reason=str(exc)))
                    statuses.append(dict(n=n,sample=d.name,status='FAIL'))
            summaries.append(dict(n=n,found=len(dirs),PASS=passed,FAIL=len(dirs)-passed,
                                  missing_of_expected_100=max(0,100-len(dirs))))
            print(f'n={n:02d}: found={len(dirs)} PASS={passed} FAIL={len(dirs)-passed}',flush=True)
    table(out/'cluster_interactions.dat',rows,FIELDS,delimiter='\t')
    table(out/'completion_by_size.csv',summaries,list(summaries[0]))
    table(out/'sample_status.csv',statuses,['n','sample','status'])
    table(out/'failed_samples.csv',failures,['n','sample','reason'])
    (out/'README.txt').write_text('All interaction energies in cluster_interactions.dat are kcal/mol.\n'
        'sotiris = full-cluster HF interaction + sum of pair correlation increments.\n'
        'Direct = full-cluster DLPNO-MP2 minus the sum of same-geometry monomer DLPNO-MP2.\n'
        'Dimer sum = sum over all pairs of (Eij - Ei - Ej), using DLPNO-MP2 totals.\n'
        'Data rows require every component to pass; raw fragment energies are Hartree.\n'
        'This is an interaction-energy reference, without isolated-monomer deformation energy.\n')
    print(f'Saved {len(rows)} complete samples: {out.resolve()}/cluster_interactions.dat')
    if not rows:
        return 1
    return 0


if __name__=='__main__':
    raise SystemExit(main())

