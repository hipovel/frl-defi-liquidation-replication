"""Generate the 500-point health paths for the standalone vector drawing."""
from replicate import D, V, L, UB, HC, MD, MV, GAMMA, geometry, Q
from pathlib import Path
import sys
assert (D,V,L,HC,MD,MV,GAMMA)==(2100,2184,Q('0.83'),Q('0.95'),2000,2000,Q('0.5'))
path = Path(__file__).with_name('paths.dat')
rows=['principal debt deposit_hf repay_hf']
for j in range(500):
    u=UB*j/499
    rows.append(' '.join(format(float(v),'.14f') for v in (u,D-u,L*(V+u)/D,L*V/(D-u))))
g=geometry(250)
assert g['add_hf']>HC and g['equal_principal_repay_hf']>g['add_hf']
assert g['equal_principal_debt']<MD<=D
result='\n'.join(rows)+'\n'
if '--write' in sys.argv: path.write_bytes(result.encode())
assert path.read_bytes()==result.encode()
print('PASS: 500 pairs of health factors and the two $250 interventions.')
