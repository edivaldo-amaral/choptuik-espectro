"""Regenera um certificado de disco (rouche_L_disco) depois da correcao de 11/12/2026 (fator de ||S Gamma1||):
recalcula em racionais o theta de cada ponto gravado, no (p, r) gravado, com o codigo corrigido e as caudas
propagadas (propaga_sgamma1.py), usando a mesma cauda da rodada publicada (build/reproducao/discos). Grava o disco
regenerado no lugar e um resumo antes/depois em build/correcao_sgamma1/discos/.
Uso: python scripts/regenera_discos_sgamma1.py FAIXA ARQUIVO_DO_DISCO"""
import json
import subprocess
import sys
from fractions import Fraction as Fr
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verifica_T2 as v

faixa, arq = sys.argv[1], Path(sys.argv[2]).resolve()
d = json.loads(arq.read_text())
rel = arq.relative_to(v.RAIZ)
orig = json.loads(subprocess.run(['git', '-C', str(v.RAIZ), 'show', f'HEAD:{rel}'], capture_output=True, text=True, check=True).stdout)
theta_orig = {tuple(x['p']): Fr(x['theta']) for x in orig['pontos'] if x['ok']}   # versao publicada (HEAD)
pub = json.loads((v.RAIZ/'build/reproducao/discos'/f'{faixa}_{arq.stem}.json').read_text())
cauda = v.RAIZ/pub['cauda']
rd = v._rd_com_cache()
shaA = d.get('sha256_A') or '70791ce0c30f8065f93770c36ff89c1d8290978c5abf84ab0570313bc09fd002'
zr, t3, c, cent, g, MZ, NZ, Mc, Nc = rd.contexto(v.RAIZ/v.DIR_SCHUR, v.RAIZ/d['zrig'], cauda, v.RAIZ/'build/s4/rig/E.json',
                                              1.4563e-09, v.RAIZ/d['certF'], shaA)
zpts = {tuple(zp['p']): zp for zp in zr['pontos']}
antes, depois = Fr(0), Fr(0)
for x in d['pontos']:
    if not x['ok']:
        continue
    p = complex(*x['p']); r = float(x['r']); zp = zpts[tuple(x['p'])]
    th, det = rd.theta_disco(p, r, zp, t3, c, cent, rd.qz_ponto(cent, p, NZ), g, exato=True,
                             Qf_disco=rd.Qfar_disco(p, r, Mc, Nc))
    assert th < 1, f'{arq}: theta >= 1 em {x["p"]}'
    antes = max(antes, theta_orig[tuple(x['p'])]); depois = max(depois, Fr(th))
    x['theta'] = str(th); x['theta_f'] = float(th)
d['correcao_sgamma1'] = '11/12/2026: fator de ||S Gamma1|| 2 -> 2,2883 (fundo_L.SG1); caudas propagadas'
arq.write_text(json.dumps(d, indent=1) + '\n')
out = v.RAIZ/'build/correcao_sgamma1/discos'; out.mkdir(parents=True, exist_ok=True)
res = dict(disco=str(rel), cauda=pub['cauda'], pontos=sum(x['ok'] for x in d['pontos']),
           pior_theta_antes=float(antes), pior_theta_depois=float(depois), margem_antes=float(1 - antes),
           margem_depois=float(1 - depois), pior_theta_depois_racional=str(depois))
(out/f'{faixa}_{arq.stem}.json').write_text(json.dumps(res, indent=1) + '\n')
print(json.dumps(res))
