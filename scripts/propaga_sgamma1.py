"""Propaga aos certificados gravados (T3.json das etapas B e das caudas de Rouche, Z.json da etapa A) a correcao de
11/12/2026 do fator de ||S Gamma1||: 2 -> SG1 = 2,2883 (= ||C||_2 arredondado para cima; ver fundo_L.eps_mu_L) e a
inclusao de mu S Gamma1 no termo de arredondamento de fundo_L.matriz_M.

Por que basta propagar. A correcao so muda tres escalares que as etapas A e B somam a cotas ja certificadas:
  d_emu = eps_mu_L corrigido - eps_mu gravado, no lambda0 do arquivo (entra em pert, beta e nos termos de mu);
  d_arr >= arred novo - arred antigo de dB_L (matriz_M em valor absoluto ganhou mu |fac| nd na banda d = 0);
  d_Y   = DELTA_MU (SG1 - 2) norma_divxi, nos residuos (nk_L2_Z: dr; nk_L3_T/nk_L2_T: pert do residuo).
(Versao 2 deste script, 11/12/2026: a primeira deixava de fora o termo pert nQ^2 de K e a soma em l2 dos erros
dos modos de um grupo far; os arquivos foram restaurados da v2 publicada e propagados de novo.)
Cada campo gravado e uma cota da forma  c0 + coef * (termo que mudou), com coef >= 0 conhecido em funcao de campos
gravados (nV, nQ, tV, nQZ, nQT, dQZ, dQT, Qfar). Somamos coef * aumento, com coef MAJORADO quando o exato nao esta
gravado (por exemplo nQ por coluna <= nQ do nivel, que e max(||Q0|| + erro) sobre os modos do nivel). O resultado e de
novo uma cota valida, possivelmente um pouco pior que um recalculo completo das etapas A e B (que exigiria os dados
pesados do Zenodo). A etapa C (nk_L3_C), a identificacao (nk_L3_E), os discos e as janelas sao depois refeitos com o
codigo corrigido a partir destes arquivos.

Uso: python scripts/propaga_sgamma1.py ARQ.json [...]   (T3*.json; o Z.json da mesma pasta e propagado junto)
     --relatorio saida.json grava, por arquivo, os incrementos aplicados.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import closed_form as cf
import fundo_L
import nk_L as nk
from tile_perron import DELTA_MU
from fundo_L import gamma_real

FP = 1 + 1e-12          # FATOR_PESO das etapas
PAD = 1 + 1e-9          # folga para cima em todo incremento calculado em ponto flutuante
ND = cf.norma_divxi(fundo_L.K2)
# d_arr: ||M_abs(0)|| cresce no maximo ||Delta M||_2 = MU nd ||C||_2 <= MU nd SG1; arred = gamma_12 sum K1^|d| norma_Bd
D_ARR = gamma_real(12)*fundo_L.MU*ND*fundo_L.SG1*1.0001*PAD
D_TOT = D_ARR*1.0001*PAD                        # total = (arred + resto + rt)*1.0001
D_Y = DELTA_MU*(fundo_L.SG1 - 2)*ND*PAD
# far (Nf): o erro de um grupo e sqrt(soma erro_k^2) sobre os <= n_w modos do grupo (n_w <= 2 W - 1 = 31 com W = 16);
# o aumento de sqrt(soma) e <= sqrt(n_w) max(D_TOT dQ + D_ARR nQ) <= sqrt(n_w) 2,0004 D_ARR nQ, e o de pert nQ e
# (d_emu + D_TOT) nQ. 64 D_ARR cobre os dois para n_w <= 990.
C_FAR = 64


def lam0_de(t3: dict, z: dict | None) -> complex:
    v = t3.get('lam0', z.get('lam0') if z else None)
    if v is None:
        raise ValueError('lambda0 ausente no T3.json e no Z.json')
    return complex(*v) if isinstance(v, list) else complex(v)


def propaga_z(z: dict, d_emu: float, emu_novo: float) -> dict:
    tV = z['tV']; inc = {}
    dM = d_emu + D_ARR*z['nQZ'] + D_TOT*z['dQZ']                     # (arred40 + rt) nQZ + nBL dQZ + emu
    dY = D_ARR*z['nQT'] + D_TOT*z['dQT']                              # arred40 nQT + nBL dQT
    inc['dM'] = dM*PAD
    z['dM'] += inc['dM']
    inc['rhoZ'] = tV*z['dM']*FP - z['rhoZ']                           # rhoZ = tV dM FP, refeito com o dM novo
    z['rhoZ'] = tV*z['dM']*FP
    inc['erro_Y'] = dY*PAD
    z['erro_Y'] += inc['erro_Y']
    inc['aZ'] = tV*(dY + d_emu*z['nQT'])*FP*PAD                       # aZ = (... + tV (dY + (rt + emu) nQT)) FP
    z['aZ'] += inc['aZ']
    # epsZ = tV (nBL D + (fb_total + emu) Qf) FP, com nBL D <= epsZ/(tV) e nBL >= NORMA_BL
    inc['epsZ'] = (tV*(D_TOT + d_emu)*z['Qfar']*FP + D_TOT*z['epsZ']/nk.NORMA_BL)*PAD
    z['epsZ'] += inc['epsZ']
    inc['YZ'] = tV*(1.0001*D_ARR + D_Y)*FP*PAD                        # dr = ... + (arred40 + rt)1.0001 + DELTA_MU(J1h + SG1 nd)
    z['YZ'] += inc['YZ']
    z['dB_L']['arred'] += D_ARR; z['dB_L']['total'] += D_TOT
    z['eps_mu'] = emu_novo
    return inc


def propaga_t3(t3: dict, d_emu: float, emu_novo: float, Qf: float, nQZ: float) -> dict:
    nV, nQ = t3['nV'], t3['nQ']
    k = len(nV); inc = {}
    dp = (d_emu + 4*D_ARR)*PAD            # pert (fb_total + emu) + erro (arred nQ + nB dQ, dQ <= nQ) por ||Q0 P_c||
    MZ = max(nQZ, max(nQ))                # ||Q0 P_Z|| <= max dos niveis (Z esta nos niveis centrais) e nQZ
    t3['pert'] += d_emu + D_TOT
    t3['beta'] += d_emu                   # beta = (NORMA_BL + rt) Qf + emu
    inc['desc'] = ((d_emu + D_TOT)*Qf + D_TOT*t3['desc']/nk.NORMA_BL)*PAD    # nB D + pert Qf
    t3['desc'] += inc['desc']
    N = t3['N']; mx = 0.0
    for i in range(k):
        for j in range(k):
            if N[i][j] != 0:
                d = nV[i]*dp*nQ[j]*FP
                N[i][j] += d; mx = max(mx, d)
    inc['N_max'] = mx
    TZ = t3['TZ']; mx = 0.0
    for i in range(k):
        if TZ[i] != 0:
            d = nV[i]*dp*MZ*FP
            TZ[i] += d; mx = max(mx, d)
    inc['TZ_max'] = mx
    dpf = (d_emu + C_FAR*D_ARR)*PAD     # ver C_FAR
    Nf = t3['Nf']; mx = 0.0
    for g in range(len(Nf)):
        for j in range(k):
            if Nf[g][j] != 0:
                d = dpf*nQ[j]*FP
                Nf[g][j] += d; mx = max(mx, d)
    inc['Nf_max'] = mx
    if any(t3.get('Y', [])):                                          # residuo (so etapa B de NK)
        dres = (D_Y + 1.0001*D_ARR)*PAD
        t3['Y'] = [y + (nV[i]*dres*FP if y else 0.0) for i, y in enumerate(t3['Y'])]
        inc['Y_max'] = max(nV)*dres*FP
    if any(t3.get('K', [])):
        # sensibilidade (Rouche, nk_L3_T.produto_cert_Q2): K = (t + nV erro2) FP com
        # erro2 = sqrt(e2) + nB dQ2 + arred nQ2 + pert nQ2, nQ2 = nQm^2 >= dQ2: o aumento e
        # nV (D_TOT dQ2 + D_ARR nQ2 + (d_emu + D_TOT) nQ2) FP <= nV (d_emu + 4 D_ARR) nQm^2 FP
        nQm = t3['nQm']
        dK = [nV[i]*(d_emu + 4*D_ARR)*nQm[i]**2*FP*PAD for i in range(k)]
        t3['K'] = [x + (dK[i] if x else 0.0) for i, x in enumerate(t3['K'])]
        inc['K_max'] = max(dK)
    t3['dB_L']['arred'] += D_ARR; t3['dB_L']['total'] += D_TOT
    t3['eps_mu'] = emu_novo
    return inc


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('arquivos', nargs='+', type=Path)
    ap.add_argument('--relatorio', type=Path)
    a = ap.parse_args()
    rel = dict(SG1=fundo_L.SG1, nd=ND, d_arr=D_ARR, d_tot=D_TOT, d_Y=D_Y, arquivos={})
    for arq in a.arquivos:
        t3 = json.loads(arq.read_text())
        zarq = arq.parent/'Z.json'
        z = json.loads(zarq.read_text()) if (arq.name == 'T3.json' and zarq.exists()) else None
        lam0 = lam0_de(t3, z)
        emu_novo = fundo_L.eps_mu_L(lam0)
        d_emu = emu_novo - t3['eps_mu']
        if z is not None and z['eps_mu'] != t3['eps_mu']:
            raise ValueError(f'{arq}: eps_mu diferente em T3.json e Z.json')
        if not 0 < d_emu < 1e-7:
            raise ValueError(f'{arq}: d_emu = {d_emu} fora do esperado (o arquivo ja foi propagado?)')
        Qf = t3.get('Qfar', z['Qfar'] if z else None)
        nQZ = t3.get('nQZ', z['nQZ'] if z else None)
        r = dict(lam0=[lam0.real, lam0.imag], eps_mu_antigo=t3['eps_mu'], eps_mu_novo=emu_novo, d_emu=d_emu)
        r['T3'] = propaga_t3(t3, d_emu, emu_novo, Qf, nQZ)
        arq.write_text(json.dumps(t3, indent=1) + '\n')
        if z is not None:
            r['Z'] = propaga_z(z, d_emu, emu_novo)
            zarq.write_text(json.dumps(z, indent=1) + '\n')
        rel['arquivos'][str(arq)] = r
        print(f'{arq}: eps_mu {r["eps_mu_antigo"]:.6e} -> {emu_novo:.6e}; maior incremento em N {r["T3"]["N_max"]:.2e}'
              + (f'; rhoZ +{r["Z"]["rhoZ"]:.2e}' if z is not None else ''))
    if a.relatorio:
        a.relatorio.write_text(json.dumps(rel, indent=1) + '\n')


if __name__ == '__main__':
    main()
