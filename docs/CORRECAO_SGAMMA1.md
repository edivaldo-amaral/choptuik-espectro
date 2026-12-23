# Correção de 11/12/2026: o fator de ‖SΓ₁‖ nos termos de μ

## O defeito

Os certificados usam os dados de Reiterer–Trubowitz μ_A no lugar do parâmetro exato μ, com |μ − μ_A| ≤ 3,88·10⁻¹¹
(`DELTA_MU`). Os termos que carregam essa diferença contêm SΓ₁ agindo no espaço do toro 𝕋(a,b).

A versão publicada cotava ‖SΓ₁‖ por 2·‖R_ξ‖, com ‖R_ξ‖ ≤ `norma_divxi(5/4)` = 5,2773. O fator 2 é a maior soma de
coluna da matriz dos módulos dos coeficientes de Γ₁: C = [[1, 2], [1, 0]] nos modos pares e [2] nos ímpares. A soma
de coluna é a norma ℓ¹ → ℓ¹. A norma do toro, porém, soma as componentes em ℓ² com os mesmos pesos (artigo, Seção 2;
código, `pesos`). Nela o fator certo é a norma espectral ‖C‖₂ = √(3 + √5) = 2,2882456…

A desigualdade publicada é verdadeira numericamente, mas só porque ‖R_ξ‖ está superestimada. Com SΓ₁ montado a
partir de `fontes`, em N = 60, 200 e 400:
- nos modos pares, ‖SΓ₁‖ = 2,2882·‖R P_ímpar‖ ≈ 10,16 ≤ 2·5,2773 = 10,55;
- nos ímpares, o fator é 2,0000.

A justificativa escrita no código não valia.

A dedução do fator, em poucas linhas, está no artigo (versão 3, Lema A.2: `\label{lem:SG1}`).

## O que mudou no código

- `scripts/fundo_L.py`:
  - a constante nova `SG1 = 2.2883` (‖C‖₂ arredondada para cima) substitui o fator 2 em `eps_mu_L`;
  - `matriz_M` em valor absoluto (o termo de arredondamento de `dB_L`) passou a incluir μSΓ₁. O efeito é de
    9·10⁻¹⁶.
- O mesmo fator 2 aparecia em mais cinco lugares, todos multiplicados por `DELTA_MU`; os cinco passaram a usar
  `fundo_L.SG1`:
  - `scripts/nk_L2_Z.py` (resíduo da etapa A);
  - `scripts/nk_L2_T.py` e `scripts/nk_L3_T.py` (resíduo da etapa B);
  - `scripts/nk_L3_E.py` (`rL` e `nB`).
- `ε_μ` subiu 3,684·10⁻⁹ em todos os pontos, por exemplo 2,821·10⁻⁸ → 3,189·10⁻⁸ em μ_A.

## Como os certificados foram refeitos

1. **Etapas A e B** (`Z.json`, `T3.json` das quatro pastas NK e as 15 caudas dos discos). Não foram recalculadas do
   zero, porque isso pede os 16 GiB de matrizes.
   - `scripts/propaga_sgamma1.py` soma, a cada grandeza gravada que depende de ε_μ ou do arredondamento, uma cota
     superior da mudança, com folga para cima.
   - O script recusa rodar duas vezes e grava um relatório em `build/propaga_sgamma1.json`.
   - Cada incremento majora a mudança da fórmula correspondente de `nk_L2_Z.py` e `nk_L3_T.py`:
     - `dM`, `erro_Y`, `aZ`, `epsZ` e `YZ` da etapa A;
     - `N` (com `rho` na diagonal), `TZ`, `Nf`, `K`, `Y`, `desc`, `beta` e `pert` da etapa B.
   - A primeira versão do script esquecia dois termos: o `pert·nQ²` dentro do erro de `K` (a sensibilidade usada
     pelos discos e pelas janelas) e a soma em ℓ² dos erros dos modos de um grupo far em `Nf`. Os arquivos foram
     restaurados da v2 e propagados de novo com o script corrigido. Todas as etapas seguintes foram refeitas a
     partir daí.
   - `build/faixaB/cauda/nk3_0_5.json` não foi tocado: não tem ε_μ, e nenhuma verificação o lê.
2. **Etapas C, D e E** (`C3.json`, `D.json`, `E.json`): refeitas em racionais com o código corrigido.
   - O E precisa de `CHOPTUIK_EPS_FUNDO_L=4.7e-08`, a mesma variável que `verifica_T2.py` fixa. Sem ela, o `rt` cai
     na cota genérica, 25 vezes maior.
3. **Os 175 pontos dos 22 discos de Rouché**: θ recalculado em racionais no mesmo (p, r) gravado, com o código
   corrigido e as caudas propagadas (`scripts/regenera_discos_sgamma1.py`). Os resumos estão em
   `build/correcao_sgamma1/discos/`.
4. **Janelas A e B**: refeitas com `rouche_L_janelas.py` e a mesma variável.
5. **Nível 1** (`verifica_T2.py`, no notebook, com o código e os dados corrigidos):
   - `--so cobertura_A,cobertura_B,contagem_A,contagem_B,nk_s3b,nk_s4,nk_raizB,nk_0733,testemunho_s3b,testemunho_raizB,identificacao_s4`:
     **11/11 OK** em 782 s. Os testemunhos e a identificação foram recalculados pelo verificador e bateram com os
     gravados. Registro em `build/correcao_sgamma1/nivel1_correcao.json` e `logs/nivel1_correcao.txt`.
   - `--disco` nos 22 discos (a conferência `discos_A`/`discos_B`, que recalcula θ do zero): 175 pontos, todos
     com θ < 1, **idênticos bit a bit** aos gravados (diferença 0, 175 exatos). Os resultados substituem os da
     reprodução de outubro em `build/reproducao/discos/`; o log está em `logs/nivel1_discos_correcao.txt`.
   - As conferências `janelas_A`/`janelas_B` do verificador rodam o mesmo `rouche_L_janelas.py` do passo 4 e não
     foram repetidas.

## Números antes e depois

| Certificado | Grandeza | Publicado (v2) | Corrigido |
|---|---|---|---|
| NK μ (S4) | θ | 0,880172 | **0,8801722 → 0,880173** |
| NK s_K (S3b) | θ | 0,839937 | 0,8399364 |
| NK 0,7332 | θ | 0,805721 | **0,8057210141 → 0,805722** |
| NK s_B + i/2 | θ | 0,91153 | 0,9115274 |
| NK s_B + i/2 | r | 7,81·10⁻⁵ | **7,8181·10⁻⁵ → 7,82·10⁻⁵** |
| NK s_B + i/2 | \|λ* − λ₀\| | 3,67·10⁻⁵ | **3,6709·10⁻⁵ → 3,68·10⁻⁵** |
| identificação S4 | ‖x_g − x₀‖ | 1,82·10⁻⁵ | 1,81556·10⁻⁵ |
| testemunho S3b | folga | ≥ 0,16975 | 0,1697582 |
| testemunho raiz B | folga | ≥ 0,35469 | 0,3546929 |
| discos de Ω_A | max θ | 0,99842 | **0,9984354 → 0,99844** |
| discos de Ω_B | max θ | 0,99908 | **0,9990990 → 0,99910** |
| pior disco (reprodução) | θ | 0,999074 | **0,99910** |
| janelas A (não impresso) | max ρ_J | 0,1487852 | 0,1487853 (+1,5·10⁻⁷) |
| janelas B (não impresso) | max ρ_J | 0,1516645 | 0,1516645 (+7·10⁻⁹) |

Em negrito estão os números impressos no artigo que mudaram. Os valores novos foram arredondados para cima, e o
artigo foi atualizado em `paper/sec` e `paper/sec_pt`, nos arquivos `roots.tex`, `counting.tex` e
`computation.tex`. As cotas de `PUBLICADO_NK` no `verifica_T2.py` também foram atualizadas.

Nos discos, os 175 pontos seguem com θ < 1. O maior aumento de θ num disco foi 2,52·10⁻⁵ (Ω_B, centro 0,5), e a
menor margem 1 − θ caiu de 9,26·10⁻⁴ para 9,01·10⁻⁴. Nas janelas, todas as 20 regiões seguem sem zeros em Ω; o
maior aumento de ρ_J numa região foi 1,5·10⁻⁷.

Todos os certificados continuam válidos com folga, e as conclusões não mudam.

## Inventário e apêndice C

- `build/reproducao/inventario.json` e `docs/REPRODUCAO_MAPA.md`: sha256 e tamanho refeitos para os 55 arquivos que
  mudaram (os 54 certificados acima e `build/nk733/MANIFEST.sha256`, cujas linhas de `Z.json`, `T3.json` e `C3.json`
  foram atualizadas).
- `scripts/digest_certificados.py` refez `build/reproducao/digests.json` e a tabela do apêndice C
  (`paper/sec{,_pt}/app_certificates_table.tex`). Mudaram 5 dos 11 digests:

| Passo | Alegação | Digest publicado | Digest corrigido |
|---|---|---|---|
| 6 | faixa A | `c8a9c24901eb3993` | `943393cd750322c4` |
| 7, 10 | faixa B e raiz B | `a62dc9d0d789e2fc` | `38d4a9d610f4ce8b` |
| 8 | μ (S4) | `891bdaa6bcbfb3c5` | `b7093516ac7ee6cd` |
| 9 | s_K (S3b) | `8d44ed8d74426b3a` | `d6ec0176b69e0c5c` |
| 11a | 0,7332 | `31458d42757f59dd` | `1b39ec3349c8197e` |

  Os outros seis (passos 0, 4, 5, 11, 11b e 11c) saíram iguais aos publicados, o que confere o script.
- Os arquivos pesados do depósito de dados (10.5281/zenodo.23222363) não dependem de ε_μ e não mudaram.

## Dois arredondamentos na tabela NK (22/12)

Com os números impressos na v2, a desigualdade Y + θr + Z₂r² ≤ r falhava na última casa em μ e em s_K, só pelo
arredondamento de r (com os racionais exatos ela vale nas quatro linhas). A v3 imprime r = 6,08·10⁻⁵ (era 6,07·10⁻⁵) e
3,80·10⁻⁴ (era 3,79·10⁻⁴), e as três desigualdades passam a valer com os números impressos. Os certificados não mudaram;
`PUBLICADO_NK` em `scripts/verifica_T2.py` acompanha os valores impressos.

## Quem conferiu

O defeito foi apontado por uma sessão de IA (Claude) que trabalhava num projeto vizinho. Outra sessão de IA conferiu
de forma independente:
- leu a definição da norma no artigo;
- montou SΓ₁ a partir do código e calculou a norma diretamente;
- refez os certificados como descrito acima.

Esta correção não passou por revisão independente de especialistas.

O artigo do quadrupolo (T3) não é afetado. Ele usa ‖SΓ₁‖ ≤ 80/9 de Reiterer–Trubowitz, na norma ℓ¹ ponderada deles,
em que a soma de coluna é a norma certa.
