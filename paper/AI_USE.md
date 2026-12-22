# Use of AI assistants: dated account

Supplementary to Section 7.5 ("Additional verification and scope of the checks") and to the statement "Use of AI
tools" of the paper. At the time of this revision, the mathematical arguments and computational certificates have not
undergone independent expert review. The model identifiers are those recorded in the session logs of the tools (Claude Code project logs and Codex session files); dates are in 2026.

| dates | tool | models | what was done |
|---|---|---|---|
| 10 Sep | OpenAI Codex agent | `gpt-5.6-luna`, `gpt-5.6-sol` | first exploratory session, from the author's request to study the unstable spectrum of the solution of Reiterer and Trubowitz |
| 11–23 Sep | Claude Code (Anthropic) | `claude-opus-5` | main assistant: formulation, code, certificates, documentation |
| 14–16 Sep | OpenAI Codex agent | `gpt-5.6-sol`, `gpt-6-astra`, `gpt-reserve` | work continued while the Claude quota was exhausted: notes and scripts on the formulation, the reduction of sector B, the reconstruction and the local gauge analysis; audited on 16 Sep (`docs/AUDITORIA_MATEMATICA_16SET.md`, `docs/AUDITORIA_FISICA_16SET.md`) and later re-derived or checked |
| 16–17 Sep | OpenAI Codex agent | `gpt-6-astra` | delegated tasks whose output is checked mechanically (`.codex-runs/2026-09-16-setorB-6x18/`) |
| 23 Sep – 8 Oct | Claude Code | `claude-opus-5-5` | main assistant: the counting certificates, the lemmas of Section 4, the reproduction package, the manuscript |
| 24 Sep | OpenAI Codex agent | `gpt-5.6-luna` | one check of the tiles, which turned out to be superficial and is not counted (`docs/AUDITORIA_S3A_TILES_24SET.md`) |
| 24 Sep – 9 Oct | Claude agents (clean context) | `claude-fable-5-1` | the twelve independent checks listed below (`.codex-runs/*revisao*`), the last two on the whole manuscript (8 Oct) and on the certificate at s\* (9 Oct) |
| 8–9 Oct | ChatGPT (OpenAI) | Sol 6.1 | readings of the draft by the author's request; their comments were checked against the certificates and sources before being incorporated |
| 22 Oct | Claude Code | `claude-opus-5-5` | adaptation of the manuscript for Classical and Quantum Gravity: the abstract, the introduction ("What is new", "How to read this paper"), the new Section 8.2 and the AI disclosure statement |
| 22 Oct | OpenAI Codex agent | `gpt-6.1-sol` | independent check of the revised passages (`.codex-runs/2026-10-22-revisao-artigo-cqg/`); its comments were checked against the manuscript and the sources before being incorporated |
| 13 Nov | Claude (claude.ai web interface) | `claude-opus-5-5` | adaptation of the manuscript for the SIAM Journal on Applied Dynamical Systems: title, abstract, keywords and MSC, the introduction ("What is new", "Related work"), the discussion, the AI statements moved to the Acknowledgements, the bibliography (21 to 53 entries) and the cover letter |
| 13 Nov | Claude agent (clean context) | `claude-fable-5-2` | independent check of the 53 references and of the 111 citations in the text and the cover letter against the cited works (`docs/revisao_citacoes_2026-11-13/`): no nonexistent, wrong or overstated citation; six bibliographic corrections and four imprecise sentences |
| 13 Nov | Claude Code | `claude-opus-5-5` | check of that report against the sources, the corrections, the statements about the project's own history checked against the repository, and the page format of the journal; at the author's request, the bibliography was reduced to 38 entries (works only illustrating breadth were removed) and the Newton–Kantorovich citation was replaced by an open source with the contraction argument written out |
| 11–12 Dec | Claude Code | `claude-opus-5-5` | correction of the bound of the norm of S Γ₁ on the torus space (factor 2 replaced by √(3+√5) ≤ 2.2883), after a possible defect was reported by another session working on a related project of the author; regeneration of the certificates that depend on it, and the bound of the derivatives of the background correction (`docs/CORRECAO_SGAMMA1.md`) |
| 22 Dec | ChatGPT (OpenAI) | not recorded | two readings of drafts of version 3 at the author's request; each comment was checked against the text, the code and the certificates before being used. The second reading pointed out that the text did not say with which parameter, μ or μ_A, the operator Q₀ is built |
| 22 Dec | Claude Code | `claude-opus-5-6` | version 3 of the manuscript in English and Portuguese: the correction, the points raised in that reading, the lemma on the background correction in Appendix A, the derivation of √(3+√5) there, the definition of Q₀ with μ_A, the two figures, the guides at the beginning of the sections, and shorter statements on the use of AI |

## Roles

The assistants wrote most of the code, carried out most of the derivations and computations, prepared the
documentation, and drafted the manuscript. The author posed the problem (the unstable spectrum of the solution of
Reiterer and Trubowitz, which its authors left open), directed the work, chose among the approaches, ran the
computations on the author's own and on borrowed machines, checked the results, and is responsible for all of the
content. Everything produced with the Codex agent on 14–16 September was audited and re-derived or checked before use.

## The twelve independent checks

These are checks by AI agents and do not replace peer review. The protocol was designed so that a check produces
verifiable evidence rather than an opinion:

- the checking agent ran on a different model (`claude-fable-5-1`) from the one that produced the work, with a clean
  context;
- it was given the precisely stated claims, the derivations under review, and the code and data, but not the author's
  conclusions or earlier audits;
- it had to deliver one artifact per claim: an independent derivation, an independent implementation, or a direct
  computation of the true quantity to compare with the bound;
- a snapshot with a SHA-256 manifest was taken before each check and compared after it.

What was checked:

- the tiles of the proposition on the injectivity of K (an earlier check of them with another tool was superficial and
  is not counted);
- the certificates at s_K (with the Rouché argument for K), at μ and at s\*;
- the Rouché arguments of the two bands, including the certificate at s_B;
- the structural lemmas and the chain of the proof;
- the gauge lemma, the forward reconstruction and the converse;
- the modelling assumptions;
- the whole manuscript, claim by claim against the certificate files.

What was not: the symbol computations of the lemma on the numerical range of the background were examined only in
their use, not recomputed.

None of the checks overturned a result. All of them found gaps, mostly of traceability or of statement, and some of
derivation. For instance, one found that an early version of the tiles used the dyadic approximation of μ instead of
the true value, and another that the deflation error outside the finite box had been omitted. These were corrected
before the results were used. The checks did not detect the wrong factor in the bound of S Γ₁, which was corrected in
version 3. The reports and artifacts are in the repository (`.codex-runs/`).
