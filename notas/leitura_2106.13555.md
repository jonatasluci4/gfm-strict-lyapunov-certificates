# Leitura: arXiv:2106.13555 — Kkuni & Yang (v1, 25 Jun 2021)
"Effects of current limit for grid forming converters on transient stability: analysis and solution". Texto integral lido (8 pp.) a partir de `fontes/2106.13555.pdf` (extração via pypdf; equações com formatação degradada, conferir contra PDF).

## Modelo [LIDO]
- GFC com laço interno de corrente e referência de corrente por admitância virtual (Fig. 1–2, §II, p.2–3). Controle de potência lead-lag PC(s) (eq. 1): Δω_vsc = (Kpp s + Kip)/s + Kgp)·(P*_o − P_fb); ganhos de H, Rd, ζ por eq. (2)–(3) (p.2).
- Modelo eletromagnético quase-estacionário: I*_pcc = (E − v_pcc)/(Rv + jXv) (eq. 4). Limitador circular (eq. 5): i_lim = I*/K_Clim, K_Clim=|I*|/I_Lim (p.3).
- Potência transferida (eq. 9, p.3): P = E Vg sinδ / X_T se |i|≤I_Lim; senão P = E Vg sinδ · I_Lim / sqrt(Vg²+E²−2 E Vg cosδ).
- Proposta: realimentar potência virtual P_virt a partir da corrente não saturada (eq. 14, 18).
## Premissas [LIDO]
Tensão/Q lentos (dinâmica de tensão e Q **não** modeladas, p.3); DC link ignorado; limitador rápido (separação de escalas); só reatâncias (R/X baixo); E=Vg=1 pu, X_T=0,5 pu (incl. 0,3 pu interna), I_Lim=1,1 pu, ζ=0,4, H=10 s (p.4).
## Resultado principal [LIDO]
Análise (curva P–δ, critério de áreas iguais) de RoCoF, salto de fase e afundamento (0,5 pu, 0,3 s) com e sem limite; limitação reduz δ_max; potência virtual estende a margem. Validação PHIL (1 GFC em barramento infinito e IEEE-9 modificado).
## Limitações literais
"voltage control and reactive power control dynamics are not accounted for" (p.3); estudos anteriores restritos a barramento infinito (p.1). Análise qualitativa/ilustrativa, sem prova de Lyapunov, sem N≥2 analítico.
## Código/dados
Não há link de código no texto lido. [GitHub/páginas dos autores: ver `notas/codigo_aberto.md`]
