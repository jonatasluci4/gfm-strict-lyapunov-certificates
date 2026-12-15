# Leitura: arXiv:2511.15286 — Kim, Kim, Cui, Jung (v1, 19 Nov 2025; "letter", 5 pp., IEEE TPEL)
Lido por inteiro.
## Modelo [LIDO]
GFM-VSC com APC (K_APC, ωc), controle de sequências positiva/negativa via DSOGI, limitador elíptico (ECL) com fator comum c=min{1, Ilim/imax_ref} (eq. 1–4, p.2). Com anti-windup (integrador zerado durante limitação) o laço interno+ECL ≡ resistência R_eq=(1−c)/(c K_VP) idêntica nas sequências + e − (eq. 9–10). Rede: Thévenin Zg1 + Zg2 (falta entre). Potência P_o=P+ + P− (+P_2ω desprezado por banda<5 Hz) (eq. 11). Curva P–δ: eq. (16)–(17); dinâmica δ̇=ωn ω, ω̇=ωc K_APC (Pref − Po(δ)) − ωc ω (eq. 18).
## Parâmetros [LIDO]
Eref=1,1; Xg=0,2; Rg=0,04; Ilim=1,2; Pref=0,7; ωn=2π60; ωc=2π·0,3; K_APC=0,02. CCT calculado 0,264 s; experimento (2 kVA): estável 0,27 s, instável 0,28 s.
## Resultado/limitações
P− sempre negativa ⇒ piora estabilidade e pode eliminar SEP. 1 GFM em Thévenin; faltas assimétricas SLG/DLG/LL; sem N≥2, sem Lyapunov/ROA formal; limitador elíptico; sem código (nenhum link). **Observação:** o texto não menciona dinâmica de tensão.
