# Leitura: arXiv:2403.05236 — Arjomandi-Nezhad, Guo, Pal, Yang (v3, 1 Oct 2024; IEEE TEC)
Lido por inteiro (13 pp.; pp.12–13 são referências).
## Modelo [LIDO]
GFM VSG de 3 camadas (APC + RPC; controlador de tensão PI + corrente) em rede Thévenin Vg∠0 com Z=R+jX=Z e^{jφ}, α=atan(R/X) (§II, p.2). Cap. do filtro desprezada. RPC assumido gerando tensão nominal. Balanço: P0−P=2H dω/dt + (1/Dp)(ω−ω0); dδ/dt=ωn(ω−ω0) (eq. 19–20, p.5). Potência normal: P_unsat=(V_d^ref)²/Z·sinα + Vg V_d^ref/Z·sin(δ−α) (eq. 1). Limitador CACRS (ângulo constante β no referencial local): i_sd=Imax cosβ, i_sq=Imax sinβ; V_sat de (3)–(4); P_sat = R Imax² + Vg Imax cos(δ+β) (eq. 5, p.3). Conjunto de entrada S: |δ|≥δsat (eq. 6–8); conjunto de retorno R(β) (eq. 9–18) assumindo PI saturados (±umax), anti-windup por clamping. Equilíbrios SEP (21), UE1 (22), UE2 (23), satSEP (24).
## Premissas [LIDO]
Um único GFM (ou fazenda de n idênticos agregados, n=816) contra Thévenin; tensão de referência nominal (RPC); aproximação ud, uq ∈ {±umax}, umax≪Imax; X/R variável; análise de Seção V assume R e S complementares.
## Resultado principal [LIDO]
Forma fechada do conjunto de ângulos de retorno R(β); mostra que pode haver convergência ao satSEP (C1: satSEP∈S; C2: satSEP∉R∪S e trajetória nunca entra em R); β afeta pós-falta e ROA; ROA calculada numericamente (Fig. 9, 11, 17).
## Parâmetros do exemplo (Tabela II p.9; Tabela III p.10) [LIDO]
Sb=310 MVA, Vb=400 V, Vdc=1200 V, n=816, fn=60 Hz, Dp=0,03 pu, H=2 pu, Δωmax=0,0066, V_d^ref=1, Imax=1,2 pu, Xtr=0,16, umax=0,063; Thévenin pós-falta 0,3 pu X/R=20 (Z=0,46); P0=0,87 pu; falta 0,95 pu de afundamento; casos A–H com β, δaf, R, δSE^s, δUE1 listados na Tabela III (p.10).
## Limitações literais
"analysis of this GFM farm would be more complicated" se não idênticos/mesmo local (p.9); só falta (afundamento), "only tested and verified under fault disturbances" (p.12); sem N>1 de redes; sem Lyapunov; CACRS apenas (outros CRS remetidos a refs.); fora do escopo: δ passando UE1 (potência negativa/DC link, p.6).
## Código/dados
Simulink/MATLAB citado ("simulated in Simulink/MATLAB [35]", p.9); sem URL de código no texto. Ver `notas/codigo_aberto.md`.
