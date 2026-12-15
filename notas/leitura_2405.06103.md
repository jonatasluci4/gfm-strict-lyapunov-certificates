# Leitura: arXiv:2405.06103 — Ávila-Martínez, Renedo, Rouco, García-Cerrada, Sigrist, Guillaud, Qoria (v1, 9 May 2024; PSCC 2024 / EPSR)
Lido por inteiro (23 pp.).
## Modelo [LIDO]
GFM-VSC com VSM (2H dΔω/dt = p0 − p − DΔω, eq. 1, p.3), cascata tensão/corrente em dq, resistência virtual transitória, limitadores CSA (saturação de módulo), VI-CL (impedância virtual x_VI=kprVI σ_{x/r} Δi, eq. 3–6, p.5) e híbrido HCL; reforços rápidos de tensão (FVB-L, FVB-WACS, eq. 7, 9). Análise EAC com 1 GFM em barramento infinito: p_g = v_f v_e/x_tot sinδ; CSA: eq. (13) p.8 (mesma forma de Kkuni eq. 9); HCL: eq. (15). Simulação: Kundur 2 áreas 100 % GFM (4 VSC de 900 MVA, 50 Hz) em VSC_Lib (Matlab+Simulink+SimPowerSystems, modelos médios EMT, p.15).
## Parâmetros [LIDO]
Tabela 5 (p.21): 900 MVA, 640 kV dc, 300 kV ac; m_max=1,31; filtro 0,005/0,15 pu; Cf=0,0660; trafo 0,005/0,15; Kc 0,73/1,19; Kv 0,52/1,16; rV=0,09, T_VR=0,0167 s; H=4,5/4,5/4,175/6,175 s; D=20 pu; CSA imax=1,25; VI-CL i_VI=1,0, kprVI=0,098, σ=5; FVB-L e FVB-WACS ganhos. Carga: barra 7 917 MW/100 MVAr; barra 9 1817 MW/100 MVAr. Dados da rede: "[19] Kundur 1994" (não reproduzidos no artigo).
## Resultados [LIDO]
EAC (Tab. 1, p.15): δcl crit = 120,32° (sem CL), 39,13° (CSA), 105,83° (HCL), 123,24°/41,65°/109,61° com FVB. CCTs (Tab. 3–4, p.20): ex. CSA falta I 130 ms base, 250 ms FVB-L, 270 ms FVB-WACS; HCL 140/280/290 ms.
## Limitações literais/observadas
Teoria apenas EAC de 1 GFM (controladores desprezados); multi-máquina só por simulação, sem garantia formal; CCTs por simulação; "In the EAC analysis ... controllers are neglected" (p.14).
## Código/dados
VSC_Lib (ref. [23]: https://github.com/l2ep-epmlab/). Verificado: repositório `l2ep-epmlab/VSC_Lib`, licença MIT; ver `notas/codigo_aberto.md`. Os arquivos do caso Kundur do artigo não foram encontrados no repositório (ver lá).
