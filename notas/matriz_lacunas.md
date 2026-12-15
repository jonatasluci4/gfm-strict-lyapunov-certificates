# Matriz de lacunas (T2)
Legenda: ✔ coberto [LIDO]; ✘ não coberto; ~ parcial. Fonte entre parênteses.

| Critério | 2609.36978 Zhou&Gu | 2403.05236 Arjomandi | 2405.06103 Ávila-Martínez | 2106.13555 Kkuni&Yang | 2511.15286 Kim |
|---|---|---|---|---|---|
| Nº de GFMs | Formulação N geral; **exemplo N=2** (série) | 1 (fazenda agregada) vs Thévenin | 1 (EAC); **4** só em simulação (Kundur) | 1 vs barramento infinito; IEEE-9 só PHIL (1 GFC) | 1 |
| Dinâmica de tensão | ✘ (E_k constante; V algébrica) | ✘ (RPC fixo em Vref; PI de tensão só no modelo Simulink) | ~ (simulação completa; EAC com v_f constante) | ✘ ("voltage control ... not accounted") | ✘ |
| Laços internos na teoria | ✘ (EMT só valida) | ~ (PI saturado ±umax usado em R(β)) | ✘ na EAC; ✔ em simulação | ✘ | ~ (R_eq equivalente) |
| Ordem completa | ✘ (2ª ordem por GFM) | ✘ (2ª ordem + modo) | ✔ só simulação | ✘ | ✘ (2ª ordem) |
| Rede | indutiva sem perdas (Kron) | R+jX, X/R variável | rede de transmissão completa (simulação) | indutiva | R+jX |
| Tipo de falta | salto de fase; trifásica | trifásica (afundamento 0,95) | trifásica (Kundur) | RoCoF, salto, afundamento 0,5 pu | assimétricas SLG/DLG/LL |
| Limitador | circular reativo; inserção de impedância (porta f_k geral, φ=π/2) | CACRS (ângulo constante β) | CSA, VI-CL, HCL | circular (+ potência virtual) | elíptico |
| Garantia formal | ✔ Lyapunov/energia (ROA conservadora), só modelo reduzido | ✘ (analítico por conjuntos S,R, ROA numérica) | ✘ (EAC; CCT por simulação) | ✘ | ✘ |
| ROA "verdadeira" por simulação | ✔ via variedades estáveis (2D, N=2) | ✔ numérica (Fig. 9, 11, 17) | ✘ | ✘ | ✘ (só CCT) |
| Métrica de conservadorismo | qualitativa (Fig. 4); % de acordo com EMT no limiar de salto | ✘ | ✘ | ✘ | ✘ |
| Código | ✘ ("to be released") | ✘ | ✔ VSC_Lib (MIT; sem Kundur) | ✘ | ✘ |

## Fronteira do estado da arte (síntese)
1. **Certificado de rede com saturação sem trocar de função de energia** existe (2609.36978), mas: (a) só modelo reduzido de ângulo com |E_k| fixo e porta indutiva φ=π/2 (circular **reativo**; o circular com φ=0, de Fan&Wang, é excluído por construção, p.2); (b) só N=2 verificado; (c) sem tensão/laços internos; (d) estimativa de ROA sub-nível, com conservadorismo apenas ilustrado (Fig. 4).
2. Dinâmica de saturação mais rica (ângulo da corrente β, conjuntos de retorno R(β), satSEP) está **só** para 1 GFM (2403.05236) e **não** se encaixa na hipótese φ=π/2 do certificado central: o satSEP (ponto saturado estável) não aparece no modelo central com limitador reativo.
3. Multi-GFM com tensão e laços internos só por simulação (2405.06103), sem garantia.
4. Assimétricas (2511.15286): só P–δ de 1 GFM, sem rede.
Lacuna-alvo do projeto: N≥3 + tensão/laços + todas as combinações de saturação + métrica de conservadorismo — nenhum dos cinco cobre ≥2 desses itens simultaneamente.
