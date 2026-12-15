# Esboço: Caso Kundur 2 Áreas com 100% GFMs (VSC_Lib / arXiv:2405.06103) — T6

Marcações: `[LIDO]` = retirado de `fontes/2405.06103.pdf` ou do repositório GitHub `l2ep-epmlab/VSC_Lib`; `[DERIVADO]` = consequência direta; `[ASSUMIDO]` = estimativa/escolha de engenharia.

## 1. Descrição do sistema [LIDO — 2405.06103, §IV e Tabela 5]
- **Topologia:** sistema clássico de duas áreas de Kundur (1994), 11 barras, 4 geradores síncronos substituídos por 4 conversores GFM-VSC de 900 MVA cada (100% IBR, 50 Hz, 300 kV AC / 640 kV DC).
- **Cargas:** barra 7 com 917 MW / 100 MVAr; barra 9 com 1817 MW / 100 MVAr.
- **Controladores GFM-VSC:**
  - Malha externa VSM: $2H \dot{\Delta\omega} = p_0 - p - D \Delta\omega$, com $H = [4{,}5,\; 4{,}5,\; 4{,}175,\; 6{,}175]\text{ s}$ e $D = 20\text{ pu}$.
  - Malha em cascata tensão/corrente em referencial $dq$ ($K_v = 0{,}52 / 1{,}16$, $K_c = 0{,}73 / 1{,}19$), filtro LC ($R_f=0{,}005$, $X_f=0{,}15$, $C_f=0{,}0660\text{ pu}$), transformador ($0{,}005 + j0{,}15\text{ pu}$) e resistência virtual transitória ($r_V = 0{,}09$, $T_{VR}=0{,}0167\text{ s}$).
  - Limitadores testados: CSA ($i_{\max}=1{,}25\text{ pu}$), VI-CL ($i_{VI}=1{,}0$, $k_{prVI}=0{,}098$, $\sigma=5$) e híbrido HCL, combinados ou não com Fast Voltage Boosters (FVB-L e FVB-WACS).
- **Métricas publicadas (Tabela 3–4, p. 20):** CCTs para faltas trifásicas (ex.: falta I com CSA = 130 ms base, 250 ms com FVB-L, 270 ms com FVB-WACS; HCL = 140 / 280 / 290 ms).

## 2. Disponibilidade de código e licença local [LIDO]
- **VSC_Lib:** repositório público em `https://github.com/l2ep-epmlab/VSC_Lib` (licença MIT). Contém blocos EMT médios para **MATLAB/Simulink/SimPowerSystems** (R2016a–R2021a) e exemplos de redes (`5bus`, `16bus_system`, `29bus`, `PSCC/*`).
- **Caso Kundur ausente no repositório:** busca recursiva na árvore de 1258 arquivos do repositório não encontrou arquivos nomeados Kundur ou `two-area`.
- **Dados de rede incompletos no artigo:** os parâmetros das linhas/barras de Kundur não são listados em `2405.06103`; o texto remete à referência [19] (Kundur, *Power System Stability and Control*, 1994).
- **MATLAB/Simulink local:** não encontrado no PATH (`where.exe matlab` sem saída); assumido indisponível localmente.

## 3. Viabilidade de reprodução em Python [DERIVADO / ASSUMIDO]
| Nível de fidelidade | Viável em Python puro? | Requisitos / custo | O que entrega |
|---|---|---|---|
| **Nível 1 — Modelo reduzido Kron ($N=4$, só ângulo + porta $f_k$)** | **Sim (imediato)** | Usa `src/network.py` com matriz de susceptância de Kundur (obtida da literatura padrão Kundur 1994). | Teste direto de escalabilidade $N=4$ do certificado energético (2609.36978) sem laços internos. |
| **Nível 2 — Modelo fasorial dinâmico de ordem completa ($dq$ + filtro + PI tensão/corrente + limitadores)** | **Sim (médio esforço)** | ~12–16 estados por GFM ($\sim 60$ EDOs rígidas/DAEs) integráveis com `scipy.integrate.solve_ivp(method="Radau"/"BDF")`. Requer conferir parâmetros exatos de Kundur 1994 e diagrama de controle completo de `2405.06103`. | Validação de certificados de ordem completa (tensão + laços internos) para $N=4$ sem depender de Simulink. |
| **Nível 3 — EMT chaveado / idêntico ao VSC_Lib** | **Não recomendável reescrever do zero em Python** | Exigiria MATLAB + Simulink + Simscape Electrical (licença ausente) ou migração para ferramenta EMT aberta (ex.: OpenModelica/Dynawo). | Reprodução bit-a-bit das ondas EMT da Tabela 3–4. |

**Recomendação [ASSUMIDO]:** para a fase de solução, usar o **Nível 2 em Python** (equações médias em $dq$ com dinâmica de tensão, laços internos e rede algébrica/dinâmica) como benchmark $N=4$ de ordem completa — dispensando licença MATLAB/Simulink — após validar primeiro os casos $N=2$ e $N=3$ sintéticos (`make_network`).
