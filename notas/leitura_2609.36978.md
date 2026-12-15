# Leitura: arXiv:2609.36978 — Zhou & Gu (v1, 29 Sep 2026), 10 páginas
"An Energy-Based Framework for Transient Stability of Grid-Forming Converter Networks With Current Limiting". Lido por inteiro (texto extraído de `fontes/2609.36978.pdf`; as equações do PDF foram conferidas contra a extração; páginas citadas = páginas do PDF). Marcações: [LIDO] = no artigo; [DERIVADO] = deduzido por mim a partir do que foi lido; [ASSUMIDO] = minha escolha.

## 1. Modelo completo [LIDO]
- Rede indutiva conexa, Kron-reduzida para um GFM por barramento, linhas indutivas X_ij>0 (§II-A, p.2). Zero injeção nos demais barramentos.
- Tensão interna Ē_k = E_k e^{jθ_k}, **E_k constante** (>0); θ_k gerado pelo controlador de potência ativa (p.2).
- Porta do GFM (eq. 1, p.2): Ī_k = e^{−jφ_k} f_k(ΔV_k) ΔV̄_k/ΔV_k, ΔV̄_k = Ē_k − V̄_k; f_k contínua, não decrescente, f_k(0)=0. Adota-se φ_k = π/2 (indutivo): Ī_k = ΔV̄_k/(jX_eq,k), X_eq,k = ΔV_k/f_k(ΔV_k) (eq. 2).
- Limitador circular reativo (eq. 3): f_k(ΔV)=min{ΔV/X_0,k , I_max,k}. Inserção de impedância: X_eq,k(I)=X_0,k + k_ins·max{I−I_th,0} (p.3 e §IV, p.6).
- Dinâmica (eq. 11, p.4): θ̇ = ω, M ω̇ = P_0 − P_e(θ) − D ω; M=diag(M_k), D=diag(D_k). Em §IV: M_i = 2H/ω_0, D_i = D_p/ω_0 (p.6). Sem dinâmica de tensão, sem laços internos (EMT só na validação), sem dinâmica da rede ("modelling the network and GFM ports through algebraic phasor relations", p.2).
- P_0 = P⋆ − D1·(1ᵀP⋆)/(1ᵀD1) (eq. 12), 1ᵀP_0=0.
## 2. Premissas [LIDO]
Rede indutiva sem perdas (1ᵀP_e=0, p.4); porta puramente indutiva φ=π/2 antes/durante/após limitação; E_k constante; zero injeção nos barramentos não-GFM; f_k não decrescente; jacobiana de tensões nos terminais não singular ou (se singular) solução não-única mas potência/potencial únicos (p.3: "it can be shown", sem prova no texto). Se todos os GFM estão limitados e há grau de liberdade de tensão não regulado, "an additional voltage-regulation mechanism is required" (p.3). Para N=2 em CoI: amortecimento/inércia iguais, γ=D_1/M_1=D_2/M_2 (p.5).
## 3. Construção da energia e teorema [LIDO]
- Potencial de porta U_k(ΔV)=∫_0^ΔV f_k(s)ds (eq. 4); de linha U_ij=ΔV_ij²/(2X_ij) (eq. 5); U_net(θ,V̄)=ΣU_k(|Ē_k−V̄_k|)+Σ|V̄_i−V̄_j|²/(2X_ij) (eq. 6); U_eff(θ)=U_net(θ,V̄(θ)) (eq. 7).
- ∂U_net/∂V̄_k=0 por KCL (eq. 9) ⇒ ∂U_eff/∂θ_k = Re{Ē_k Ī_k*} = P_e,k (eq. 10) (gradiente = potências).
- E = ½ωᵀMω + U_tot(θ); U_tot = U_eff(θ) − U_eff(θ0) − P_0ᵀ(θ−θ0) (eq. 13); Ė = −ωᵀDω ≤ 0 (eq. 14).
- E_cr = min_{θu∈U_b} U_tot(θu) (eq. 15); ROA estimada = componente conexa de {E<E_cr} contendo o SEP (eq. 16). Condições: componente limitada em ângulos relativos, sem outro equilíbrio, amortecimento positivo, LaSalle (p.4).
- N=2 (§III-A/B): I=F(ΔE) com f_1(ΔV_1)=f_2(ΔV_2)=I, ΔV_1+X_12 I+ΔV_2=ΔE (eq. 21); ΔE(δ)=√(E_1²+E_2²−2E_1E_2cosδ) (23); P_e(δ)=E_1E_2 sinδ/ΔE · F(ΔE) (24); sem limite F=ΔE/X_Σ, X_Σ=X_0,1+X_12+X_0,2 (25); circular: F=min{ΔE/X_Σ, I_max,1, I_max,2} (32). E_δ=½M_δω_δ²+U_tot(δ), M_δ=M_1M_2/(M_1+M_2), D_δ=γM_δ (27–29); E_cr=∫_{δ0}^{δu}[P_e−P_0]dδ (30); ROA: Eδ<E_cr (31). Inserção: ΔE = I[X_Σ+2k_ins max{I−I_th,0}] (33).
## 4. Exemplo numérico — parâmetros completos [LIDO, Tabela I p.7]
E_1=E_2=1 pu; ω_0=2π·50 rad/s; X_0,1=X_0,2=0,1618 pu (EMT: 0,0618 físico + 0,1 virtual, p.6); X_12=0,4 pu; H=1 s; D_p=10 (unidade não declarada); P_0=0,8 pu; I_max,1=I_max,2=1,2 pu; I_th=1,0 pu; k_ins=2,35767. M_i=2H/ω_0, D_i=D_p/ω_0. Casos EMT: A1–A3 saltos de ângulo ±Δδ/2 com Δδ=40°,55°,70°; B1,B2 falta trifásica no barramento do lado da linha do GFM1 com comando de abertura após 20 e 40 ms (Tabela II: Tcl real 26,5/46,8 ms circular; 26,2/46,4 ms inserção).
## 5. Resultados numéricos citados (alvos de reprodução em T5) [LIDO]
E_cr = 0,16094 (circular) e 0,07583 (inserção) (p.7); B2 circular: E_δ/E_cr=1,203 (p.7); salto crítico por energia 60,98° (circular) e 52,53° (inserção), intervalo EMT [60,47; 60,55] e [52,73; 52,81] (Tabela II, p.9); estado de limpeza: circular 20 ms δ_cl=40,23°, ω_δ,cl=5,71 rad/s; 40 ms δ_cl=50,07°, ω=9,99; inserção 20 ms 40,10°/5,29; 40 ms 49,77°/9,49 (p.9). Caso 1,4/1,4: E≈0,927 E_cr (p.9). Resíduo do balanço de energia ≤3,50 % (circular) e 2,04 % (inserção) (p.8). Acordo energia×EMT ≤0,85 % e ≤0,55 % (p.9).
## 6. O que o artigo diz que NÃO cobre / limitações literais [LIDO]
- Garantia só no modelo reduzido de ângulo: "The guarantee of convergence to the target SEP applies to the reduced angle model under the conditions in Section II-C; the EMT simulations provide numerical support" (p.7).
- Estimativa é conservadora e suficiente, não necessária ("exclusion from it does not establish instability", p.5); não credita energia dissipada ao longo da trajetória.
- Closed-form de U_eff sob limitação "generally unavailable" (p.3).
- Com todos os GFM saturados (circular), tensões terminais podem derivar: precisa de regulação adicional (p.3, 5).
- Validação numérica apenas N=2 (sistema em série); "formulated for networks with an arbitrary number of GFMs" mas só "provides a theoretical foundation for scaling ... to large-scale GFM networks" (p.9, Conclusão) — i.e. N≥3 não demonstrado.
- Código: EMT Simulink "will be made publicly available [17]" / "to be released" (p.6, ref. [17]); ver `notas/codigo_aberto.md`.
## 7. Observações minhas
- [DERIVADO] δ0 = asin(P_0 X_Σ) = 35,40° (X_Σ=0,7236); salto de 55° dá δ=90,40° — coincide com o texto (p.7), o que confirma X_Σ e P_0.
- [DERIVADO] Na legenda da Fig. 3 "Both limiters reach I=1.2 at ΔE=2": só vale para inserção (1,2·(0,7236+2·2,35767·0,2)=2,000); o circular satura em ΔE=1,2·0,7236=0,868.
- [DERIVADO] E_cr "circular" e o salto crítico 60,98° são o mesmo número do UEP: δu=2·acos(P_0/I_max)=96,38° ⇒ δu−δ0=60,98°. Ou seja, o limiar de energia para salto (ω=0) coincide com o limiar exato do modelo reduzido; EMT perde sincronismo em 60,55° < 60,98° (≈0,7 % no sentido não conservador), logo "certificado" vale só no modelo reduzido.
- Unidades de D_p=10 e de ω_δ (rad/s) são ambíguas; ver T5 para a escolha.
