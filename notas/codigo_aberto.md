# Código aberto e dados (T1)
Verificação feita em 2026-12-12 via API pública do GitHub (`curl`, acesso normal) e busca web. Busca em repositórios: `grid forming current limiting transient stability` → 0 resultados úteis (API de busca retornou lista vazia).

| Item | Resultado |
|---|---|
| VSC_Lib (L2EP Lille; usado em 2405.06103) | **Encontrado**: https://github.com/l2ep-epmlab/VSC_Lib — licença **MIT** (campo `license.spdx_id`=MIT), último push 2025-10-08. Pastas R2016a…R2021a; Matlab+Simulink+SimPowerSystems. Exemplos relevantes: `R2021a/Examples/2-Level/Grids/5bus`, `29bus`, `16bus_system`, `PSCC/*`. **Não há** arquivo com nome Kundur / "two-area" (busca no `git/trees?recursive=1`, 1258 arquivos) ⇒ o caso Kundur 100 % GFM do artigo 2405.06103 não está no repositório (pelo menos sob esse nome). |
| 2609.36978 (Zhou & Gu): modelo EMT Simulink | **Não encontrado**. O artigo diz que "will be made publicly available [17]" e a ref. [17] é "to be released" (p.6 e p.10). Nenhum repositório localizado. |
| 2403.05236 (Arjomandi-Nezhad) | Simulink/MATLAB mencionado; **não encontrado** link no texto lido. |
| 2106.13555 (Kkuni & Yang) | **Não encontrado** (PHIL em RTDS; sem link). |
| 2511.15286 (Kim et al.) | **Não encontrado**. |
| MATLAB/Simulink local | `where.exe matlab` → não encontrado no PATH (licença/instalação **não confirmada**; assumo ausente). |
| Julia local | não instalado (`julia` não reconhecido). |
Páginas pessoais dos autores não foram vasculhadas além da busca no GitHub (lacuna registrada no relatório).
