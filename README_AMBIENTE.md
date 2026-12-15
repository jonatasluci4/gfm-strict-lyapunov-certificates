# Ambiente de Experimentação (T3)

## 1. Ferramentas locais verificadas
Verificação executada em 2026-12-12 no workspace (`Windows`, PowerShell 5.1):
- **Python:** `3.11.9` (instalado; ambiente virtual isolado criado em `env/venv`).
- **Git:** `2.49.0.windows.1`.
- **Julia:** **não instalado** (`julia` não reconhecido no PATH). Consequência: `SumOfSquares.jl` e `PowerDynamics.jl` não estão disponíveis localmente nesta máquina; a fase de SOS em Python pode usar `cvxpy` + `Clarabel`/`SCS` (testado em `tests/test_baselines.py::test_sos_toy`).
- **MATLAB / Simulink:** **não localizado** no PATH (`where.exe matlab` sem resultado; assumido ausente).
- **Compiladores C/C++ (`gcc`, `clang`, `cl`):** **não localizados** no PATH (pacotes científicos instalados via wheels pré-compiladas).

## 2. Pacotes Python fixados (`env/venv`)
Versões exatas congeladas em `requirements.txt` (via `pip freeze`):
- `numpy==2.4.6`
- `scipy==1.17.1`
- `matplotlib==3.11.2`
- `cvxpy==1.9.4`
- `clarabel==0.11.1` (solver cônico/SDP principal)
- `scs==3.3.2` (solver SDP alternativo)
- `sympy==1.14.0`
- `pandas==3.1.2`
- `pytest==9.2.0`

*(Opcional não instalado nesta fase: `torch`/`jax` para Lyapunov neural — serão adicionados apenas após confirmação para a fase de solução, se escolhida essa linha.)*

## 3. Comandos de reprodução do zero (Windows PowerShell)
```powershell
# 1. Criar ambiente virtual isolado
python -m venv env\venv

# 2. Instalar dependências com versões fixadas
.\env\venv\Scripts\python.exe -m pip install --upgrade pip
.\env\venv\Scripts\python.exe -m pip install -r requirements.txt

# 3. Rodar testes de sanidade (ODE, SDP, SOS de brinquedo) e validação dos baselines
.\env\venv\Scripts\python.exe -m pytest tests -v

# 4. Reproduzir baselines e figuras
.\env\venv\Scripts\python.exe src\run_baseline1.py
.\env\venv\Scripts\python.exe src\run_baseline2.py
```

## 4. Testes de sanidade verificados (`tests/test_baselines.py`)
- `test_ode_sanity`: integração de $\dot{y} = -y$ via `scipy.integrate.solve_ivp` ($|\hat{y}(5) - e^{-5}| < 10^{-8}$).
- `test_sdp_sanity`: $\min \mathrm{tr}(X)$ sujeito a $X \succeq 0$, $X_{01}=1$ via `cvxpy` + `Clarabel` (valor ótimo $2{,}0 \pm 10^{-5}$).
- `test_sos_toy`: certificação SOS de $p(x) = x^4 - 2x^2 + 1 = (x^2-1)^2$ via matriz de Gram $Q \succeq 0$ em `cvxpy` + `Clarabel`.
