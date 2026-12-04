# Prj2CDig — Grupo 4: controle no espaço de estados com canal integral, anti-windup e observador de perturbações senoidais

ENE0167 Controle Digital, Prof. Adolfo Bauchspiess.
Geraldo Teixeira do Nascimento Filho (202024740).

- **Relatório:** [`relatorio/rPrj2CDig_G4.pdf`](relatorio/rPrj2CDig_G4.pdf)
- **Vídeo de apresentação:** <https://drive.google.com/drive/folders/1wKQ21_-rRW2Orebmv5vCblgGK4YHsTIL>

Processo térmico (LM35 aquecido por três resistores de 150 Ω, perturbado por um ventilador) controlado por uma ESP32-S3. O modelo P2DZ é o identificado no Prj1CDig. O controlador e o observador seguem o `Prj2CDig_m.m` e o `Prj2CDig.slx` do roteiro e foram passados para C com as mesmas equações (diferença de até 4,1·10⁻⁷ para o Simulink).

## Conteúdo

| Arquivo ou pasta | O que tem |
| --- | --- |
| `prj2_g4.m` | Projeto, por seções (baseado no `Prj2CDig_m.m`): modelo discreto, controlador aumentado pelo canal I (alocação de polos e Nb), observador aumentado com o gerador de senoide em ω0, robustez, simulações no `Prj2CDig.slx` e, na seção 7, a geração do `prj2_g4_firmware/prj2_ganhos.h` |
| `prj2_g4_sim.m`, `prj2_g4_robustez.m`, `prj2_g4_equilibrio.m` | Funções usadas pelo `prj2_g4.m`: simulação do `.slx` com as métricas do roteiro, malha com a planta contínua e estados de regime permanente para a partida sem solavanco |
| `prj2_g4_firmware/` | Firmware da ESP32-S3: `prj2_g4_firmware.ino` (medição, PWM, comandos, perfil do ensaio de 1 h), `prj2_controle.h` (lei de controle e observador em C, bloco a bloco do `.slx`) e `prj2_ganhos.h` (gerado pelo `prj2_g4.m`) |
| `teste_controle/` | Validação do `prj2_controle.h` contra o Simulink, amostra a amostra (`prj2_exporta_amostras.m` grava as amostras; `prj2_teste_controle.c` compara) |
| `prj2_logger.py` | Registro dos ensaios: grava o CSV, mostra o gráfico em tempo real com tr, Mp, ts e ISE e envia os comandos à placa. Também reproduz um CSV gravado (`--replay`) |
| `prj2_metricas.py` | tr (10–90 %), Mp, ts (2 %) do degrau de 2800 s, ISE (2100–3000 s) e erro com o triângulo |
| `prj2_lib.py`, `prj2_analise.py` | Simulação do controlador em Python (igual ao C) e análise dos ensaios: `degraus`, `curva` (curva estática do ventilador), `cooler` e `ensaio` |
| `estudo_ts/` | Estudo em simulação do compromisso do tempo de acomodação (passo 9) |
| `ensaios/` | CSV dos ensaios na planta, com os eventos |
| `resultados/` | Figuras e métricas geradas pelo `prj2_analise.py` |
| `figuras/` | Simulações, identificação do Prj1CDig, resultados do Prj1CDig e fotos da planta |
| `relatorio/` | Relatório `rPrj2CDig_G4.pdf` |

## Ensaios (pasta `ensaios/`)

| Arquivo | Ensaio |
| --- | --- |
| `bancada_2026-11-20_07-28-52` | Degraus de referência sem perturbação, primeiro ensaio de 1 h (triângulo no PWM do ventilador) e curva estática do ventilador |
| `ensaio_tri1_2026-11-20_12-31-15` | Primeiro ensaio de 1 h com o triângulo na perturbação (`TRI 1`); no relatório, parágrafo "Repetibilidade" e Tabela 3 |
| `teste_apresentacao_2026-11-23_19-10-13` | Ensaio de 1 h com `TRI 1`, mesmo procedimento, partindo da planta fria; é o ensaio detalhado no relatório (Figs. 6 a 8) |
| `apresentacao_2026-11-26_08-21-51` | Ensaio de 1 h descartado: não partiu do regime (sala a 24 °C, só 3,4 min em `R 40` antes do `E`) |

Colunas dos CSV: `t_s` (relógio da placa), `modo` (0 manual, 3 controle, 4 ensaio), `te` (tempo do ensaio), `r`, `Tp`, `Tp_f`, `Ta`, `u`, `ucmd` (= uc − We, o pedido sem limite; nos CSV gravados até 23/11 a coluna se chama `uc`), `w` (ventilador), `xi` (integral do erro), `we` (perturbação estimada), `ee` (erro de estimação), `aw`, `obs` e `n` (conversões do ADS1115 na amostra).

## Como reproduzir

- **MATLAB (R2025b):** com os arquivos do roteiro (`Prj2CDig.slx`, `Prj2CDig_EEPI.slx`, `Prj2CDig_Obs.slx`, `show_fft_W.m`) no caminho do MATLAB, rode o `prj2_g4.m` seção por seção (Ctrl+Enter). Os modelos do roteiro só são alterados na memória e não são salvos.
- **Firmware:** abra `prj2_g4_firmware/prj2_g4_firmware.ino` na Arduino IDE (core ESP32 3.x, placa "ESP32S3 Dev Module", biblioteca Adafruit ADS1X15). Os comandos estão no cabeçalho do arquivo.
- **Python:** `pip install pyserial matplotlib numpy scipy pandas`.
  - Ensaio na planta: `cd ensaios` e `python ../prj2_logger.py COM3 --nome ensaio`. Em seguida, `U 700` (≈ 10 s), `U 182` (≈ 7 min; u de regime para 40 °C, (40 − Ta,ef)/Kp), `AW 1`, `OBS 1`, `TRI 1`, `R 40` (5 min, para o integrador e o observador chegarem ao regime) e `E 45 -5 800 1023 -1003`; no fim, `S` e `sair`.
  - Para comparar com um ensaio anterior ao vivo, acrescente `--referencia <ensaio>.csv` (Tp e u dele aparecem em cinza).
  - Reprodução de um ensaio gravado: `python prj2_logger.py --replay ensaios/teste_apresentacao_2026-11-23_19-10-13.csv --velocidade 20`.
  - Análise: `python prj2_analise.py ensaio ensaios/<arquivo>.csv --Wc -11.1`.
- **Teste do C contra o Simulink:** `gcc -O2 -I../prj2_g4_firmware -o teste prj2_teste_controle.c -lm` e `./teste amostras_aw1_obs1.txt`, dentro de `teste_controle/`.
