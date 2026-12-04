# Prj1CDig — Grupo 4: Controle PI Anti-Windup Discreto de Processo Térmico

ENE0167 Controle Digital, Prof. Adolfo Bauchspiess.
Geraldo Teixeira do Nascimento Filho (202024740).

- **Relatório:** [`1_relatorio/Relatorio_Prj1CDig_G4.pdf`](1_relatorio/Relatorio_Prj1CDig_G4.pdf)
- **Vídeo de apresentação:** <https://drive.google.com/drive/folders/1mlrJ3WY9TZ99xGizxJLSbfMgeU8wKW8y>

## Conteúdo

| Pasta | O que tem |
| --- | --- |
| `1_relatorio/` | `Relatorio_Prj1CDig_G4.pdf` (7 páginas) |
| `2_codigos/firmware_ESP32/` | `prj1_g4_firmware.ino`: medição pelo ADS1115, PWM, relé, PRBS embarcado, PI discreto com anti-windup e o ensaio completo `E` |
| `2_codigos/matlab_simulink/` | `prj1_g4.m` (roteiro por seções, baseado no `Prj1CDig_m.m`: identificação, LGR, sisotool, Simulink e ensaio real), `Prj1CDig_d.slx` (Simulink do PI discreto) e os dois CSV que o script lê |
| `2_codigos/python/` | `prj1_logger.py` (gravação e gráfico em tempo real, envio de comandos), `prj1_analise.py` e `prj1_lib.py` (identificação, projeto do PI, análise dos ensaios e do cooler) |
| `3_dados_dos_ensaios/` | Os CSV dos ensaios usados no relatório, com os eventos, o modelo identificado e os ganhos do PI (`.json`, lidos pelo `prj1_analise.py`) |

## Ensaios (pasta `3_dados_dos_ensaios`)

| Arquivo | Ensaio |
| --- | --- |
| `base_2026-10-25_21-49-47` | Linha de base dos sensores (ruído e offset) |
| `e5_2026-10-26_12-43-22` | Relé (u0 = 531), cooler em malha aberta e degraus do pré-modelo |
| `prbs_g4_2026-10-26_16-12-27` | PRBS de 6 h (`P 531 119 80 9 21600`), usado na identificação |
| `medida_pi_g4_2026-10-27_19-30-39` | PI em 60 °C, degrau `R 65` e ajuste do cooler |
| `ensaio_awu_g4_2026-10-27_21-15-35` | Os dois ensaios de 1 h (`E 60 -5 800 1023 -1003`), com e sem anti-windup |
| `cooler_g4_2026-10-28_13-28-52` | Perturbação do cooler medida em malha fechada em 60 °C |

Colunas dos CSV: `t_s`, `modo` (0 manual, 1 relé, 2 PRBS, 3 PI, 4 ensaio), `te`, `r`, `Tp`, `Tp_f`, `Ta`, `u`, `uc` (antes da saturação), `w` (cooler), `I` (integrador), `aw`, `n` (conversões do ADS1115 na amostra).

## Como reproduzir

- **MATLAB (R2025b):** com os arquivos do roteiro (`Prj1CDig.slx`, `prbs.m`) no caminho do MATLAB, abra o `prj1_g4.m` na pasta `matlab_simulink` e rode seção por seção (Ctrl+Enter). As seções 0 a 4 fazem a identificação; a 5 e a 7 abrem o sisotool do PI contínuo e do discreto; a 6 e a 8 simulam com e sem anti-windup; a 9 plota os ensaios reais e calcula o ISE. O `Prj1CDig.slx` do roteiro só é alterado na memória e não é salvo.
- **Firmware:** abrir `2_codigos/firmware_ESP32/prj1_g4_firmware/prj1_g4_firmware.ino` na Arduino IDE (core ESP32 3.x, placa "ESP32S3 Dev Module", biblioteca Adafruit ADS1X15). Os comandos estão no cabeçalho do arquivo.
- **Python:** `pip install pyserial matplotlib numpy scipy pandas`. Os comandos estão no cabeçalho do `prj1_analise.py`. Por exemplo, a análise dos ensaios de 1 h, a partir desta pasta: `python 2_codigos/python/prj1_analise.py mf 3_dados_dos_ensaios/ensaio_awu_g4_2026-10-27_21-15-35.csv --modelo 3_dados_dos_ensaios/modelo_matlab_prbs_g4_2026-10-26_16-12-27.json --ganhos 3_dados_dos_ensaios/pi_modelo_matlab_prbs_g4_2026-10-26_16-12-27.json`.
