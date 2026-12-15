# Luminol + ONOOH/ONOO⁻: triagem de rotas e barreiras em água (COSMO). Plano de implementação

> **Para agentes:** SUB-SKILL OBRIGATÓRIA: superpowers:subagent-driven-development (recomendada) ou superpowers:executing-plans, tarefa a tarefa. Passos com checkbox (`- [ ]`). Skill do código: `turbomole-pipeline`. As regras duras dela e do `~/.claude/CLAUDE.md` valem em todas as tarefas.

**Goal:** dizer ao colaborador quais rotas da etapa inicial luminol + ONOOH/ONOO⁻ são viáveis em água e, só para as rotas que o gate aprovar, dar ΔG‡ e ΔG‡_eff(pH) por combinação de protonação.

**Architecture:** a Fase 0 (T0–T3) testa as ferramentas na harpia, otimiza as espécies isoladas, roda o benchmark de funcional (gate 1) e calcula o ΔG de reação em COSMO-GCM para as rotas (a)–(d), terminando no gate 2 (usuário + colaborador). A Fase 1 (T4–T7) só roda nas rotas aprovadas: guess de TS, `jobex -trans`, Hessiana com 1 imaginária, conexão, teste com 1–2 águas explícitas, termodinâmica (freeh 1.0, qRRHO, 1 M, 55,34 M para H2O) e ΔG‡_eff(pH). T8 é o relatório.

**Tech Stack:** TURBOMOLE 8.0.1 na harpia (`module load modmat/turbomole/8.0.1` → `/home/hpc/software/turbomole/8.0.1`); xtb 6.7.1 do próprio TM (`$TURBODIR/bin/em64t-unknown-linux-gnu/xtb`, `--alpb water`, `dock`/aISS); SLURM (nó único de 128 CPU e 118 GB); Python 3 + pexpect + pytest (repo git `~/work_turbomole/scripts`).

**Spec (inline, não há arquivo separado):**
- Pedido do colaborador (literal): "Roberto, como uma primeira abordagem exploratória, você acha viável rodar um cálculo (por exemplo, via DFT) com solvatação implícita em água para mapear a etapa inicial da reação entre o luminol e o ácido peroxinitroso (ONOOH) / peroxinitrito (ONOO-)? A ideia é avaliar a barreira energética dessa interação em diferentes condições de protonação."
- Decisões do Roberto:
  - A Fase 0 é uma TRIAGEM DE ROTAS: ΔG de reação em COSMO (água) e busca de TS só nas rotas termodinamicamente viáveis.
  - Rotas:
    - (a) ataque direto, transferência de O ou oxidação direta de LH2/LH⁻ por ONOOH/ONOO⁻;
    - (b) homólise O–O do ONOOH → •OH + •NO2; a via CO2 (ONOO⁻ + CO2 → ONOOCO2⁻ → CO3•⁻ + •NO2) é opcional e fica como ponto em aberto;
    - (c) HAT/PCET do N–H de LH⁻ para •OH, •NO2 ou CO3•⁻;
    - (d) transferência de 1 e⁻ por Marcus (ΔG°, λ), sem TS.
  - Gate do usuário com o colaborador antes de qualquer núcleo-h gasto em TS.
  - Solvatação: COSMO puro como base, mais um cluster-contínuo com 1–2 águas explícitas nos TS de transferência de próton (teste de sensibilidade).
  - Cluster: harpia (regras de memória e QoS em gotchas.md l.162–201). Não é a coaraci, então a regra de nó inteiro não se aplica. E-mail e watchdog em todo job continuam obrigatórios.

---

## Consulta ao manual

Manual: `~/skills/turbomole-pipeline/references/Turbomole_Manual_8-0.md` (abaixo, `M:Lnnnn`). Ferramentas conferidas na harpia em 2026-12-14 com `ls $TURBODIR/scripts` e `bin/`: `DRC`, `scanprep`, `woelfling-job`, `woelfling`, `NumForce`, `jobex`, `freeh`, `statpt`, `aoforce`, `pnoccsd`, `ccsdf12` e `xtb` 6.7.1 (com `dock`) estão instalados. **CREST não está instalado.**

**Caminhos possíveis e rota escolhida**

| Etapa | Alternativas (manual) | Escolha e motivo |
|---|---|---|
| Solvente | `$cosmo` padrão Klamt (pontos) ou GCM `gauss` (M:L469, M:L9190, M:L12649) | **GCM explícito**: bloco `$cosmo` / `   solvent=water` / `   gauss` escrito no `control` por texto, sem `cosmoprep` (bugs em thermo-pka.md l.19–22). Gradientes e Hessianas ficam consistentes e há menos imaginárias espúrias (M:L9190). COSMO cobre `ridft`/`rdgrad`/`aoforce`/`escf` (M:L12603) e `NumForce` (M:L12717). |
| ε | `solvent=water` dá ε=80,10 e refind=1,3334 (M:L12629, conferido em `parameter/cosmosolvents`); thermo-pka.md usa 78,4 | **`solvent=water` (80,10) em todo o estudo** (o efeito em (ε−1)/(ε+½) fica abaixo de 0,01 kcal/mol). Só se muda com aprovação. |
| Busca de TS | `jobex -trans` com TRIM eigenvector-following, `$statpt itrvec>0` (M:L3010, M:L3043); a Hessiana pode vir de `aoforce` ou LES (M:L3069–3077), e o update padrão no TS é `powell` | `aoforce` no guess, depois `jobex -trans -c 800`. O `itrvec` se escolhe pela ordem do `statpt`: translações e rotações vão para o FIM (M:L3043), então o modo 1 do `vibspectrum` não corresponde ao índice no statpt. |
| Guess de TS | minimização restrita com internas congeladas ou estrutura de máxima energia entre intermediárias (M:L3083–3091); `scanprep` + `$constraints` com `stre … start= end= stepsize=` em Å (M:L952 e `scanprep -h`); `woelfling`/`woelfling-job` com LST modificado (M:L3679–3759) | **Primário: scan relaxado com `scanprep -c`** (`concatenated_scan.sh`, armadilhas em gotchas.md l.86). **Alternativa: `woelfling-job`**, só se o scan falhar e o teste T0.4 em sbatch de nó único passar. Ele ignora internas congeladas e só respeita cartesianas fixas (M:L3742). |
| Conexão TS→mínimos | `DRC -i` (IRC, `-d 0`; `DRC -h`, M:L870) ou `displace_along_mode.py ±` + `jobex` | **Os dois**: DRC primeiro; se ele falhar ou travar, deslocar ±0,3 bohr pelo modo imaginário e otimizar (script já corrigido em 2026-11-03). |
| Referência ab initio | `ccsdf12` com CCSD(F12*)(T) canônico, RHF/UHF/ROHF, só energia (M:L7748); `pnoccsd` com PNO-CCSD(T), RHF/UHF, PNO-CCSD(T) só SMP (M:L7983, M:L1458) | Espécies com ≤ 5 átomos pesados: **CCSD(F12*)(T) canônico**. Modelo de HAT (hidrazida): **PNO-CCSD(T)/UHF**. Ambos em gás, com diagnóstico T1/D1 obrigatório porque espécies ONOO tendem a ser multirreferência. |
| Funcionais (8.0.1) | lista em M:L3846–3847; atalhos LibXC `wb97x-d`, `wb97x-v`, `wb97m-v`, `m06-2x` (M:L4149–4154); VV10 vai em `$doscnl` e **o `aoforce` ignora o VV10** (M:L4263); `r2scan-3c` (M:L3877, M:L3890) | Os candidatos estão em T2. ωB97M-V entra só com a ressalva de que a Hessiana fica inconsistente com a geometria (sem VV10). |
| Orientações de encontro | CREST não existe. `xtb dock A.xyz B.xyz --alpb water` (aISS, conferido no `--help`) | aISS, depois os N melhores re-otimizados em DFT/COSMO. |

**Keywords exatas usadas nas tarefas**
- `control` de produção (regra 10):
  - `$scfiterlimit 1500`, `$scfconv 7` (8 nos SP de referência), `$denconv 1d-7`, `gridsize` conforme o funcional (m4, ou `4` para híbrido/RSH em `aoforce`, gotchas.md l.143);
  - `$maxcor 500 MiB per_core` e `$ricore 4000` (o `define` grava 2500 e estoura na harpia);
  - `$disp3 -bj`, com as exceções de T2;
  - `$cosmo` / `   solvent=water` / `   gauss`.
- Critérios de `$statpt` (M:L3046–3058, defaults): `threchange 1.0d-6`, `thrmaxgrad 1.0d-3`, `thrrmsgrad 5.0d-4`, `thrmaxdispl 1.0d-3`, `thrrmsdispl 5.0d-4`. Produção usa o tight do Paper 1: `threchange 1.0d-7`, `thrmaxgrad 5.0d-4`, `thrrmsgrad 2.0d-4`, `thrmaxdispl 5.0d-4`, `thrrmsdispl 2.0d-4`.
- TS: `$statpt` / `   itrvec <k>` / `   hssupdate powell`. Comando `jobex -trans -c 800` (com `-ri`, mais `-rijk` quando for o caso).
- Scan: `$constraints` / `   stre o<i> o<j> start=<Å> end=<Å> stepsize=<Å>` (para HAT: `stre n<i> h<j>` e `stre h<j> o<k>`), depois `scanprep -c`.
- Estabilidade (stages.md §1c): `$scfinstab singlet` ou `triplet` + `$soes all 1` numa linha só. Para UKS, `$scfinstab urpa` (fora do §8.4.5, teste em T0). BS via `$start vector generation`.
- `freeh`: `printf '\n1.0\n\nq\n' | freeh` (escala 1,0; default 298,15 K e **0,1 MPa = 1 bar**, thermo-pka.md).
- DRC: `DRC -i -c 800`.

**Limitações e divergências registradas**
1. **GCM default.** M:L469 diz que GCM virou o default no 8.0, mas o bloco de exemplo em M:L12614 lista `gauss` como "not used by default". Por isso escrevemos `gauss` explicitamente e conferimos `grep -A3 '^\$cosmo' control` e a linha GCM no `ridft.out` (T0.2).
2. **thermo-pka.md não serve aqui.** Ele usa geometria de gás + SP COSMO com ε=78,4. Para TS bimolecular e transferência de próton com íons isso tende a colapsar a estrutura. Aqui **otimização, TS e `aoforce` são todos em COSMO-GCM** e ε=80,10.
3. **RSH + `$senex` no `aoforce`** já deu imaginária espúria (gotchas.md, 2026-11-06). Logo, "exatamente 1 imaginária" só vale para RSH depois de checar com e sem senex ou com `NumForce` (T5.4).
4. **Homólise O–O.** Pode não ter ponto de sela em DFT/COSMO, só dissociação monotônica até o par radicalar. Sem máximo no scan (T4.2), o resultado é "sem TS; só ΔG de homólise" e nada se gasta em `jobex -trans`.
5. **TURBODIR.** Os `job*.sh` do azobenzeno exportam `$HOME/software/TURBOMOLE801`, que **não existe na harpia**. Não copiar esses blocos de ambiente; usar `module load modmat/turbomole/8.0.1`.
6. **Estado-padrão.** O pedido cita +1,89 kcal/mol (1 atm). O `freeh` usa 0,1 MPa (1 bar), então a correção certa é RT ln(24,79) = **+1,90**. Usamos +1,90.
7. **Templates de `define`.** Nenhum dos atuais cobre ωB97X-D, M06-2X, ωB97M-V ou COSMO-GCM, e os orgânicos não tratam camada aberta (o metal-complex detecta a paridade sozinho). Daí sai um template novo (T0.1).

**Pontos em aberto, todos viram teste curto em T0:** `woelfling-job` dentro de sbatch de nó único; `DRC -i` com COSMO; `scanprep -c` com COSMO; `urpa` em UKS; `aoforce` UKS+COSMO-GCM; os funcionais candidatos no `define` do 8.0.1; `xtb dock` com `--alpb`; λ_o de Marcus (o COSMO de não equilíbrio no estado fundamental não foi verificado → estimativa de duas esferas, declarada como tal).

---

## Global Constraints

- Jobs só em `/home/rramos/work_turbomole/luminol_onooh/...`; nunca `/tmp` nem scratchpad.
- Nomes de pasta: `luminol_onooh/<espécie>/<tipo>_<base>_<funcional>` (ex.: `lh-_n2h/opt-freq-cosmo_def2-TZVP_wb97x-d`). O nível `<espécie>` a mais é **desvio da nota nomenclatura-pastas e precisa do OK do usuário no gate 1**. Testes em `_testes/`, insumos em `_insumos/`, `_OK` só depois da validação por texto, e nunca renomear pasta com job rodando.
- `#SBATCH`:
  - partição `par48a`, `par48b`, `par16` ou `par8` (`teste` com 30 min para T0);
  - `--mem` = 900M × `--cpus-per-task` (16→14400M, 40→36000M);
  - somar o `--mem` dos jobs vivos (≤ 118 GB) antes de submeter;
  - `par16` roda 1 job de 16 CPU por vez; a QoS de `par8` soma todos os usuários.
- E-mail em todo job: `--mail-user=<endereço da regra E-MAIL em ~/cofre/CLAUDE.md> --mail-type=ALL`. Conferir com `grep -E "mail" job.sh` antes e com `scontrol show job <id> | grep -i mail` depois.
- Watchdog em todo job: `source ~/skills/global/job_watchdog.sh; run_watched <cmd> > saida 2>&1; rc=$?`. Em `aoforce`/`NumForce`/`pnoccsd`, `WATCHDOG_IDLE_SEC=7200`. Conferir com `grep run_watched job.sh` antes do `sbatch`.
- Ambiente: `module load modmat/turbomole/8.0.1`, `PARA_ARCH=SMP`, `PARNODES=$SLURM_CPUS_PER_TASK`, `ulimit -s unlimited` e `TURBOTMPDIR` privado por diretório.
- `define` só via template (`setup_*_template.py`, pexpect). `$scfiterlimit 1500` e `jobex -c 800` SEMPRE, inclusive em `jobex -trans`. Ao reaproveitar um `control`: apagar `$grad $hessian $vibrational $optinfo $hessapprox $subenergy $pop` (e `$xctype $esenex $scfinstab $soes` ao trocar de funcional), depois `actual -r`.
- Validar por TEXTO: `GEO_OPT_CONVERGED`, `ridft : all done`, "ended normally" no stderr, ausência de `ended abnormally|did not converge`, sem `*` no `vibspectrum`. Nunca por exit code ou `sacct`.
- Custo em núcleo-h estimado e reportado antes de cada `sbatch` (pecando para cima). Depois da submissão: registrar no plano (data, jobid, comando, o que esperar, próximo passo) e em `running_jobs`, e encerrar a vez sem polling.
- Regra 7: toda espécie de camada aberta e todo TS radicalar passa pelo gate de estabilidade/BS (`.stages/STABILITY_OK`) antes de `aoforce` ou de qualquer número reportado.
- Regra 8: ΔG só entre conjuntos de mesma composição e carga. Mudança de protonação só via pKa experimental (T7).
- Termodinâmica:
  - G(1 M) = G(freeh, 1 bar) + RT ln(24,79) = **+1,90 kcal/mol por soluto**;
  - H2O como reagente ou produto vindo do bulk: RT ln(24,79·55,34) = **+4,28 kcal/mol** (1,90 + RT ln 55,34 = 2,38 a mais);
  - qRRHO com ω0 = 100 cm⁻¹ no complexo pré-reativo e no TS, reportado ao lado do RRHO;
  - ΔG‡ dado em relação aos reagentes separados E ao complexo pré-reativo.
- Gate de difusão: um passo radicalar (HAT/ET) com ΔG‡ < 4 kcal/mol é reportado como "limitado por difusão" e não recebe refino de TS.
- Scripts novos: inglês, argparse, docstring `Usage:`, pytest antes da implementação, em `~/work_turbomole/scripts/` com commit.
- Valores experimentais (pKa, k, rendimentos) nunca de memória: a fonte primária é conferida em T0.6 e citada na nota do cofre.

## Review Focus

1. **Reação desbalanceada ou carga trocada na tabela de rotas** (p.ex. esquecer o H2O ou o NO2⁻ em LH⁻ + ONOOH → L + H2O + NO2⁻): deve dar erro, não um ΔG. Teste `test_unbalanced_reaction_raises` em T3.1.
2. **Comparar ΔG‡ entre LH⁻+ONOOH e LH2+ONOO⁻ sem o termo de especiação.** As duas combinações têm mesma composição e carga, então a comparação direta é legítima. Já entre grupos que diferem por H⁺ só se compara via k_obs(pH). A homólise (1ª ordem, s⁻¹) nunca se soma ao ataque bimolecular (M⁻¹ s⁻¹). Testes `test_same_composition_pairs_share_reference`, `test_kobs_sums_microscopic_paths` e `test_kobs_rejects_mixed_order` em T3.1.
3. **pH perto do pKa.** Com pKa 6,7–6,8 e pH 7–7,4, a fórmula linear 2,303RT|pH−pKa| erra. Usar −RT ln f exato. Teste `test_fraction_at_pka_is_half` em T3.1.
4. **TS com imaginária espúria ou do modo errado** (RSH + senex; `itrvec` deslocado pela ordem do statpt). Checagens T5.3/T5.4: overlap do autovetor com a coordenada de reação e confirmação por NumForce.
5. **Modos moles do complexo e do TS inflando a entropia** e H2O sem o estado-padrão de 55,34 M. Testes `test_qrrho_correction_values` (T3.1) e `test_water_standard_state` (T3.1).

---

## Estrutura de arquivos

| Arquivo | Responsabilidade |
|---|---|
| `~/work_turbomole/scripts/setup_reaction_template.py` | `define` via pexpect (padrão `advance_to` do `setup_metal_complex_template.py`): qualquer funcional e base, RHF/UKS pela paridade, D3(BJ)/D3(0)/nenhuma, RI-J/RI-K/senex, depois `patch_control()` (COSMO-GCM, maxcor, scfiterlimit, statpt tight, itrvec) |
| `~/work_turbomole/scripts/qrrho_correction.py` | correção qRRHO (Grimme, entropia; ou Truhlar, piso de 100 cm⁻¹) a partir do `vibspectrum`, em kcal/mol |
| `~/work_turbomole/scripts/reaction_free_energy.py` | lê `species.csv` + `reactions.csv`, confere o balanço, monta G(1 M), ΔG, ΔG‡ (vs separados e vs complexo), frações f(pH), k_obs(pH) e ΔG‡_eff(pH) |
| `~/work_turbomole/scripts/marcus_et.py` | λ_i de 4 pontos, λ_o de duas esferas, ΔG‡ = (λ+ΔG°)²/4λ |
| `~/work_turbomole/scripts/job_tm_reaction.sh` | job retomável: `jobex` ou `jobex -trans`, `aoforce`, `freeh`, cada estágio validado por texto e marcado em `.stages/` |
| `test_<nome>.py` na raiz de `scripts/` | testes pytest (mesmo padrão dos `test_*.py` já existentes) |
| `luminol_onooh/_insumos/{species.csv,reactions.csv,xyz/}` | matriz de espécies e reações |
| `~/cofre/02_Memory/turbomole/luminol-onooh.md` | nota-estado do projeto |

---

### Task 0: projeto, cofre, literatura e verificação de ferramentas na harpia (teste curto)

**Files:**
- Create: `~/work_turbomole/scripts/setup_reaction_template.py`, `~/work_turbomole/scripts/test_setup_reaction_template.py`, `~/work_turbomole/scripts/job_tm_reaction.sh`
- Create: `~/cofre/02_Memory/turbomole/luminol-onooh.md`, `/home/rramos/work_turbomole/luminol_onooh/_testes/`

**Interfaces:**
- Produces:
  - `patch_control(text: str, *, cosmo: bool, maxcor_mib: int = 500, ricore: int = 4000, scfiterlimit: int = 1500, statpt_tight: bool = True, itrvec: int = 0) -> str`
  - CLI `setup_reaction_template.py --xyz F --charge Q --functional NAME --basis def2-TZVP --ri {rij,rijk,senex} --disp {d3bj,d3zero,none} --cosmo/--no-cosmo --output-dir D`
  - `job_tm_reaction.sh <dir> <mode: opt|ts|freq|opt-freq>`

- [ ] **0.1 Escrever os testes que falham** em `test_setup_reaction_template.py`:
  - `test_patch_adds_cosmo_gcm`: a saída contém `$cosmo\n   solvent=water\n   gauss` antes de `$end`;
  - `test_patch_sets_limits`: `$scfiterlimit 1500` e `$maxcor 500 MiB per_core`, e nenhuma ocorrência de `2500 MiB`;
  - `test_patch_itrvec`: com `itrvec=3`, `$statpt` contém `itrvec 3` e `hssupdate powell`;
  - `test_patch_idempotent`: `patch_control(patch_control(x)) == patch_control(x)`;
  - `test_patch_keeps_single_end`: exatamente um `$end`.

  Rodar `cd ~/work_turbomole/scripts && pytest test_setup_reaction_template.py -v`. Esperado: FAIL (módulo inexistente).
- [ ] **0.2 Implementar** `patch_control` e o driver pexpect, copiando `advance_to` e a detecção de paridade do `setup_metal_complex_template.py`. O funcional entra pelo menu `dft` → `func <nome>`. RI-K pelo menu `rijk`. `$senex` e `$disp3` por texto. Rodar o pytest. Esperado: PASS. Commit `feat: generic reaction define template with COSMO-GCM`.
- [ ] **0.3 `job_tm_reaction.sh`**:
  - cabeçalho `#SBATCH` conforme Global Constraints;
  - `module load modmat/turbomole/8.0.1`;
  - `run_watched` em cada programa;
  - marcadores `.stages/{OPT_OK,FREQ_OK,FAILED}`;
  - checagem de `*` no `vibspectrum`;
  - lista de imaginárias com `awk '$1 ~ /^[0-9]+$/ && $3+0 != 0 {print $3}' vibspectrum | sort -g | head -3`.

  Conferir `grep -nE "mail|run_watched|scfiterlimit|-c 800" job_tm_reaction.sh`. Commit.
- [ ] **0.4 Testes curtos de ferramentas**, em `_testes/`, na partição `teste`, 8 CPU, 7200M, def2-SVP. Estimativa ≤ 6 núcleo-h no total. Cada teste é um diretório com critério de texto:
  - `hcn_ts`: HCN⇌HNC com PBE0/COSMO-GCM. Cadeia `aoforce` → `jobex -trans -c 800` → `aoforce` (1 imaginária) → `DRC -i -c 800` (os dois lados chegam a HCN e HNC). Confere `itrvec` contra a ordem do statpt (M:L3043) e o GCM no `ridft.out`.
  - `hcn_woelfling`: `coords` com HCN e HNC concatenados; `$woelfling` com `ninter 14 riter 0 ncoord 2 align 0 maxit 40 dlst 3.0 thr 1e-4 method q`. Rodar primeiro `woelfling` e inspecionar `path.xyz`; depois `woelfling-job` dentro do sbatch (SMP, sem ssh). Critério: o ciclo termina sem erro de ssh/machinefile.
  - `hono_scan`: `$constraints` `stre` + `scanprep -c` com COSMO, 3 pontos. Critério: `scan_energy.dat` com 3 linhas.
  - `no2_uks`: •NO2 UKS/COSMO-GCM, `aoforce`, e `$scfinstab urpa` + `$soes all 1` no `escf`. Critério: aoforce "ended normally" e o escf imprime os autovalores (anotar o formato).
  - `onooh_bs`: ONOOH com O–O = 2,0 Å, gate da stages.md §1c (`$scfinstab triplet` → `$start vector generation` → `setup_bs_run.sh` → `job_bs_ridft.sh`). Critério: gravar E_ref, E_BS e ⟨S²⟩.
  - `func_check`: `define` do template com `wb97x-d`, `m06-2x`, `wb97m-v`, `pbe0`, `hse06`, `r2scan-3c` em H2O. Critério: `ridft : all done` e o funcional certo no output (`grep -i "functional\|xctype"`). Para `wb97x-d`, também a linha de dispersão (`grep -i disp ridft.out`).
  - `xtb_dock`: `xtb dock luminol.xyz onooh.xyz --alpb water` (GFN2) com `OMP_NUM_THREADS=8`. Critério: o arquivo de melhores estruturas é gerado (anotar o nome).
  - `scaling`: LH⁻ com def2-TZVP, PBE0/COSMO, um `ridft` + `rdgrad` a 8, 16 e 40 CPU. Anotar wall por ciclo e recalibrar as estimativas de T1–T6.
- [ ] **0.5 Validar por texto**, registrar os resultados na nota do cofre e as lições novas em `~/skills/turbomole-pipeline/references/gotchas.md`. O que falhar vira um bloqueio explícito, com a alternativa já listada na Consulta ao manual.
- [ ] **0.6 Literatura** (sem número de memória; cada valor com fonte primária, T, I e método, anotado na nota do cofre):
  - pKa(ONOOH) ≈ 6,8;
  - pKa1/pKa2 do luminol = 6,74/15,1 — **informados pelo usuário (2026-12-14)**; fonte dada: artigo "Application of β-Cyclodextrin/MnFe2O4 Magnetic Nanoparticles as a Catalyst for Fast Chemiluminescence Determination of Glutathione in Human Blood using Luminol-Diperiodatoargentate(III) System" (fonte secundária: citar também a determinação original no relatório, se localizada);
  - k de decaimento do ONOOH ≈ 0,9–1,3 s⁻¹ a 25 °C e rendimento radicalar ≈ 28–30 %;
  - k(ONOO⁻ + CO2) ≈ 3×10⁴ M⁻¹ s⁻¹ e rendimento de CO3•⁻ ≈ 33 % (Lymar & Hurst 1995);
  - E°(L•⁻/LH⁻);
  - Radi et al. 1993 (Biochem J), quimiluminescência do luminol induzida por peroxinitrito: verificar se a velocidade independe de [luminol], o que indicaria rota radicalar e não ataque direto. Essa evidência entra no gate 2.
- [ ] **0.7 Cofre**: criar `luminol-onooh.md` conforme o PROTOCOL §2:
  - frontmatter `id/type: state/status: ativo/machine: harpia/log/updated`;
  - seções Escopo · Decisões vigentes · Estado/Resultados · Pendente · Armadilhas · Índice do log;
  - em Pendente, `- [ ] (user) gate 1: escolher funcional — 2026-12-14`, `- [ ] (user) gate 2: rotas para TS com colaborador — 2026-12-14`, `- [ ] (user) aprovar nível <espécie> nas pastas — 2026-12-14`;
  - linha no `active_session.md`;
  - `tools/budget.sh`, commit e push.

### Task 1: espécies isoladas e matriz de protonação (r2SCAN-3c/COSMO, triagem de geometria)

**Files:** Create `luminol_onooh/_insumos/species.csv` (colunas `name,formula,charge,mult,role,xyz,dir`) e `luminol_onooh/_insumos/xyz/*.xyz`.

**Interfaces:** Produces `species.csv` (consumido por T3) e as geometrias r2SCAN-3c que servem de ponto de partida para T2/T3.

- [ ] **1.1 Montar a matriz.** Combinações de reagentes (decisão do usuário 2026-12-14): **LH⁻ e LH2 × ONOOH e ONOO⁻ (4 combinações)** — com pKa1 6,74 (luminol) ≈ pKa 6,8 (ONOOH), as quatro coexistem perto do pH neutro (pH 7,4: LH⁻ 82 %, LH2 18 %) e o ΔG‡_eff(pH) depende dos dois pKa. **L²⁻ fica fora da etapa inicial** (≤ 10⁻³ do luminol mesmo em pH 12); só entra se o pH do experimento, a confirmar com o colaborador, for alcalino — nesse caso adicionar L²⁻ e ONOO⁻ como combinação 5. A desprotonação do hidroperóxido intermediário (relevante em meio alcalino para a emissão) é etapa posterior, fora do escopo.

  | Família | Espécies |
  |---|---|
  | Luminol | LH2; LH⁻ (N2–H vs N3–H, imidato O⁻); LH•/L•⁻; diazaquinona L; produto de transferência de O (N-óxido ou hidroxilado, 1–2 candidatos) |
  | Peroxinitrito | ONOOH cis, trans e perp; ONOO⁻ cis e trans |
  | Pequenas | •OH, •NO2, NO2⁻, HNO2, NO3⁻, H2O, CO2, ONOOCO2⁻, CO3•⁻, HCO3⁻ |

  Tautômeros: pré-triagem com `xtb --opt --alpb water` e corte de 6 kcal/mol.
- [ ] **1.2 Otimizar.** `setup_reaction_template.py --functional r2scan-3c --cosmo` (`--basis def2-mTZVPP --ri rij --disp none --scfconv 8`; ver Registro 12-14), depois `job_tm_reaction.sh <dir> opt`, em array `--array=1-N%6` (par48a, 16 CPU e 14400M cada). **Estimativa: ~100 núcleo-h** (≈ 30 espécies; família do luminol ≤ 6 núcleo-h cada, pequenas ≤ 1). Reportar antes do `sbatch`.
- [ ] **1.3 Validar.** `GEO_OPT_CONVERGED` em todos os diretórios: `ls */opt-cosmo_*r2scan-3c/GEO_OPT_CONVERGED | wc -l` deve igualar N, sem `.stages/FAILED`. Registrar os tautômeros dominantes em COSMO na nota.

### Task 2: benchmark de funcional (regra 9). GATE 1 do usuário

**Files:** Create `luminol_onooh/_bench/` e `luminol_onooh/_bench/bench_table.csv` (colunas `functional,observable,dft,ref,err,core_h`).

**Interfaces:** Consumes as geometrias de T1. Produces a escolha de funcional (nota do cofre), usada por T3–T6.

- [ ] **2.1 Candidatos** (mesma base def2-TZVP; COSMO desligado nos observáveis de gás):

  | Funcional | Opções |
  |---|---|
  | PBE0-D3(BJ) | `rijk` |
  | ωB97X-D | `wb97x-d`; **não presumir** dispersão automática: aceitar só se T0.4 `func_check` mostrar a linha de energia de dispersão no `ridft.out`; senão, `wb97x` + `$disp3 -bj -func wb97x-d` se o D3 reconhecer o nome (rotular como ωB97X-D3(BJ)), ou descartar |
  | M06-2X-D3(0) | `$disp3` zero; grade `4` ou m5 |
  | ωB97M-V | `$doscnl`; ressalva de VV10 no aoforce |
  | B3LYP-D3(BJ) | — |
  | HSE06-D3(BJ) | só como mais um candidato |
  | r2SCAN-3c | só geometria/triagem: não faz `aoforce` |

  Registrar o desvio da functional-benchmark.md: a dispersão não é D3(BJ) em todos.
- [ ] **2.2 Referências** (gás; diagnóstico T1/D1 em cada uma; se T1 > 0,02 ou D1 > 0,05, a referência ganha a etiqueta "multirreferência suspeita"):
  - R1: ΔE da homólise ONOOH → •OH + •NO2 e da homólise de HOOH, com CCSD(F12*)(T)/cc-pVTZ-F12 (`ccsdf12`, UHF nos radicais). HOOH também contra a BDE experimental (ATcT, conferir).
  - R2: modelo de HAT, formil-hidrazida HC(O)NHNH2 + •OH/•NO2 → radical N• + H2O/HNO2. ΔE de reação, e barreira com PNO-CCSD(T)/def2-TZVP SP no TS de cada funcional.
  - R3: desprotonação isodésmica ONOOH + HCOO⁻ → ONOO⁻ + HCOOH (ΔE vs CCSD(T)).
  - R4 (verificação de sanidade, com ressalvas): ΔG da homólise do ONOOH em COSMO vs ΔG‡_exp = RT ln(k_BT/hk) = **17,45 kcal/mol para k = 1 s⁻¹** (depende de T0.6). O decaimento observado inclui gaiola e isomerização a nitrato, então isto não é critério principal.
- [ ] **2.3 Custo.** Medir wall/CPU por módulo (`ridft`, ciclo de `jobex`, `aoforce`) em LH⁻ com def2-TZVP/COSMO por funcional, a 16 CPU, e projetar para T3–T6. **Estimativa T2: ~150 núcleo-h** (DFT ~80; CCSD(F12*)(T) ~10; PNO-CCSD(T) ~50; custo ~10). Reportar antes do `sbatch`.
- [ ] **2.4 GATE 1.** Tabela de erros com sinal e MAE por observável, mais núcleo-h, na nota do cofre. **Parar.** O usuário escolhe o funcional (e aprova as pastas `<espécie>`). Registrar a escolha com data.

### Task 3: triagem termodinâmica ΔG das rotas em COSMO. GATE 2 (usuário + colaborador)

**Files:**
- Create `~/work_turbomole/scripts/{qrrho_correction.py,reaction_free_energy.py,marcus_et.py}` e os `test_*.py` correspondentes.
- Create `luminol_onooh/_insumos/reactions.csv` (colunas `route,label,reactants,products`, com estequiometria `2*X`).
- Create `luminol_onooh/_resultados/dG_rotas.csv`.

**Interfaces:**
- Produces:
  - `qrrho_correction(freqs_cm: list[float], T: float = 298.15, w0: float = 100.0, method: str = "grimme") -> float` (kcal/mol; ignora as imaginárias e os |ν| < 1)
  - `parse_formula(s: str) -> collections.Counter`
  - `check_balance(reactants: dict[str,int], products: dict[str,int], species: dict) -> None` (ValueError se átomos ou carga não fecham)
  - `species_G(e_h: float, chempot_kjmol: float, qrrho_kcal: float, conc_M: float) -> float` (kcal/mol; conc 1,0 → +1,902; H2O 55,34 → +4,280)
  - `fractions(pH: float, pkas: list[float]) -> list[float]` (do mais protonado ao menos)
  - `k_obs(pH, paths: list[dict]) -> float`. Cada path traz `order: 1|2`, os `pkas`/índices das espécies e `dG_act` em kcal/mol. Ordem 2: Σ f_A f_B k_ij (M⁻¹ s⁻¹, Eyring com conc. padrão 1 M). Ordem 1: Σ f_A k_i (s⁻¹; homólise do ONOOH = f_ONOOH·k_hom, independente de [luminol]). Misturar ordens dá **ValueError**: o fluxo radicalar (1ª ordem) e o ataque direto (2ª ordem) são reportados separados.
  - `dG_eff(pH, paths) -> float` (= RT ln(k_BT/h / k_obs), na unidade da ordem dos paths)
  - `lambda_outer(a1_A: float, a2_A: float, R_A: float, n: float = 1.3334, eps: float = 80.10) -> float`
  - `lambda_inner_4pt(e_D_D, e_D_Dp, e_Dp_Dp, e_Dp_D) -> float`
  - `marcus_barrier(dG0: float, lam: float) -> float`

- [ ] **3.1 Escrever os testes que falham** (valores calculados de forma independente):
  - `test_qrrho_correction_values`: `qrrho_correction([10.0]) ≈ 0.856 ± 0.002`; `[100.0] ≈ 0.0894 ± 0.001`; `[1000.0] ≈ 0.0 ± 1e-3`; `method="truhlar"` com `[10.0] ≈ 1.359 ± 0.002`.
  - `test_qrrho_skips_imaginary`: `qrrho_correction([-500.0, 1000.0]) ≈ 0.0`.
  - `test_unbalanced_reaction_raises`: LH⁻ + ONOOH → L + NO2⁻ (sem H2O) dá ValueError; com H2O passa.
  - `test_charge_mismatch_raises`.
  - `test_water_standard_state`: `species_G(0,0,0,55.34) - species_G(0,0,0,1.0) ≈ 2.378 ± 0.002`.
  - `test_fraction_at_pka_is_half`: `fractions(6.8,[6.8]) == [0.5,0.5]`.
  - `test_diprotic_fractions`: `fractions(7.4,[6.74,15.1]) ≈ [0.1795, 0.8205, 1.6e-8]` (rel 1e-3).
  - `test_kobs_sums_microscopic_paths`: dois caminhos iguais dobram k_obs, e `dG_eff` cai RT ln 2 = 0,411.
  - `test_kobs_rejects_mixed_order`: um path de ordem 1 junto com um de ordem 2 dá ValueError.
  - `test_same_composition_pairs_share_reference`: LH⁻+ONOOH e LH2+ONOO⁻ passam no `check_balance` um contra o outro.
  - `test_lambda_outer`: `lambda_outer(3,3,6) ≈ 30.44 ± 0.05`.
  - `test_marcus_barrier`: `marcus_barrier(-10, 40) == 5.625`.

  Rodar o pytest. Esperado: FAIL.
- [ ] **3.2 Implementar** os três módulos (constantes CODATA 2018; Grimme: B_av = 1e-44 kg m², peso 1/(1+(ω0/ν)^4), correção só na entropia). CLIs:
  - `reaction_free_energy.py --species species.csv --reactions reactions.csv --out dG_rotas.csv`;
  - `qrrho_correction.py --vibspectrum vibspectrum --w0 100 --method grimme`;
  - `marcus_et.py --dG0 --lam-in --a1 --a2 --R`.

  Rodar o pytest. Esperado: PASS. Commit.
- [ ] **3.3 Produção das espécies.** Reotimizar em COSMO-GCM com o funcional do gate 1, depois `aoforce` → `freeh` (escala 1,0). Espécies abertas passam primeiro pelo gate de estabilidade/BS (`.stages/STABILITY_OK`). Critério: 0 imaginárias < −10 cm⁻¹ (se houver, seguir o teste de deslocamento ±q das gotchas de 2026-11-04 antes de reotimizar). **Estimativa: ~800 núcleo-h** (≈ 14 espécies da família do luminol × ~50 + 16 pequenas × ~5 + gate ~20). Usar par48a/b com 40 CPU e 36000M ou 16 CPU e 14400M conforme o escalonamento de T0.4. Reportar antes do `sbatch`.
- [ ] **3.4 `reactions.csv`.** Montar todas as reações balanceadas das rotas (a)–(d) para cada combinação LH2/LH⁻ × ONOOH/ONOO⁻ (L²⁻ só se o pH do experimento for alcalino; ver 1.1). Exemplo (a): LH⁻ + ONOOH → L + H2O + NO2⁻. A rota via CO2 (ONOO⁻ + CO2 → ONOOCO2⁻ → CO3•⁻ + •NO2, seguida de HAT/TE do LH⁻ para CO3•⁻) é **candidata principal**, não opcional (Radi et al. 1993: bicarbonato aumenta muito a emissão). Na (d), ΔG° do par mais λ via `marcus_et.py` (λ_i por 4 pontos com SP; λ_o por duas esferas, com raios das cavidades COSMO, declarado como estimativa).
- [ ] **3.5 Rodar** `reaction_free_energy.py`. Saída `dG_rotas.csv` com ΔG(1 M) por reação e combinação; pares de mesma composição agrupados.
- [ ] **3.6 GATE 2.** Resumo de 1 página para o usuário e o colaborador:
  - ΔG por rota e combinação;
  - candidatas a TS (ΔG ≲ +20 kcal/mol, a critério deles);
  - evidência da literatura (T0.6) sobre a rota limitante;
  - custo da Fase 1 por rota (tabela abaixo).

  **Parar.** Registrar a decisão com data na nota e marcar as pendências.

### Task 4: guess de TS para as rotas escolhidas (condicional ao gate 2)

**Files:** `luminol_onooh/<complexo>/{dock_gfn2-alpb,opt-freq-cosmo_def2-TZVP_<f>,scan-cosmo_def2-TZVP_<f>}/`

**Interfaces:** Consumes as rotas aprovadas e as espécies de T3. Produces o complexo pré-reativo (G) e o `coord` guess + `hessian` para T5.

- [ ] **4.1 Complexo pré-reativo.** `xtb dock A.xyz B.xyz --alpb water --chrg Q` (com `--uhf 1` se for radical). Escolher as 3 melhores orientações distintas, reotimizar em DFT/COSMO, rodar `aoforce` + `freeh` + qRRHO. Critério: `GEO_OPT_CONVERGED` e 0 imaginárias.
- [ ] **4.2 Scan relaxado.** `$constraints` `stre` da coordenada que forma ou quebra, com passo de 0,1 Å, e `scanprep -c` (BS-UKS quando radicalar). Na homólise O–O, rodar de 1,4 a 2,6 Å. **Se não houver máximo, registrar "sem TS" e pular T5 nessa rota.**
- [ ] **4.3 Fallback.** Se o scan der um perfil descontínuo, usar `woelfling-job` entre complexo e produto (só se o T0.4 `hcn_woelfling` passou).
- [ ] **Estimativa: ~250 núcleo-h por rota-combinação** (dock ~2; 3 complexos × 60; scan 12 pts × 5). Reportar antes do `sbatch`.

### Task 5: `jobex -trans` + `aoforce` (1 imaginária) + conexão

**Files:** `luminol_onooh/<ts>/{ts-cosmo_def2-TZVP_<f>,drc-cosmo_def2-TZVP_<f>}/`

**Interfaces:** Consumes o guess de T4. Produces o TS validado (E, G, ν‡) e os mínimos conectados.

- [ ] **5.1 `aoforce` no guess.** Gate de estabilidade/BS antes, se for radicalar. Achar o modo de reação e converter para o índice do statpt (translações e rotações no fim, M:L3043). Pôr `itrvec <k>` + `hssupdate powell`.
- [ ] **5.2 Busca.** `jobex -trans -ri -c 800` (com `-rijk` se for o caso) via `job_tm_reaction.sh <dir> ts`. Critério: `GEO_OPT_CONVERGED`.
- [ ] **5.3 Validar o TS.** Novo gate de estabilidade/BS no TS, `aoforce` e exatamente 1 imaginária. Checar que o modo é a coordenada de reação: o deslocamento dominante nos átomos da `stre` do scan.
- [ ] **5.4 Funcional RSH ou modo duvidoso.** Repetir o `aoforce` sem `$senex` (ou rodar `NumForce -ri -central -d 0.02`). A imaginária precisa persistir e as reais pequenas não podem virar imaginárias.
- [ ] **5.5 Conexão.** `DRC -i -c 800`. Se ele falhar: `displace_along_mode.py --mode 1 --sign ±1 --max-disp 0.3` e `jobex -c 800` nos dois sentidos. Critério: chega ao complexo pré-reativo e ao produto (RMSD < 0,3 Å vs T4.1).
- [ ] **Estimativa: ~260 núcleo-h por TS** (UKS+COSMO, 24–25 átomos: aoforce 2×30, jobex-trans ~80, DRC/deslocamentos ~120). Reportar antes do `sbatch`.

### Task 6: sensibilidade com 1–2 águas explícitas (só TS de transferência de próton/HAT)

- [ ] **6.1 Montar os modelos.** Colocar 1 e depois 2 H2O em ponte entre doador e aceitador (2–3 orientações via `xtb dock` com a água como terceiro fragmento) e repetir T4.1, T5.1–5.5 para complexo e TS.
- [ ] **6.2 Referência.** Reagentes separados mais n·H2O (bulk), cada água a **55,34 M (+4,28 kcal/mol a partir de 1 bar)**. Reportar ΔΔG‡ (com águas − COSMO puro).
- [ ] **Estimativa: ~800 núcleo-h por modelo** (refaz T4.1 com 3 complexos e T5.1–5.5 inteiros em 26–31 átomos; tamanho ×1,5–1,9 sobre ~440). Até 2 TS × 2 modelos = **~3 200 núcleo-h**. Reportar antes do `sbatch`.

### Task 7: termodinâmica final e ΔG‡_eff(pH)

- [ ] **7.1 Energias livres.** `freeh` (printf `'\n1.0\n\nq\n'`, em cópia) em todos os mínimos e TS. Somar `qrrho_correction.py` (Grimme; Truhlar como sensibilidade) no complexo e no TS. Somar +1,90 por soluto e +4,28 por H2O.
- [ ] **7.2 Tabela de barreiras.** `reaction_free_energy.py` com ΔG‡ vs reagentes separados e vs complexo, por combinação. k_obs(pH) e ΔG‡_eff(pH) para pH 5–9 (passo 0,2) com os pKa de T0.6, estendendo até o pH do experimento se ele estiver fora dessa faixa. Saída `_resultados/barreiras_pH.csv`. Validação: no gráfico, ΔG‡_eff(pH) é contínuo perto dos pKa. Fluxo radicalar (1ª ordem) e ataque direto (2ª ordem) em colunas separadas; para compará-los, usar a pseudo-1ª ordem k₂·[LH⁻] com a [luminol] do experimento do colaborador (perguntar).
- [ ] **7.3 Gate de difusão.** Passos com ΔG‡ < 4 kcal/mol recebem a etiqueta "limitado por difusão".

### Task 8: relatório curto para o colaborador

- [ ] **8.1 Conteúdo.** 2–3 páginas: método (TM 8.0.1, funcional e base, COSMO-GCM ε=80,10), tabela ΔG das rotas, barreiras por combinação, curva ΔG‡_eff(pH), sensibilidade às águas e limitações (COSMO, λ_o estimado, homólise sem TS, valores experimentais usados). Figuras pela skill `turbo_plot`.
- [ ] **8.2 Fechamento.** cofre-sync: nota, pendências e `running_jobs`; `_OK` nas pastas validadas.

---

## Estimativa de núcleo-h (pecando para cima; recalibrar após T0.4 `scaling`)

| Fase | Tarefa | núcleo-h |
|---|---|---|
| **Comprometida (Fase 0, até o gate 2)** | T0 testes | ~15 |
| | T1 r2SCAN-3c/COSMO | ~100 |
| | T2 benchmark | ~150 |
| | T3 produção das espécies | ~800 |
| | **Subtotal** | **~1 100** |
| **Condicional (Fase 1, por decisão do gate 2)** | T4 por rota-combinação | ~250 |
| | T5 por TS | ~260 |
| | T6 por modelo com águas | ~800 |
| | Cenário de referência: 4 TS + 4 modelos com águas | ~5 250 |
| | T7–T8 | ~2 |
| **Total no cenário de referência** | | **~6 400** |

Com 40 CPU na harpia, ~6 400 núcleo-h ≈ 160 h de parede se houver 1 job por vez; com 2–3 jobs simultâneos, ~2–3 semanas de calendário. O gate 2 pode cortar a Fase 1 rota a rota (a T6 é a parte mais cara e pode ficar com 1 TS), respeitando o `--mem` somado ≤ 118 GB.

---

## Registro de execução

- 2026-12-14 · T0.1–0.3 feitos: `setup_reaction_template.py` (pytest 8/8, smoke de define OK: pbe0/wb97x-d/m06-2x RHF, NO2 UHF) e `job_tm_reaction.sh`; commits `a822bc8`, `014cfef` na branch `luminol-onooh` de `~/work_turbomole/scripts`.
- 2026-12-14 · T0.4 submetido na harpia: array `1358_1-7` (par16, 8 CPU, 2 h; hcn_ts, hcn_woelfling, hono_scan, no2_uks, onooh_bs, func_check, xtb_dock), `1359` (teste, escala 8 CPU), `1360` (par16, escala 16 CPU, após 1358). Runner `luminol_onooh/_testes/run_t0_test.sh`. Esperado: `_testes/*/RESULT.txt` com linhas PASS/FAIL. Custo: ~30 núcleo-h esperado, ≤ 130 no pior caso.
  - Ruling: testes em par16 e não em `teste` (QoS `harpia_teste` = 8 CPU no total) — custo se errado: nenhum.
  - Ruling: escala a 40 CPU adiada (par48a/b no teto de QoS por outros jobs) — recalibração de T1–T6 parcial até rodar.
  - Ruling: woelfling com `maxit 3` no teste (cabe em 2 h; produção usa 40).
- 2026-12-14 · T0.6: Radi 1993 mostra forte aumento por bicarbonato ⇒ a rota via CO2 (ONOOCO2⁻ → CO3•⁻ + •NO2) sobe de opcional para candidata principal no gate 2. pKa do luminol não confirmado (fontes na nota do cofre).
- 2026-12-14 · T0.7: nota `~/cofre/02_Memory/turbomole/luminol-onooh.md` criada; `running_jobs` atualizado.
- 2026-12-14 · Decisões do usuário: pKa do luminol 6,74/15,1 (fonte acima); matriz = LH⁻/LH2 × ONOOH/ONOO⁻; L²⁻ fora salvo pH alcalino; **pendente: pH do experimento (colaborador)**.
- 2026-12-14 · T0.4 parcial lido: hcn_ts OK (TS 1 imag. −1126 cm⁻¹; DRC -i liga HCN e HNC; FAIL do aoforce era falso, banner no stdout), woelfling/woelfling-job OK, scanprep -c OK, NO2 UKS+aoforce OK; escala 8 CPU: ridft 840 s com **93 iterações SCF** (LH⁻ PBE0/TZVP COSMO; investigar convergência antes de T1), rdgrad 60 s. FAIL real: escf com `$soes` em 2 linhas (corrigido para `$soes all 1`, M:L6079); `xtb dock` SIGSEGV (tentativa: `OMP_STACKSIZE=4G`). func_check (1358_6) ainda rodando: 5/7 PASS até agora.
- 2026-12-14 · Reenvio: `1367` (par16, 16 CPU, 3 h, após 1358) = cadeia no2_uks + onooh_bs + xtb_dock; escala 16 CPU fica no `1360`. Ruling (usuário): par48a/b cheias → par16. Custo ≤ 48 núcleo-h, esperado ~10.
- **Próximo passo:** ao fim de 1358–1360, ler `RESULT.txt`, rodar T0.5 (validar, gotchas.md) e pedir revisão ao `opus-planner` antes de T1.
- 2026-12-14 (sessão 2) · T0 revisado (opus-planner). Correções: aoforce/escf só imprimem "all done" (validador); `hono_scan` era falso PASS (geometria não mudou; T4); woelfling-job FAIL (`dscf_problem`); xtb dock SIGSEGV (T4.1; fallback: orientações à mão + `xtb --opt`); gate BS ONOOH O–O 2,0 Å: BS 7,0 kcal/mol abaixo do restrito ⇒ rota (b) em BS-UKS. **Bug grave: o template ignorava a carga (ânions saíam neutros); corrigido em `ddbc2e6`; o teste `scaling` rodou o radical LH•, não LH⁻ (tempos valem só como ordem de grandeza).**
  - Ruling: r2SCAN-3c com def2-mTZVPP (definição do método; o plano dizia mTZVP) e `$scfconv 8` — custo se errado: refazer T1.
  - Ruling: família do luminol inteira vai ao DFT, sem o corte xtb de 6 kcal/mol (GFN2 põe a dilactama +7,3) — custo se errado: ~100 núcleo-h a mais.
  - Ruling: espécies acrescentadas (OH⁻, CO3²⁻, lox⁻, ONOOCO2⁻ cis) para fechar as reações — custo se errado: ~5 núcleo-h.
  - Para T3: `freeh` usa σ=1 (c1); corrigir RT ln σ em `reaction_free_energy.py`.
- 2026-12-14 · T1 submetida: array `1375_1-35%3` (harpia par16/par8, 8 CPU, 7200M), `job_tm_reaction.sh <dir> opt`, lista `_insumos/joblist_t1.txt`; smoke `1369` 5/5 OK. Custo ~10 núcleo-h (teto 30). Esperado: 35 `.stages/OPT_OK`. **Próximo passo:** T1.3 (validar, conferir conectividade final e `<S²>` dos radicais, tautômeros por composição/carga em DFT) e T2.1–2.3.
- Checklist T1.3: 35 `OPT_OK` sem `FAILED`/`GEO_OPT_FAILED`; comparar ligações finais × iniciais (ONOOCO2⁻ → ONOO⁻ + CO2; cis/trans do ONOO⁻; três ONOOH colapsando; H migrando nos tautômeros; N–O do `lox_n2oh`); `<S²>` de todo radical; ranking de tautômeros em DFT (radicais provisórios até o gate de estabilidade). Depois custo da T2 antes do `sbatch`.
- 2026-12-15 · `1375`: 34/35 OK (`_insumos/check_t1.py` → `t1_summary.csv`): ligações inalteradas, `<S²>` 0,75–0,77. Mínimos (ΔE elet. COSMO, kcal/mol): LH2 n2n3 0,0 / o1n3 0,3 / n2o4 2,9; LH⁻ n3 0,0 / n2 0,2; LH• n2 0,0 / n3 0,1 (provisório até o gate); ONOOH cc 0,0 / cp 0,5 / tp 2,3; ONOO⁻ cis 0,0 (trans +6,1). `l_dq` falhou (SCF oscila 1500 it., gap 0,07 eV); cópia em `l_dq/falha_scf_1375`, reenviada como `1410` (damping 3,0/min 0,5, shift 0,3). **Próximo:** ler `1410`; se gap continuar ~0, gate de estabilidade/BS; depois T2 (custo antes do `sbatch`).
- 2026-12-15 · Usuário aprovou o nível `<espécie>/` nas pastas.
- 2026-12-15 · T2 parte 1 submetida: `1411` (`_bench/job_bench_t2.sh`, 8 CPU): 11 espécies gás → opt+aoforce PBE0-D3/def2-TZVP, SP com pbe0, b3-lyp, hse06, wb97x-d, m06-2x, wb97m-v, r2scan-3c e CCSD(F12*)(T)/cc-pVTZ-F12 (`setup_ccf12_template.py`, 1ª vez). Custo ~20 núcleo-h (teto 50). **Próximo:** ler `_bench/failures.txt` e o `ccsdf12.out` do h2o; extrair energias, T1/D1; tabela de erros R1 (homólises), R2 (ΔE de HAT), R3 (isodésmica). Falta a parte 2: barreira HAT (TS + PNO-CCSD(T)) e custo por módulo em LH⁻; depois gate 1.
  - Ruling: geometrias de referência em PBE0-D3(BJ)/def2-TZVP gás para todos os funcionais (o plano não fixa) — custo se errado: refazer SPs (~10 núcleo-h).
- 2026-12-15 · Usuário: monitorar e já subir as próximas etapas. Submetidos `1412` (reenvio do `1411` p/ radicais CC, afterany), `1413_1-6%2` (custo LH⁻ por funcional, T2.3; ~100 núcleo-h, teto 200), `1414` (TS HAT fh+NO2 PBE0 gás, ~2 núcleo-h). CC em UHF corrigido (`aac296d`). **Próximo:** 1414 OK → TS por funcional + PNO-CCSD(T); 1412 → tabela de erros; 1413 → projeção de custo; gate 1 (usuário).
- 2026-12-15 · T3.1–3.2 e 3.4 adiantadas: `qrrho_correction.py`, `reaction_free_energy.py`, `marcus_et.py` (23 testes), `_insumos/reactions.csv` (21 reações balanceadas; mínimos da T1: lh-_n3, lh2_n2n3, onooh_cc, onoo-_cis). Falta coluna `sigma` no species.csv; T3.3 espera o gate 1.
- 2026-12-15 · T2: `1412` 0 falhas; tabela `_bench/bench_table.csv` (`bench_table.py`). MAE preliminar: m06-2x 0,66, wb97m-v 1,22, wb97x-d 1,57, pbe0 1,60, b3-lyp 1,83, hse06 1,93, r2scan-3c 3,74 kcal/mol; D1 > 0,05 em 4 das 5 reações. fh• UHF ⟨S²⟩ 0,87 (D1 0,12); `1420` mostrou que não é estado errado → `1421` refaz OH•/NO2•/fh• em ROHF.
- 2026-12-15 · Custo `1413` (LH⁻, 8 CPU, wall ridft/rdgrad/aoforce): pbe0 54 s/9 s/9,8 min; b3-lyp 55 s/9 s/9,8 min; hse06 37 s/18 s/11,8 min; wb97x-d 40 s/18 s/11,7 min; wb97m-v 66 s/96 s/15,9 min; m06-2x 72 s/10 s/20,3 min.
- 2026-12-15 · **Alerta:** no LH⁻ a mesma geometria dá 1 imaginária (~ -250 cm⁻¹) nos funcionais com RI-K (pbe0, b3-lyp, m06-2x) e nenhuma nos com senex (hse06, wb97x-d, wb97m-v). `1422` (PBE0 senex × troca exata) decide qual Hessiana vale antes de qualquer frequência/TS de produção.
- 2026-12-15 · `1422`: Hessiana PBE0 exata reproduz a RI-K (-231/108,5/140,4 vs -233/108,5/140,3); a seminumérica diverge (151/175/271) → aoforce+senex não confiável (hse06, wb97x-d, wb97m-v) neste sistema. A imaginária (~-230) do LH⁻ é real: NH₂ planar (soma 360,0°) em 17 espécies da T1 → `1424` testa NH₂ pyramidalizado (`_testes/nh2_pyr/lh-_n3`; pendente por QoS da par48a).
- 2026-12-15 · `1421` falhou (ROHF dscf não convergiu; validador aceitou "all done"); `1425` refeito com `closedshell=1.0` → OK. CC ROHF vs UHF: dif. <0,3 kcal/mol; D1 fh• 0,119→0,062. Tabela ROHF `_bench/bench_table_rohf.csv`; MAE (todas): m06-2x 0,66, wb97m-v 1,21, wb97x-d 1,70, pbe0 1,73, b3-lyp 1,83, hse06 2,06, r2scan-3c 3,75.
- 2026-12-15 · `1414` (TS HAT) em runaway: ciclo 591/800 (~39 núcleo-h vs 2 estimados); gradiente já dentro dos critérios, deslocamento preso em 3e-3 (>5e-4), modo mole (guess tinha -495 e -19 cm⁻¹). scancel negado pelo classificador; decisão do usuário.
- 2026-12-15 · `1414` cancelado a pedido do usuário; `1426` (aoforce na última geometria): 4 imaginárias (-433/-230/-177/-161), H já no O (H–O 0,99, N–H 1,83) = produtos, não TS. **Decisão do usuário (opção 2):** barreira HAT do benchmark adiada para a T4; gate 1 só com ΔE de reação.
- 2026-12-15 · **GATE 1 (usuário):** funcional **M06-2X** (D3 zero-damping, def2-TZVP, RI-J/K, grid 4); **ε = 80,4** aprovado (refind 1,3334; `--epsilon 80.4` no template; T1 ficou em 80,10, efeito <0,01 kcal/mol). Barreira HAT do benchmark adiada p/ T4.
- 2026-12-15 · T3.3 submetida: `1427_[1-21%3]` (par16/par8, 8 CPU, `joblist_t3.txt`, `job_tm_reaction.sh`, dirs `<espécie>/opt-cosmo_def2-TZVP_m06-2x`). Fechadas: `opt-freq`; abertas (5 radicais: no2_rad, oh_rad, co3_rad-, l_rad-, lh_rad_n2): só `opt`, falta gate de estabilidade antes da frequência. NH₂ pyramidalizado no início (8 espécies). Custo esperado ~200 núcleo-h (teto 500; medido: ridft 1 min + grad 10 s + aoforce 10–20 min por passo no LH⁻). **Próximo:** validar OPT_OK/FREQ_OK, 0 imaginárias < −10 cm⁻¹; gate de estabilidade dos radicais; `reaction_free_energy.py` → gate 2.
