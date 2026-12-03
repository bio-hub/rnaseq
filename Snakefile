# Snakefile for RNA-seq analysis pipeline
#
# A referencia NAO e construida aqui. Construa uma vez com:
#     bash scripts/build_reference.sh
#
# Intermediarios vao para config["output"]["work_dir"] (scratch) e apenas os
# entregaveis sao exportados para config["output"]["final_dir"].

import glob
import os
import re

from snakemake.utils import min_version
from snakemake.exceptions import WorkflowError

min_version("9.0")

configfile: "config.yaml"
include: "common.smk"

# Toda regra deste arquivo roda DENTRO da imagem (precisa de --sdm apptainer).
# `--container-image` na linha de comando NAO faz isso -- ver resolver_imagem
# em common.smk. As regras chamam scripts por {workflow.basedir}; dentro da
# imagem esse diretorio so existe se for montado (o portal monta
# /mnt/shared/workflows somente-leitura). Os handlers onstart/onsuccess/onerror
# sao Python do orquestrador e rodam FORA da imagem, no host.
IMAGEM = resolver_imagem(config)
if IMAGEM:
    container: IMAGEM

# Guarda no inicio de todo `shell:`: o job para em segundos, com status 97, se
# nao estiver dentro da imagem declarada (sem --sdm apptainer a diretiva acima
# e ignorada em silencio). Fica em cada regra, e nao como dependencia de
# arquivo, por dois motivos medidos em 03/12/2026:
#   - com --keep-going (o portal usa), uma checagem que falha nao impede as
#     outras regras de rodar horas fora da imagem;
#   - uma regra de checagem como ENTRADA do trim_reads faz o Snakemake refazer
#     trim, STAR e RSEM ("Input files updated by another job") ao retomar uma
#     corrida sem ambiente.txt, mesmo com ancient() e --rerun-triggers mtime.
# `-ef` compara dispositivo e inode: vale para symlink e caminho equivalente.
# IMAGEM ja passou pela gramatica de resolver_imagem (sem chave nem aspas);
# as chaves dobradas sao para o format do Snakemake.
if IMAGEM:
    GUARDA = (
        '[ "${{APPTAINER_CONTAINER:-${{SINGULARITY_CONTAINER:-}}}}" -ef ' + IMAGEM + ' ] || '
        '{{ echo "rnaseq: regra fora da imagem ' + IMAGEM + ' (falta --sdm apptainer?)" >&2; '
        'exit 97; }}\n'
    )
else:
    GUARDA = ""

# A referencia e um insumo externo e somente-leitura. Falhar no parse, com
# mensagem clara, e melhor do que comecar a rodar e quebrar na metade.
# A sentinela carrega o sjdbOverhang, entao isso tambem detecta divergencia
# entre o indice construido e o config["star"]["read_length"] atual.
if not config["reference"].get("skip_check", False) and not os.path.exists(REFP["done"]):
    raise WorkflowError(
        f"Referencia ausente ou incompleta: nao encontrei {REFP['done']}\n"
        f"  dir           = {REF_ROOT}\n"
        f"  genome_id     = {GENOME}\n"
        f"  overhang      = {OVH_ORIGEM}\n"
        "Construa uma vez com:  bash scripts/build_reference.sh\n"
        "Se as reads deste projeto tem outro comprimento, ajuste star.read_length\n"
        "em config.local.yaml e construa o indice correspondente.\n"
        "Para planejar sem a referencia montada: --config reference='{skip_check: true}'"
    )

# Diretorio dos FASTQ. `entrada` e o campo que o portal preenche (diretorio da
# remessa verificada); sem ele, o comportamento de sempre: `samples/` no
# diretorio de trabalho. O portal nao pode expor um campo que o workflow nao le
# (portal_megazord, CLAUDE.md 1.12) -- antes desta linha, `entrada` era ignorado.
SAMPLES_DIR = str(config.get("entrada") or "samples").rstrip("/")

SAMPLES = sorted(
    os.path.basename(f).replace("_1.fastq.gz", "")
    for f in glob.glob(f"{SAMPLES_DIR}/*_1.fastq.gz")
)

# Nome de amostra entra em caminho e em comando de shell de todas as regras.
# Mesmo conjunto que o portal ja impoe (letras, numeros, ponto, hifen, mais e
# sublinhado): um FASTQ chamado `a$(x)_1.fastq.gz` para aqui, no parse.
_RUINS = [s for s in SAMPLES if not re.match(r"^[A-Za-z0-9][A-Za-z0-9._+-]{0,254}\Z", s)]
if _RUINS:
    raise WorkflowError(
        "nome de amostra invalido (use letras, numeros, ponto, hifen, mais ou "
        "sublinhado): " + ", ".join(repr(x) for x in _RUINS[:5])
    )

# Decidido no parse, a partir da tabela de desenho (common.smk, deg_plan): se a
# DEG roda, e com quais contrastes. Desenho invalido para aqui, em segundos.
DEG = deg_plan(config, SAMPLES)

SHARED_GENOME = bool(config["star"].get("shared_genome", False))
TWOPASS = bool(config["star"].get("twopass", False))


# O alvo final e o export: tudo que importa precisa ter chegado ao final_dir.
# Os intermediarios no work_dir sao consequencia, nao objetivo.
rule all:
    input:
        f"{FINAL}/.export_done",


# Prova, gravada pelo proprio workflow, de onde as ferramentas vieram.
#
# Falha se a regra nao estiver na imagem declarada, se uma ferramenta estiver
# fora de /opt/env/ ou se faltar um pacote R que a DEG vai usar. Ate a v2.2.2 a
# falta do apeglm so aparecia no DEG, horas depois do STAR e do RSEM.
#
# Quem depende dela: o run_deg_analysis e o export, e mais ninguem (ver GUARDA,
# no topo, para o porque de o trim nao depender). A priority so a poe na frente
# da fila; nao e dependencia e nao dispara reexecucao.
# Os pacotes vem de lista fechada, decidida aqui a partir do plano da DEG.
AMBIENTE = f"{W['logs']}/ambiente.txt"
_PACOTES_R = []
if DEG["on"]:
    _PACOTES_R = ["DESeq2", "dplyr", "readr", "tibble", "ReactomePA", "org.Hs.eg.db"]
    # DEG["params"] e nao DEG_P: este ainda nao existe neste ponto do arquivo.
    if DEG["params"]["shrink"] in ("apeglm", "ashr"):
        _PACOTES_R.append(DEG["params"]["shrink"])


rule check_environment:
    output:
        AMBIENTE,
    log:
        f"{W['logs']}/ambiente.log",
    threads: 1
    priority: 100
    resources:
        mem_mb = 4000,
        runtime = 15,
    params:
        modo = "imagem" if IMAGEM else "sem_imagem",
        imagem = IMAGEM or "-",
        pacotes = ",".join(_PACOTES_R) or "-",
    shell:
        """
        bash {workflow.basedir:q}/scripts/check_environment.sh \
            {output:q} {params.modo:q} {params.imagem:q} {params.pacotes:q} > {log:q} 2>&1
        """


# Trim adapters and low-quality reads
rule trim_reads:
    input:
        r1 = f"{SAMPLES_DIR}/{{sample}}_1.fastq.gz",
        r2 = f"{SAMPLES_DIR}/{{sample}}_2.fastq.gz",
    output:
        r1 = f"{W['clean']}/{{sample}}_clean_1.fastq.gz",
        r2 = f"{W['clean']}/{{sample}}_clean_2.fastq.gz",
        html = f"{W['logs']}/{{sample}}.html",
        json = f"{W['logs']}/{{sample}}.json",
    log:
        f"{W['logs']}/trim_{{sample}}.log",
    threads: config["threads"]["trim"]
    resources:
        mem_mb = config["mem_mb"]["trim"],
        runtime = config["runtime_min"]["trim"],
    shell:
        GUARDA + """
        fastp --thread {threads} \
            -i {input.r1} \
            -I {input.r2} \
            -o {output.r1} \
            -O {output.r2} \
            --html {output.html} \
            --json {output.json} 2> {log}
        """


# Map reads to the reference genome
rule map_reads:
    input:
        r1 = f"{W['clean']}/{{sample}}_clean_1.fastq.gz",
        r2 = f"{W['clean']}/{{sample}}_clean_2.fastq.gz",
        index = REFP["index_flag"],
    output:
        bam = f"{W['mapped']}/{{sample}}_Aligned.sortedByCoord.out.bam",
        transcriptome_bam = f"{W['mapped']}/{{sample}}_Aligned.toTranscriptome.out.bam",
        counts = f"{W['counts']}/{{sample}}_ReadsPerGene.out.tab",
        sj = f"{W['counts']}/{{sample}}_SJ.out.tab",
        final_log = f"{W['logs']}/{{sample}}_Log.final.out",
    log:
        f"{W['logs']}/map_{{sample}}.log",
    threads: config["threads"]["map"]
    resources:
        mem_mb = config["mem_mb"]["map"],
        runtime = config["runtime_min"]["map"],
    params:
        out_prefix = f"{W['mapped']}/{{sample}}_",
        tmp_dir = W["tmp"],
        genome_dir = REFP["index_dir"],
        logs_dir = W["logs"],
        sort_ram = int(config["star"]["limitBAMsortRAM_gb"]) * 10**9,
        genome_load = "LoadAndKeep" if SHARED_GENOME else "NoSharedMemory",
        twopass = "--twopassMode Basic" if TWOPASS else "",
    shell:
        # --sjdbGTFfile e --sjdbOverhang NAO aparecem aqui de proposito: o indice
        # ja foi construido com as juncoes (--star-sjdboverhang no build), entao
        # passa-las de novo apenas reinsere as mesmas juncoes a cada amostra. E
        # a insercao em tempo de mapeamento e incompatıvel com genoma em memoria
        # compartilhada, que precisa ser read-only. Vale tambem para o 2-pass:
        # a guarda de common.smk recusa twopass junto com shared_genome.
        #
        # --outSAMmapqUnique 60: sem isso o STAR da MAPQ 255 aos unicos, e o
        # GATK le 255 como "indisponivel" e descarta. Nao afeta multimappers,
        # que seguem 0/1/3 conforme NH. NM e MD entram para ferramentas que as
        # exigem; o SplitNCigarReads do GATK as remove de qualquer forma.
        #
        # --outSAMattrRGline usa campos separados por ESPACO: o STAR os une com
        # tabs. Escrever "\\t" aqui produzia o literal 't' (o bash converte \t
        # fora de aspas), gerando um @RG com um unico campo ID: e sem SM:/PL:.
        GUARDA + """
        ulimit -n 16384

        # O STAR cria _STARtmp AO LADO do outFileNamePrefix quando nao se passa
        # --outTmpDir, ou seja no volume compartilhado. Ele exige que o
        # diretorio NAO exista, dai o rm -rf antes.
        mkdir -p {params.tmp_dir:q}
        rm -rf {params.tmp_dir}/{wildcards.sample}_STARtmp

        STAR --genomeDir {params.genome_dir} \
            --genomeLoad {params.genome_load} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --sjdbScore 2 \
            --outSAMattributes NH HI AS nM NM MD XS \
            --outSAMmapqUnique 60 \
            {params.twopass} \
            --outFilterIntronMotifs RemoveNoncanonical \
            --outSAMtype BAM SortedByCoordinate \
            --outFileNamePrefix {params.out_prefix} \
            --outTmpDir {params.tmp_dir}/{wildcards.sample}_STARtmp \
            --runThreadN {threads} \
            --quantMode TranscriptomeSAM GeneCounts \
            --limitBAMsortRAM {params.sort_ram} \
            --outSAMattrRGline ID:{wildcards.sample} SM:{wildcards.sample} LB:TRUSEQ PL:ILLUMINA \
            2> {log}

        # O STAR escreve tudo sob {params.out_prefix}, ou seja em mapped/.
        # As rules declaram counts/ e logs/, entao movemos.
        mv {params.out_prefix}ReadsPerGene.out.tab {output.counts}
        mv {params.out_prefix}SJ.out.tab {output.sj}
        mv {params.out_prefix}Log.final.out {output.final_log}
        mv {params.out_prefix}Log.out {params.logs_dir}/{wildcards.sample}_Log.out
        mv {params.out_prefix}Log.progress.out {params.logs_dir}/{wildcards.sample}_Log.progress.out

        rm -rf {params.out_prefix}_STARgenome {params.out_prefix}_STARpass1 \
            {params.tmp_dir}/{wildcards.sample}_STARtmp
        """


# Garante @RG completo no BAM coordenado.
#
# O STAR acima ja grava o read group corretamente, entao para BAMs novos esta
# rule e so uma rede de seguranca e faz hardlink (instantaneo, sem duplicar
# disco). Ela existe porque BAMs de versoes antigas do workflow saem com o @RG
# malformado — um unico campo ID: contendo tudo, sem SM: nem PL: — e o
# MarkDuplicates e o BQSR do interomics_snakemake exigem esses dois campos.
#
# Reescrever o header custa uma passada de I/O; realinhar custaria horas.
rule fix_read_group:
    input:
        bam = f"{W['mapped']}/{{sample}}_Aligned.sortedByCoord.out.bam",
    output:
        bam = f"{W['mapped']}/{{sample}}_rg.bam",
    log:
        f"{W['logs']}/fix_rg_{{sample}}.log",
    threads: config["threads"].get("fix_rg", 4)
    resources:
        mem_mb = config["mem_mb"].get("fix_rg", 8000),
        runtime = config["runtime_min"].get("fix_rg", 120),
    shell:
        GUARDA + """
        set -euo pipefail
        exec 2> {log}

        # So reescreve se o header estiver de fato quebrado. Um @RG valido tem
        # SM: como campo proprio, delimitado por tab.
        if samtools view -H {input.bam} | grep -q '^@RG.*\\bSM:'; then
            echo "@RG ja valido; hardlink em vez de reescrever"
            ln -f {input.bam} {output.bam}
        else
            echo "@RG malformado; reescrevendo com addreplacerg"
            samtools view -H {input.bam} | grep '^@RG' || true
            samtools addreplacerg \
                -r "ID:{wildcards.sample}" \
                -r "SM:{wildcards.sample}" \
                -r "LB:TRUSEQ" \
                -r "PL:ILLUMINA" \
                -w -o {output.bam} -@ {threads} {input.bam}
        fi
        samtools quickcheck {output.bam}
        """


# Quantify transcripts with RSEM
rule quantify_transcripts:
    input:
        bam = f"{W['mapped']}/{{sample}}_Aligned.toTranscriptome.out.bam",
        index = REFP["index_flag"],
    output:
        results = f"{W['counts']}/{{sample}}.genes.results",
        cnt = f"{W['logs']}/{{sample}}.cnt",
    log:
        f"{W['logs']}/quantify_{{sample}}.log",
    threads: config["threads"]["quantify"]
    resources:
        mem_mb = config["mem_mb"]["quantify"],
        runtime = config["runtime_min"]["quantify"],
    params:
        index_prefix = REFP["index_prefix"],
        counts_dir = W["counts"],
        tmp_dir = W["tmp"],
        # none | forward | reverse, derivado de `strandedness` (common.smk). O
        # RSEM rodava sem a opcao, ou seja, sempre "none": com kit stranded, a
        # leitura antissenso de genes sobrepostos entrava na conta do gene errado.
        strandedness = RSEM_STRANDEDNESS,
    shell:
        GUARDA + """
        # Sem --temporary-folder o RSEM cria <amostra>.temp AO LADO da saida,
        # isto e, em counts/ -- compartilhado. Medido: 32 GB e 29 GB para duas
        # amostras de ~76M reads, contra entregaveis de menos de 1 MB.
        mkdir -p {params.tmp_dir}

        rsem-calculate-expression \
            --seed 1954 \
            --temporary-folder {params.tmp_dir:q}/{wildcards.sample:q}.rsemtmp \
            -p {threads} \
            --paired-end \
            --strandedness {params.strandedness:q} \
            --alignments \
            --no-bam-output \
            --append-names \
            {input.bam:q} \
            {params.index_prefix:q} \
            {params.counts_dir:q}/{wildcards.sample:q} 2> {log:q}

        cp {params.counts_dir:q}/{wildcards.sample:q}.stat/{wildcards.sample:q}.cnt {output.cnt:q}
        """


# Run MultiQC to generate quality control report
rule run_multiqc:
    input:
        fastp = expand(f"{W['logs']}/{{sample}}.json", sample=SAMPLES),
        star = expand(f"{W['logs']}/{{sample}}_Log.final.out", sample=SAMPLES),
        rsem = expand(f"{W['logs']}/{{sample}}.cnt", sample=SAMPLES),
    output:
        report = f"{W['logs']}/multiqc_report.html",
    log:
        f"{W['logs']}/multiqc.log",
    params:
        logs_dir = W["logs"],
    resources:
        mem_mb = 4000,
        runtime = 60,
    shell:
        GUARDA + "multiqc {params.logs_dir} -o {params.logs_dir} -f 2> {log}"


# Run DEG analysis with R
#
# Saidas com nome previsivel, um par de tabelas por contraste. Os ids vem do
# DEG["ids"], calculados no parse a partir da tabela e do config, e sao passados
# ao DEG.R por extenso (--contrasts=num:den,...): a regra declara exatamente os
# arquivos que o script vai escrever, sem o R recalcular a lista por conta propria.
def _deg_outputs():
    d = W["deg"]
    saidas = {
        "rdata": f"{W['rdata']}/DEG.RData",
        "manifest": f"{d}/contrasts.tsv",
        "design": f"{d}/design_used.tsv",
        "norm": f"{d}/normalized_counts.tsv",
        "info": f"{d}/run_info.txt",
        "tabelas": [f"{d}/{c}.deg.tsv" for c in DEG["ids"]],
        "reactome": [f"{d}/{c}.reactome.tsv" for c in DEG["ids"]],
    }
    if DEG["lrt"]:
        saidas["lrt"] = f"{d}/LRT_condition.tsv"
    return saidas


DEG_OUT = _deg_outputs()
# Com a DEG desligada a regra nao entra no DAG, mas os params sao avaliados no
# parse do mesmo jeito: defaults inertes, nunca o texto do config.
DEG_P = DEG["params"] or {"alpha": 0.05, "lfc_threshold": 1, "lfc_mode": "filtro",
                          "shrink": "apeglm", "min_count": 10, "min_reps": 2, "lrt": False}


rule run_deg_analysis:
    input:
        counts = expand(f"{W['counts']}/{{sample}}_ReadsPerGene.out.tab", sample=SAMPLES),
        design = config["deg_analysis"].get("experiment_design_path") or [],
        gene_info = REFP["gene_info"],
        # O DEG so comeca com a checagem aprovada: imagem sem o pacote do shrink
        # para aqui, e nao depois de carregar as contagens.
        ambiente = AMBIENTE,
    output:
        **DEG_OUT,
    params:
        # Valores validados e normalizados no parse (common.smk, deg_params):
        # enum fechado ou numero reformatado, nunca o texto do config.
        alpha = DEG_P["alpha"],
        lfc_threshold = DEG_P["lfc_threshold"],
        lfc_mode = DEG_P["lfc_mode"],
        reference = DEG["reference"],
        contrasts = ",".join(f"{n}:{d}" for n, d in DEG["contrasts"]),
        lrt = "true" if DEG["lrt"] else "false",
        shrink = DEG_P["shrink"],
        min_count = DEG_P["min_count"],
        min_reps = DEG_P["min_reps"],
        strandedness = STRANDEDNESS,
        # A rule roda com work_dir absoluto; o DEG.R antigo procurava
        # ./output/counts e nao achava nada. Todo caminho vem daqui.
        counts_dir = W["counts"],
        outdir = W["deg"],
    log:
        f"{W['logs']}/deg_analysis.log",
    threads: config["threads"]["deg"]
    resources:
        mem_mb = config["mem_mb"]["deg"],
        runtime = config["runtime_min"]["deg"],
    shell:
        GUARDA + """
        Rscript {workflow.basedir:q}/DEG.R \
            --design={input.design:q} \
            --counts_dir={params.counts_dir:q} \
            --gene_info={input.gene_info:q} \
            --rdata={output.rdata:q} \
            --outdir={params.outdir:q} \
            --alpha={params.alpha:q} \
            --lfc_threshold={params.lfc_threshold:q} \
            --lfc_mode={params.lfc_mode:q} \
            --reference={params.reference:q} \
            --contrasts={params.contrasts:q} \
            --lrt={params.lrt:q} \
            --shrink={params.shrink:q} \
            --min_count={params.min_count:q} \
            --min_reps={params.min_reps:q} \
            --strandedness={params.strandedness:q} > {log:q} 2>&1
        """


def _entregaveis(wildcards):
    """O que precisa existir no work_dir antes de exportar."""
    alvos = [
        AMBIENTE,
        *expand(f"{W['counts']}/{{sample}}_ReadsPerGene.out.tab", sample=SAMPLES),
        *expand(f"{W['counts']}/{{sample}}.genes.results", sample=SAMPLES),
        f"{W['logs']}/multiqc_report.html",
    ]
    if KEEP_BAMS in ("coord", "all"):
        # o _rg.bam, nao o cru: e ele que tem @RG utilizavel downstream
        alvos += expand(f"{W['mapped']}/{{sample}}_rg.bam", sample=SAMPLES)
    if KEEP_BAMS == "all":
        alvos += expand(
            f"{W['mapped']}/{{sample}}_Aligned.toTranscriptome.out.bam", sample=SAMPLES
        )
    if DEG["on"]:
        for v in DEG_OUT.values():
            alvos += v if isinstance(v, list) else [v]
    return alvos


# Copia os entregaveis do scratch para o final_dir e so entao escreve a
# sentinela. A sentinela e o alvo de `rule all`: enquanto ela nao existir, o
# workflow nao esta pronto, por mais que o work_dir pareca completo.
rule export_results:
    input:
        _entregaveis,
    output:
        done = touch(f"{FINAL}/.export_done"),
    log:
        f"{W['logs']}/export.log",
    params:
        work = WORK,
        final = FINAL,
        keep_bams = KEEP_BAMS,
        # Por que a DEG nao rodou, quando foi pedida e desligada no parse (poucas
        # replicas). Vai para results/deg/DEG_DESLIGADA.txt: a pessoa precisa
        # achar a explicacao junto do resultado, nao no log do orquestrador.
        # DEG["params"] so existe com a DEG pedida (enabled ja lido como bool).
        deg_off = DEG["motivo"] if DEG["params"] is not None and not DEG["on"] else "",
        # O export so entrega deg/ e DEG.RData quando a DEG RODOU nesta
        # corrida: um work_dir reaproveitado pode ter tabelas de uma corrida
        # anterior, que sairiam como se fossem desta.
        deg_on = "1" if DEG["on"] else "0",
    shell:
        GUARDA + """
        DEG_DESLIGADA={params.deg_off:q} DEG_LIGADA={params.deg_on:q} \
        bash {workflow.basedir:q}/scripts/export_results.sh \
            {params.work:q} {params.final:q} {params.keep_bams:q} > {log:q} 2>&1
        """


#------------------------------------------------------------------------------
# Genoma compartilhado e limpeza do scratch
#------------------------------------------------------------------------------

onstart:
    if SHARED_GENOME:
        shell(
            "STAR --genomeLoad LoadAndExit --genomeDir %s "
            "--outFileNamePrefix %s/_shm_ > /dev/null 2>&1 || true"
            % (REFP["index_dir"], W["logs"])
        )
        print(f"[star] genoma carregado em memoria compartilhada: {REFP['index_dir']}")


def _descarrega_genoma():
    if SHARED_GENOME:
        shell(
            "STAR --genomeLoad Remove --genomeDir %s "
            "--outFileNamePrefix %s/_shm_ > /dev/null 2>&1 || true"
            % (REFP["index_dir"], W["logs"])
        )
        print("[star] memoria compartilhada liberada")


onsuccess:
    _descarrega_genoma()
    if config["output"].get("cleanup_scratch", False):
        # O script confere os entregaveis no final_dir ANTES de apagar.
        shell(
            "bash {workflow.basedir}/scripts/cleanup_scratch.sh %s %s %s"
            % (WORK, FINAL, KEEP_BAMS)
        )


onerror:
    # Em falha o work_dir e PRESERVADO: e nele que esta o material para
    # diagnosticar e retomar.
    _descarrega_genoma()
    print(f"[erro] work_dir preservado para diagnostico: {WORK}")
