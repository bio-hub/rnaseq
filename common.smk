# Caminhos de referencia compartilhados entre Snakefile e reference.smk.
# Toda a arvore de referencia e derivada de config["reference"], nunca hardcoded.

import csv
import itertools
from fractions import Fraction
import os
import re
import sys

from snakemake.exceptions import WorkflowError

REF_ROOT = config["reference"]["dir"]
GENOME   = config["reference"]["genome_id"]
REF      = os.path.join(REF_ROOT, GENOME)


def _resolve_sjdb_overhang(star):
    """sjdbOverhang a partir de star.read_length, com override explicito.

    O STAR quer comprimento_da_read - 1. Pedir o comprimento da read no config
    e derivar daqui evita que alguem escreva 150 onde o STAR espera 149.
    star.sjdbOverhang continua aceito e tem precedencia, para reads de
    comprimento misto (use o maior - 1) ou para reaproveitar um indice que ja
    foi construido com outro valor.
    """
    override = star.get("sjdbOverhang")
    if override is not None:
        overhang = int(override)
        origem = f"sjdbOverhang={overhang} (override explicito do config)"
        if star.get("read_length") is not None:
            print(
                f"[config] star.sjdbOverhang={overhang} tem precedencia; "
                f"star.read_length={star['read_length']} ignorado.",
                file=sys.stderr,
            )
    elif star.get("read_length") is not None:
        read_length = int(star["read_length"])
        if read_length < 2:
            raise WorkflowError(
                f"star.read_length={read_length} invalido: precisa ser >= 2."
            )
        overhang = read_length - 1
        origem = f"read_length={read_length} bp -> sjdbOverhang={overhang}"
    else:
        raise WorkflowError(
            "config star: informe star.read_length (comprimento das reads em bp).\n"
            "Opcionalmente use star.sjdbOverhang para fixar o valor na mao."
        )

    if overhang < 1:
        raise WorkflowError(f"sjdbOverhang={overhang} invalido: precisa ser >= 1.")
    return overhang, origem


OVH, OVH_ORIGEM = _resolve_sjdb_overhang(config["star"])


def _validate_star_combo(star):
    """2-pass e genoma compartilhado nao coexistem.

    O STAR aborta com "2-pass method is not compatible with --genomeLoad ...
    SOLUTION: re-run STAR with --genomeLoad NoSharedMemory". Falhar aqui, no
    parse, custa um segundo; falhar la custa o lote pela metade.
    """
    if star.get("twopass", False) and star.get("shared_genome", False):
        raise WorkflowError(
            "config star: twopass e shared_genome nao podem estar ambos ligados.\n"
            "O STAR aborta com '2-pass method is not compatible with --genomeLoad'.\n"
            "Desligue um dos dois. Medido no L3, shared_genome economiza ~24 s por\n"
            "amostra (~3,5% do mapeamento); o 2-pass muda o alinhamento. Se o\n"
            "objetivo e variant calling, mantenha twopass e desligue shared_genome."
        )


_validate_star_combo(config["star"])


def _resolve_output_dirs(cfg):
    """work_dir (intermediarios, no scratch) e final_dir (entregaveis).

    Os intermediarios de RNA-seq dominam o volume: FASTQ limpos somam o mesmo
    que a entrada, e os BAMs mais ainda. O entregavel final (contagens,
    relatorios) e 1-2% disso. Por isso os dois vivem em volumes diferentes.
    """
    out = cfg.get("output", {}) or {}
    user = os.environ.get("USER") or os.environ.get("LOGNAME") or "nobody"
    project = out.get("project", "rnaseq")

    work = out.get("work_dir", "output").format(user=user, project=project)
    final = out.get("final_dir", "results").format(user=user, project=project)

    keep = str(out.get("keep_bams", "coord")).lower()
    if keep not in ("none", "coord", "all"):
        raise WorkflowError(
            f"output.keep_bams={keep!r} invalido: use none, coord ou all."
        )

    # Disco local do no (Tier 0). Vazio = tudo no work_dir, que e o
    # comportamento padrao e funciona em qualquer maquina, com ou sem SLURM.
    local = (out.get("local_scratch") or "").strip()
    if local:
        local = os.path.abspath(local.format(user=user, project=project))

    return os.path.abspath(work), os.path.abspath(final), keep, local


WORK, FINAL, KEEP_BAMS, LOCAL = _resolve_output_dirs(config)

if LOCAL:
    # EXIGE AGRUPAMENTO POR AMOSTRA. O FASTQ aparado fica no disco de UM no;
    # se trim_reads e map_reads cairem em nos diferentes, o segundo nao acha a
    # entrada do primeiro. O agrupamento vem do profile (--groups), nao do
    # Snakefile -- ver profiles/slurm/config.yaml.
    sys.stderr.write(
        f"[rnaseq] local_scratch ativo: {LOCAL}\n"
        "[rnaseq] Afeta APENAS temporarios de ferramenta (STAR _STARtmp, RSEM .temp),\n"
        "[rnaseq] que nascem e morrem dentro de um job. Saidas declaradas de regra\n"
        "[rnaseq] continuam no work_dir compartilhado, porque o Snakemake as confere\n"
        "[rnaseq] a partir do no orquestrador. Ver comentario em common.smk.\n"
    )

# Subdiretorios do work_dir. Tudo que e intermediario mora aqui.
#
# O RECORTE: o que pode ser local e o que NAO pode.
#
# Local exige que so a PROPRIA amostra consuma o arquivo. Compartilhado e
# obrigatorio para tudo que alguma regra le de TODAS as amostras:
#
#   run_multiqc       le logs/*.json de todas
#   run_deg_analysis  le counts/* de todas
#   export_results    le counts, logs e mapped/*_rg.bam de todas
#
#   clean   372 GB no lote 1  consumido so por map_reads da mesma amostra  -> LOCAL
#   mapped  520 GB no lote 1  export_results le *_rg.bam de todas          -> compartilhado
#   counts  logs  rdata       lidos por todas as regras de agregacao       -> compartilhado
#
# Mover `mapped` tambem exigiria que fix_read_group gravasse o *_rg.bam
# direto no volume compartilhado, mantendo so a saida crua do STAR local.
# Isso tiraria ~1,5 TB de trafego do array em vez dos ~744 GB de agora, e
# e a proxima refinada -- mas mexe na estrutura do Snakefile, nao so aqui.
#
# O QUE PODE SER LOCAL, E O QUE NAO PODE
#
# Descoberto em 2026-10-31 rodando 2 amostras de verdade: o Snakemake valida
# as SAIDAS DECLARADAS a partir do no ORQUESTRADOR. Um arquivo no /scratch de
# um compute node nao existe para o head, e o resultado foi:
#
#   MissingOutputException: Job 5 completed successfully,
#   but some output files are missing.
#   Removing output files of failed job map_reads since they might be corrupted
#
# O group job tinha terminado bem -- SLURM reportou COMPLETED 0:0 nos quatro
# passos -- e o Snakemake apagou 48 GB de trabalho valido por nao enxerga-lo.
# Agrupar NAO resolve: o job roda num no so, mas quem confere e o head.
#
# Portanto:
#   saida declarada de regra  -> SEMPRE compartilhada
#   temporario de ferramenta  -> pode ser local (o Snakemake nem sabe que existe)
#
# E por isso que `clean` voltou para o WORK e so `tmp` segue o LOCAL. Nao e
# perda: medido, o temporario do RSEM e ~30 GB por amostra contra ~4 GB do
# FASTQ aparado. O ganho maior estava no que nao se declara.
PESADO = LOCAL or WORK

W = {
    # Temporarios de ferramenta (STAR _STARtmp, RSEM .temp). Nao sao saida de
    # regra nenhuma: nascem e morrem dentro de um job, logo acompanham o
    # PESADO. Medido no teste de 2 amostras: ~30 GB por amostra so do RSEM,
    # mais o que o STAR usa para ordenar -- tudo isso ia para o array porque
    # as ferramentas criam o temporario AO LADO DA SAIDA quando nao se diz
    # outra coisa.
    "tmp":    f"{PESADO}/tmp",
    "clean":  f"{WORK}/clean",
    "mapped": f"{WORK}/mapped",
    "counts": f"{WORK}/counts",
    "logs":   f"{WORK}/logs",
    "rdata":  f"{WORK}/rdata",
    # tabelas da DEG, uma por contraste (deg_helpers.R / DEG.R)
    "deg":    f"{WORK}/deg",
}

# O sjdbOverhang entra no nome do indice e da sentinela para que indices com
# overhang diferente coexistam em vez de se sobrescrever.
REFP = {
    "fasta":          f"{REF}/fasta/{GENOME}.fa",
    "gtf":            f"{REF}/gtf/{GENOME}.gtf",
    "ncbi_gene_info": f"{REF}/gene_info/ncbi_gene_info.gz",
    "gene_info":      f"{REF}/gene_info/{GENOME}_gene_info.tsv",
    "index_dir":      f"{REF}/rsem_star_sjdb{OVH}",
    "index_prefix":   f"{REF}/rsem_star_sjdb{OVH}/{GENOME}",
    "index_flag":     f"{REF}/rsem_star_sjdb{OVH}/genomeParameters.txt",
    "manifest":       f"{REF}/MANIFEST.txt",
    "done":           f"{REF}/.done_sjdb{OVH}",
    "logdir":         f"{REF}/logs",
}


#------------------------------------------------------------------------------
# Fita da biblioteca. Uma chave so para as duas ferramentas que dependem dela:
# o RSEM (--strandedness) e o DEG.R (coluna do ReadsPerGene.out.tab).
#------------------------------------------------------------------------------
STRANDEDNESS = str(config.get("strandedness", "unstranded")).lower()
_RSEM_STRAND = {"unstranded": "none", "forward": "forward", "reverse": "reverse"}
if STRANDEDNESS not in _RSEM_STRAND:
    raise WorkflowError(
        f"strandedness={STRANDEDNESS!r} invalido: use unstranded, forward ou reverse."
    )
RSEM_STRANDEDNESS = _RSEM_STRAND[STRANDEDNESS]


#------------------------------------------------------------------------------
# Imagem de execucao (container_image). Chamado SO pelo Snakefile da analise:
# o reference.smk tambem inclui este arquivo e roda fora do portal, sem imagem.
#
# POR QUE ISTO EXISTE. Ate a v2.2.2 nenhuma regra rodava na imagem. O portal
# lancava com `--sdm apptainer --container-image <sif>`, mas no Snakemake 9.27.1
# `--container-image` e opcao de EXECUCAO REMOTA (a imagem onde o proprio
# Snakemake roda, para Kubernetes e afins: cli.py, grupo "REMOTE EXECUTION").
# O conteiner de uma REGRA so vem da diretiva `container:`/`containerized:`
# (workflow.py, ~linha 2083); sem ela, `--sdm apptainer` nao faz nada e a
# regra roda no PATH do host. Medido na corrida b1b6ddc9 (02/12/2026): o STAR
# do Log.out era /mnt/shared/conda/envs/biohub_rnaseq/bin/STAR-avx2, e o DEG
# parou com "apeglm nao esta no ambiente" -- o pacote esta na imagem, nao no
# conda do host.
#
# O caminho vai SEM aspas para a linha do apptainer (deployment/singularity.py
# monta o comando com str.format), por isso a gramatica estreita: absoluto,
# segmentos que nao comecam com ponto (sem `.`/`..`), so [A-Za-z0-9._+-], .sif.
#------------------------------------------------------------------------------
_RE_IMAGEM = re.compile(
    r"^/(?:[A-Za-z0-9_][A-Za-z0-9._+-]*/)*[A-Za-z0-9_][A-Za-z0-9._+-]*\.sif\Z"
)


def _bool_estrito(nome, v):
    """Booleano do config sem a armadilha de bool("false") == True."""
    if isinstance(v, bool):
        return v
    t = str(v).strip().lower()
    if t in ("true", "1", "yes", "sim"):
        return True
    if t in ("false", "0", "no", "nao"):
        return False
    raise WorkflowError(f"{nome} = {v!r} invalido: use true ou false.")


def resolver_imagem(cfg):
    """Caminho da imagem validado, ou None no modo de desenvolvimento.

    Sem `container_image` o parse para, salvo com `executar_sem_imagem: true`,
    que so existe para rodar fora do portal (ver README). As duas juntas sao
    recusadas: nao ha como saber qual das duas a pessoa quis, e o modo sem
    imagem nunca pode vencer em silencio uma imagem que o portal mandou.
    """
    img = cfg.get("container_image")
    sem = _bool_estrito("executar_sem_imagem", cfg.get("executar_sem_imagem", False))

    if img is None or img == "":
        if sem:
            return None
        raise WorkflowError(
            "container_image ausente. Este workflow roda as regras dentro de uma imagem\n"
            "apptainer (.sif) e se recusa a rodar sem ela, para nao usar em silencio as\n"
            "ferramentas que estiverem no PATH do host.\n"
            "  portal: a chave e escrita pelo portal no config.yaml da corrida; se faltou,\n"
            "          o problema e do lancamento, nao do workflow.\n"
            "  fora do portal: --sdm apptainer --config container_image=/caminho/imagem.sif\n"
            "          ou, so em desenvolvimento, --config executar_sem_imagem=true para usar\n"
            "          o ambiente conda ativo (ver README, secao 'Imagem de execucao')."
        )
    if sem:
        raise WorkflowError(
            "container_image e executar_sem_imagem=true ao mesmo tempo: use so uma das duas."
        )
    if not isinstance(img, str) or not _RE_IMAGEM.match(img):
        raise WorkflowError(
            f"container_image = {img!r} invalido: precisa ser caminho absoluto terminado\n"
            "em .sif, so com letras, numeros, ponto, hifen, mais, sublinhado e barra,\n"
            "sem espaco e sem segmento comecando por ponto."
        )
    if not os.path.isfile(img) or not os.access(img, os.R_OK):
        raise WorkflowError(f"container_image = {img!r}: arquivo inexistente ou ilegivel.")
    return img


#------------------------------------------------------------------------------
# Desenho experimental da DEG, decidido no PARSE.
#
# Tudo o que da para saber pela tabela e decidido aqui, antes de qualquer
# alinhamento. O DEG.R repete as mesmas checagens (ultima barreira), mas quando
# ele recusa ja se passaram horas de STAR e RSEM.
#
# Duas saidas possiveis para um desenho ruim:
#   - poucas replicas BIOLOGICAS (< deg_analysis.min_reps): a DEG e DESLIGADA,
#     com aviso no log, e a quantificacao roda e e entregue. O desenho e valido,
#     so nao sustenta o teste.
#   - qualquer outro erro (coluna desconhecida, condicao invalida, amostra sem
#     FASTQ, individuo confundido com condicao): WorkflowError. O desenho esta
#     errado, e a pessoa quer saber em segundos, nao depois do alinhamento.
#
# Os ids dos contrastes sao calculados AQUI e passados explicitamente ao DEG.R:
# uma fonte so para os nomes de arquivo que a regra declara como saida.
#------------------------------------------------------------------------------
_DEG_COLS_OBRIG = ("sample", "condition")
_DEG_COLS_OPC = ("individual", "batch", "biosample")
# Mesmas regex do deg_helpers.R. \Z e nao $: em Python $ casa antes de um \n final.
_RE_NIVEL = re.compile(r"^[A-Za-z][A-Za-z0-9_]{0,39}\Z")
_RE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._+-]{0,254}\Z")


def _deg_erro(msg):
    return WorkflowError("[deg] desenho experimental invalido: " + msg)


def _deg_cfg_erro(msg):
    return WorkflowError("[deg] configuracao invalida: " + msg)


# Mesma lista do parse_args do deg_helpers.R. bool("false") e True em Python:
# sem isto, `lrt: "false"` (string, como chega de um YAML escrito a mao ou de
# um formulario) LIGAVA o teste.
_VERDADEIRO = {"true", "1", "yes", "sim"}
_FALSO = {"false", "0", "no", "nao"}


def _bool_cfg(nome, v, default):
    if v is None:
        return default
    if isinstance(v, bool):
        return v
    t = str(v).strip().lower()
    if t in _VERDADEIRO:
        return True
    if t in _FALSO:
        return False
    raise _deg_cfg_erro(f"{nome} = {v!r}: use true ou false.")


def _num_cfg(nome, v, minimo, maximo, inteiro=False):
    """Numero dentro do intervalo do parse_args do R, ja normalizado.

    O valor normalizado (repr do float/int) e o que vai ao shell: nada do que
    o usuario escreveu chega la como texto.
    """
    try:
        x = float(v)
    except (TypeError, ValueError):
        raise _deg_cfg_erro(f"{nome} = {v!r} nao e numero.") from None
    if x != x or not (minimo <= x <= maximo):  # x != x: NaN
        raise _deg_cfg_erro(f"{nome} = {v!r} fora do intervalo [{minimo}, {maximo}].")
    if inteiro:
        if x != int(x):
            raise _deg_cfg_erro(f"{nome} = {v!r} precisa ser inteiro.")
        return int(x)
    return x


def deg_params(cfg):
    """Parametros da DEG validados e normalizados para o shell da regra.

    Validados SEMPRE que a DEG esta ligada, antes de qualquer alinhamento, com
    os mesmos conjuntos e intervalos do parse_args do deg_helpers.R. Nenhum
    valor deste dict e texto livre do usuario: enum fechado ou numero
    reformatado. A regra ainda cita tudo com :q (defesa em profundidade).

    `shrink` nao aceita ashr: o pacote nao esta na imagem, e o parse roda FORA
    da imagem, entao nao tem como perguntar ao R se o pacote existe. O DEG.R
    confere com requireNamespace logo depois de ler os argumentos.
    """
    deg = cfg.get("deg_analysis") or {}
    lfc_mode = str(deg.get("lfc_mode", "filtro"))
    if lfc_mode not in ("filtro", "teste"):
        raise _deg_cfg_erro(f"lfc_mode = {lfc_mode!r}: use filtro ou teste.")
    shrink = str(deg.get("shrink", "apeglm"))
    if shrink not in ("none", "normal", "apeglm"):
        raise _deg_cfg_erro(f"shrink = {shrink!r}: use apeglm, normal ou none.")
    return {
        "alpha": _num_cfg("alpha", deg.get("alpha", 0.05), 1e-6, 0.5),
        "lfc_threshold": _num_cfg("lfc_threshold", deg.get("lfc_threshold", 1), 0, 10),
        "lfc_mode": lfc_mode,
        "shrink": shrink,
        "min_count": _num_cfg("min_count", deg.get("min_count", 10), 0, 1e6),
        "min_reps": _num_cfg("min_reps", deg.get("min_reps", 2), 2, 100, inteiro=True),
        "lrt": _bool_cfg("lrt", deg.get("lrt"), False),
    }


def _ler_desenho(path):
    if not os.path.isfile(path):
        raise _deg_erro(f"tabela nao encontrada: {path}")
    # utf-8-sig: CSV salvo pelo Excel comeca com BOM, e sem isto o cabecalho
    # vira "\ufeffsample" e a tabela e recusada por falta da coluna sample.
    # O readr do R ja descarta o BOM; os dois lados precisam ler igual.
    with open(path, newline="", encoding="utf-8-sig") as fh:
        linhas = list(csv.reader(fh))
    linhas = [[c.strip() for c in l] for l in linhas if any(c.strip() for c in l)]
    if len(linhas) < 2:
        raise _deg_erro("a tabela esta vazia.")
    cab = linhas[0]
    faltam = [c for c in _DEG_COLS_OBRIG if c not in cab]
    if faltam:
        raise _deg_erro(f"faltam as colunas {', '.join(faltam)}.")
    # Coluna desconhecida e recusada: "paciente" no lugar de "individual" faria
    # uma analise pareada sair nao-pareada, com resultado plausivel e errado.
    extras = [c for c in cab if c not in _DEG_COLS_OBRIG + _DEG_COLS_OPC]
    if extras:
        raise _deg_erro(
            f"coluna(s) desconhecida(s): {', '.join(extras)}. Aceitas: "
            + ", ".join(_DEG_COLS_OBRIG + _DEG_COLS_OPC) + "."
        )
    if len(set(cab)) != len(cab):
        raise _deg_erro("coluna repetida no cabecalho.")
    regs = []
    for n, l in enumerate(linhas[1:], start=2):
        if len(l) != len(cab):
            raise _deg_erro(f"linha {n} com {len(l)} campos; o cabecalho tem {len(cab)}.")
        r = dict(zip(cab, l))
        for c, v in r.items():
            if v == "":
                raise _deg_erro(f"coluna '{c}' vazia na linha {n}.")
            if c == "condition":
                if not _RE_NIVEL.match(v) or "_vs_" in v:
                    raise _deg_erro(
                        f"condicao invalida {v!r}: comece com letra e use so letras, "
                        "numeros e sublinhado (sem '_vs_'), ate 40 caracteres."
                    )
            elif not _RE_ID.match(v):
                raise _deg_erro(f"valor invalido em '{c}': {v!r}.")
        r.setdefault("biosample", r["sample"])
        regs.append(r)
    return regs


def _contrastes(spec, niveis, ref):
    """Lista de (numerador, denominador). `niveis` ja com a referencia primeiro."""
    if spec in (None, "", "vs_reference"):
        return _ids_unicos([(n, ref) for n in niveis if n != ref])
    if spec == "all_pairs":
        return _ids_unicos([(b, a) for a, b in itertools.combinations(niveis, 2)])
    if isinstance(spec, str):
        # mesma sintaxe do DEG.R: "num:den,num:den"
        spec = [p.split(":") for p in spec.split(",")]
    pares = []
    for p in spec:
        if not isinstance(p, (list, tuple)) or len(p) != 2:
            raise _deg_erro(
                f"contraste mal formado: {p!r}. Use [numerador, denominador]."
            )
        num, den = (str(x).strip() for x in p)
        for x in (num, den):
            if x not in niveis:
                raise _deg_erro(
                    f"contraste usa a condicao {x!r}, que nao esta na tabela "
                    f"({', '.join(niveis)})."
                )
        if num == den:
            raise _deg_erro(f"contraste de {num!r} com ela mesma.")
        if any({num, den} == {a, b} for a, b in pares):
            raise _deg_erro(f"contraste repetido: {num}:{den} (A:B e B:A sao o mesmo teste).")
        pares.append((num, den))
    if not pares:
        raise _deg_erro("lista de contrastes vazia.")
    return _ids_unicos(pares)


def _ids_unicos(pares):
    """Recusa pares distintos que dao o mesmo id <num>_vs_<den>.

    O id e o nome dos arquivos de saida. Proibir "_vs_" DENTRO do nome da
    condicao nao basta: "_vs_" se sobrepoe a si mesmo ("_vs_vs_"), entao com
    as condicoes a_vs, b, a e vs_b os contrastes a_vs:b e a:vs_b dao os dois
    "a_vs_vs_b" -- um arquivo onde se esperavam dois, saidas declaradas
    colidindo. Vale para os tres modos (vs_reference e all_pairs tambem
    montam ids a partir dos niveis).
    """
    vistos = {}
    for n, d in pares:
        i = f"{n}_vs_{d}"
        if i in vistos:
            a, b = vistos[i]
            raise _deg_erro(
                f"os contrastes {a}:{b} e {n}:{d} gerariam o mesmo nome de arquivo ({i}). "
                "Renomeie uma das condicoes (evite comecar com 'vs_' ou terminar com '_vs')."
            )
        vistos[i] = (n, d)
    return pares


def _posto(linhas):
    """Posto de uma matriz pequena, por eliminacao gaussiana em fracoes exatas.

    As matrizes de desenho sao de 0/1 e tem poucas dezenas de linhas: a conta
    exata e instantanea e nao tem tolerancia numerica para errar. Python puro
    de proposito: o numpy so existe na imagem como dependencia transitiva
    (do multiqc), e o parse nao deve depender de algo que pode sumir num
    rebuild. Com dois fatores de bloqueio (batch e individual), a checagem por
    conectividade de grafo usada antes deixa de bastar.
    """
    m = [[Fraction(x) for x in l] for l in linhas]
    posto, ncol = 0, len(m[0]) if m else 0
    for c in range(ncol):
        piv = next((r for r in range(posto, len(m)) if m[r][c] != 0), None)
        if piv is None:
            continue
        m[posto], m[piv] = m[piv], m[posto]
        for r in range(len(m)):
            if r != posto and m[r][c] != 0:
                f = m[r][c] / m[posto][c]
                m[r] = [a - f * b for a, b in zip(m[r], m[posto])]
        posto += 1
    return posto


def _matriz_desenho(bio, fatores, niveis_cond):
    """Matriz de desenho com codificacao de tratamento, como o model.matrix do R.

    `fatores` e a lista de colunas na ordem da formula (batch, individual,
    condition). Cada fator entra com nivel-1 indicadoras; a condicao usa a
    ordem `niveis_cond` (referencia primeiro), os demais ordem de codigo.
    Devolve (linhas, nomes das colunas).
    """
    nomes, cols = ["(Intercept)"], []
    for f in fatores:
        niveis = niveis_cond if f == "condition" else sorted({b[f] for b in bio.values()})
        for nv in niveis[1:]:
            nomes.append(f"{f}{nv}")
            cols.append((f, nv))
    linhas = [[1] + [1 if b[f] == nv else 0 for f, nv in cols] for b in bio.values()]
    return linhas, nomes


def deg_plan(cfg, samples):
    """Decide, no parse, se a DEG roda e com quais contrastes.

    Devolve dict: on (bool), motivo (str), contrasts [(num, den)], ids [str],
    lrt (bool), pareado (bool), reference (str), params (dict de deg_params, ou
    None com a DEG desligada) e, quando roda, batch (bool).
    """
    deg = cfg.get("deg_analysis") or {}
    if not _bool_cfg("enabled", deg.get("enabled"), False):
        return {"on": False, "motivo": "deg_analysis.enabled = false", "contrasts": [],
                "ids": [], "lrt": False, "pareado": False, "reference": "", "params": None}
    params = deg_params(cfg)

    regs = _ler_desenho(deg.get("experiment_design_path") or "")
    amostras = [r["sample"] for r in regs]
    dup = sorted({a for a in amostras if amostras.count(a) > 1})
    if dup:
        raise _deg_erro(f"amostra repetida: {', '.join(dup)}.")
    sem_fastq = sorted(set(amostras) - set(samples))
    sem_linha = sorted(set(samples) - set(amostras))
    if sem_fastq or sem_linha:
        raise _deg_erro(
            "tabela e FASTQ nao descrevem as mesmas amostras.\n"
            f"  na tabela, sem FASTQ : {', '.join(sem_fastq) or '-'}\n"
            f"  com FASTQ, sem linha : {', '.join(sem_linha) or '-'}"
        )

    pareado = "individual" in regs[0]
    # Replicas tecnicas: linhas com o mesmo biosample viram UMA amostra biologica.
    # condition, individual e batch sao atributos da amostra BIOLOGICA: as
    # contagens das replicas tecnicas sao somadas numa coluna so, que nao tem
    # como carregar dois valores de batch. Replica tecnica com batch diferente
    # da irma e recusada (se o "batch" e de sequenciamento, ele nao e o lote que
    # esta coluna descreve; ver README).
    atributos = [c for c in ("condition", "individual", "batch") if c in regs[0]]
    bio = {}
    for r in regs:
        chave = {c: r[c] for c in atributos}
        if bio.setdefault(r["biosample"], chave) != chave:
            raise _deg_erro(
                f"replicas tecnicas de {r['biosample']!r} com "
                + ", ".join(atributos) + " diferentes. Linhas com o mesmo 'biosample' "
                "precisam concordar nessas colunas."
            )
    # Batch com um nivel so e IGNORADO com aviso, nao recusado: uma constante
    # nao muda o modelo (e absorvida pelo intercepto), e recusar obrigaria a
    # apagar uma coluna que esta correta, so pouco informativa.
    usa_batch = "batch" in atributos
    if usa_batch and len({b["batch"] for b in bio.values()}) < 2:
        sys.stderr.write("[deg] AVISO: 'batch' tem um nivel so; a coluna sera ignorada.\n")
        usa_batch = False
    # Um biosample com o nome de uma unidade que NAO e dele: a coluna do
    # resultado levaria o nome de uma unidade que foi somada a outra. O R ja
    # recusava (deg_helpers.R), mas so depois do alinhamento.
    sobrepoe = sorted({r["biosample"] for r in regs}
                      & {r["sample"] for r in regs if r["biosample"] != r["sample"]})
    if sobrepoe:
        raise _deg_erro(
            "'biosample' com o mesmo nome de uma unidade de outra amostra: "
            + ", ".join(sobrepoe) + "."
        )
    n_bio = {}
    for b in bio.values():
        n_bio[b["condition"]] = n_bio.get(b["condition"], 0) + 1
    # sorted() do Python ordena por codigo de caractere, como o
    # sort(method = "radix") do deg_helpers.R. NAO trocar por ordenacao de locale.
    niveis = sorted(n_bio)
    if len(niveis) < 2:
        raise _deg_erro(f"uma unica condicao ({niveis[0]}); nao ha o que comparar.")
    if len({n.lower() for n in niveis}) != len(niveis):
        raise _deg_erro("condicoes que so diferem em maiusculas/minusculas.")

    ref = str(deg.get("reference") or "").strip()
    if not ref:
        if set(niveis) == {"case", "control"}:
            ref = "control"  # desenho legado: a referencia que o DEG.R antigo fixava
        else:
            raise _deg_erro(
                "informe deg_analysis.reference (condicao de referencia). "
                f"Condicoes na tabela: {', '.join(niveis)}."
            )
    if ref not in niveis:
        raise _deg_erro(f"a referencia {ref!r} nao esta na tabela ({', '.join(niveis)}).")
    niveis = [ref] + [n for n in niveis if n != ref]
    pares = _contrastes(deg.get("contrasts", "vs_reference"), niveis, ref)

    if pareado:
        por_ind = {}
        for b in bio.values():
            por_ind.setdefault(b["individual"], set()).add(b["condition"])
        if all(len(c) < 2 for c in por_ind.values()):
            raise _deg_erro(
                "nenhum individuo aparece em mais de uma condicao: 'individual' esta "
                "confundido com 'condition'. Se as amostras nao sao pareadas, remova a coluna."
            )

    # Posto da matriz de desenho: o que o DESeq2 vai exigir. Quando falha, diz
    # QUAL par de fatores esta confundido, em vez de "nao estimavel".
    fatores = (["batch"] if usa_batch else []) + (["individual"] if pareado else []) + ["condition"]
    linhas, nomes = _matriz_desenho(bio, fatores, niveis)
    posto = _posto(linhas)
    if posto < len(nomes):
        culpados = []
        for a, b in itertools.combinations(fatores, 2):
            l2, n2 = _matriz_desenho(bio, [a, b], niveis)
            if _posto(l2) < len(n2):
                culpados.append(f"'{a}' com '{b}'")
        raise _deg_erro(
            f"o desenho nao e estimavel (posto {posto} de {len(nomes)} coeficientes). "
            + ("Confundido: " + "; ".join(culpados) + ". " if culpados else "")
            + "Quando cada nivel de um fator cai num unico nivel do outro, o modelo "
            "nao separa os dois efeitos: corrija a tabela ou remova uma das colunas."
        )
    n_coef = posto

    min_reps = params["min_reps"]
    poucos = {c: n for c, n in n_bio.items() if n < min_reps}
    if poucos:
        motivo = (
            f"condicao(oes) com menos de {min_reps} replicas BIOLOGICAS: "
            + ", ".join(f"{c} ({n})" for c, n in sorted(poucos.items()))
            + ". Replicas tecnicas (mesmo 'biosample') contam como uma so."
        )
        sys.stderr.write(
            "[deg] AVISO: expressao diferencial DESLIGADA nesta corrida.\n"
            f"[deg] {motivo}\n"
            "[deg] A quantificacao (STAR/RSEM) roda e e entregue normalmente.\n"
        )
        return {"on": False, "motivo": motivo, "contrasts": [], "ids": [],
                "lrt": False, "pareado": pareado, "reference": ref, "params": params}

    if len(bio) - n_coef < 1:
        raise _deg_erro(
            f"sem graus de liberdade para estimar a variabilidade ({len(bio)} amostras "
            f"biologicas para {n_coef} coeficientes)."
        )

    lrt = params["lrt"] and len(niveis) >= 3
    ids = [f"{n}_vs_{d}" for n, d in pares]
    sys.stderr.write(
        f"[deg] {len(regs)} unidades, {len(bio)} amostras biologicas, condicoes "
        f"{', '.join(niveis)} (referencia {ref}), pareado={pareado}, batch={usa_batch}; "
        f"formula ~ {' + '.join(fatores)}, {n_coef} coeficientes, gl residuo {len(bio) - n_coef}; "
        f"contrastes: {', '.join(ids)}\n"
    )
    return {"on": True, "motivo": "", "contrasts": pares, "ids": ids, "lrt": lrt,
            "pareado": pareado, "batch": usa_batch, "reference": ref, "params": params}
