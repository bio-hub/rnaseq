#!/usr/bin/env bash
#
# Registra de onde vieram as ferramentas desta corrida e PARA se nao vieram da
# imagem. Chamado pela rule check_environment, que roda antes de tudo.
#
#     bash scripts/check_environment.sh <saida> <modo> <imagem> <pacotes_R>
#
#   modo      imagem | sem_imagem   (sem_imagem: executar_sem_imagem=true)
#   imagem    caminho do .sif declarado em container_image, ou "-"
#   pacotes_R lista separada por virgula, ou "-"
#
# POR QUE EXISTE: ate a v2.2.2 nenhuma regra rodava na imagem (ver common.smk,
# resolver_imagem), e isso so apareceu no DEG, horas depois do STAR e do RSEM,
# como "apeglm nao esta no ambiente". Aqui a mesma falha aparece em minutos.
#
# FORMATO DA SAIDA (formato=1). Uma linha `chave=valor` por item, sem espaco em
# volta do `=`, nesta ordem, terminando SEMPRE em `resultado=`. O portal le este
# arquivo como entregavel; mudar chave ou ordem exige subir `formato`.
#
#   formato=1
#   workflow=rnaseq
#   modo=imagem|sem_imagem
#   imagem_declarada=<container_image, ou ->
#   imagem_em_uso=<$APPTAINER_CONTAINER dentro do job, ou ->
#   STAR=<command -v>
#   rsem-calculate-expression=<command -v>
#   fastp=<command -v>
#   samtools=<command -v>
#   Rscript=<command -v>
#   R.home=<normalizePath(R.home())>
#   r_pacote.<nome>=<versao>          (zero ou mais, na ordem pedida)
#   no=<uname -n>
#   data=<date -Is>
#   resultado=OK|SEM_IMAGEM
#
# O arquivo so e escrito se a checagem passar. Em falha, o log da regra tem o
# conteudo que seria gravado e a lista de motivos, e a regra sai com status 1.

set -euo pipefail

SAIDA="${1:?uso: check_environment.sh <saida> <modo> <imagem> <pacotes_R>}"
MODO="${2:?falta modo}"
IMAGEM="${3:?falta imagem}"
PACOTES="${4:?falta pacotes_R}"

# Prefixo do ambiente dentro das imagens rnaseq-env-*.sif (conda em /opt/env).
# Conferido em ea3fc1187ef0 e 31b0ae52e2d7: os cinco binarios e o R.home()
# moram la, sem symlink para fora.
PREFIXO=/opt/env/

FERRAMENTAS=(STAR rsem-calculate-expression fastp samtools Rscript)

linhas=()
falhas=()

case "$MODO" in
    imagem|sem_imagem) ;;
    *) echo "modo invalido: $MODO" >&2; exit 2 ;;
esac

# Dentro do apptainer, APPTAINER_CONTAINER (ou SINGULARITY_CONTAINER, nos
# antigos) aponta para a imagem em uso. E a prova de que o shell desta regra
# rodou na imagem, e nao so que os binarios estao num caminho parecido.
em_uso="${APPTAINER_CONTAINER:-${SINGULARITY_CONTAINER:-}}"

linhas+=("formato=1" "workflow=rnaseq" "modo=$MODO"
         "imagem_declarada=$IMAGEM" "imagem_em_uso=${em_uso:--}")

if [ "$MODO" = imagem ]; then
    if [ -z "$em_uso" ]; then
        falhas+=("a regra NAO esta rodando dentro de um conteiner (APPTAINER_CONTAINER vazio): falta --sdm apptainer?")
    elif [ "$(readlink -f -- "$em_uso")" != "$(readlink -f -- "$IMAGEM")" ]; then
        falhas+=("imagem em uso ($em_uso) diferente da declarada ($IMAGEM)")
    fi
fi

for t in "${FERRAMENTAS[@]}"; do
    p=$(command -v "$t" 2>/dev/null || true)
    linhas+=("$t=${p:--}")
    if [ -z "$p" ]; then
        falhas+=("$t nao encontrado no PATH")
    elif [ "$MODO" = imagem ]; then
        # realpath: um symlink em /opt/env/bin que leve para fora tambem e falha.
        real=$(readlink -f -- "$p")
        case "$real" in
            "$PREFIXO"*) ;;
            *) falhas+=("$t fora de $PREFIXO: $p -> $real") ;;
        esac
    fi
done

# R.home() e versoes dos pacotes numa chamada so. Os nomes vem de lista fechada
# do Snakefile, mas sao conferidos de novo antes de virarem argumento do R.
pkgs=()
if [ "$PACOTES" != "-" ]; then
    IFS=, read -r -a pkgs <<< "$PACOTES"
    for p in "${pkgs[@]}"; do
        [[ $p =~ ^[A-Za-z][A-Za-z0-9.]{0,63}$ ]] || { echo "pacote invalido: $p" >&2; exit 2; }
    done
fi

if command -v Rscript >/dev/null 2>&1; then
    # --vanilla: nada de .Rprofile/.Renviron do home do usuario (o apptainer monta
    # o home); um R_LIBS_USER ali faria um pacote "aparecer" vindo de fora.
    saida_r=$(Rscript --vanilla -e '
        cat("R.home=", normalizePath(R.home()), "\n", sep = "")
        for (p in commandArgs(trailingOnly = TRUE)) {
            v = tryCatch({
                suppressPackageStartupMessages(loadNamespace(p))
                as.character(packageVersion(p))
            }, error = function(e) "AUSENTE")
            cat("r_pacote.", p, "=", v, "\n", sep = "")
        }' "${pkgs[@]}" 2>/dev/null) || saida_r=""
    if [ -z "$saida_r" ]; then
        linhas+=("R.home=-")
        falhas+=("Rscript nao executou")
    else
        while IFS= read -r l; do
            linhas+=("$l")
            case "$l" in
                R.home=*)
                    if [ "$MODO" = imagem ]; then
                        case "${l#R.home=}/" in
                            "$PREFIXO"*) ;;
                            *) falhas+=("R.home fora de $PREFIXO: ${l#R.home=}") ;;
                        esac
                    fi ;;
                *=AUSENTE)
                    p=${l#r_pacote.}; falhas+=("pacote R ${p%%=*} ausente") ;;
            esac
        done <<< "$saida_r"
    fi
else
    linhas+=("R.home=-")
fi

linhas+=("no=$(uname -n)" "data=$(date -Is)")

if [ "${#falhas[@]}" -gt 0 ]; then
    echo "AMBIENTE RECUSADO. O que seria gravado:"
    printf '  %s\n' "${linhas[@]}"
    echo "Motivos:"
    printf '  - %s\n' "${falhas[@]}"
    exit 1
fi

if [ "$MODO" = imagem ]; then
    linhas+=("resultado=OK")
else
    linhas+=("resultado=SEM_IMAGEM")
fi

# Escrita atomica: um ambiente.txt pela metade nao pode passar por prova.
tmp="$SAIDA.tmp.$$"
printf '%s\n' "${linhas[@]}" > "$tmp"
mv -f -- "$tmp" "$SAIDA"
printf '%s\n' "${linhas[@]}"
