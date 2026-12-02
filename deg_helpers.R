# deg_helpers.R -- funcoes puras do DEG.R: leitura e validacao do desenho,
# colapso de replicas tecnicas, montagem do modelo e dos contrastes.
#
# Separado do DEG.R para poder ser testado sem rodar o DESeq2 inteiro, e para
# que a regra de validacao fique num lugar so. O portal valida o que consegue
# no formulario; tudo o que esta aqui e a ULTIMA barreira e roda de novo, de
# proposito (mesmo principio do megazordd: confianca nao atravessa a fronteira).
#
# Toda recusa de desenho sai por recusar(): mensagem em portugues, prefixo fixo
# "ERRO DE DESENHO:" e status 2. Status 1 fica para erro inesperado do R. Assim
# quem le o log (ou o portal) distingue "o pesquisador precisa corrigir a
# tabela" de "o script quebrou".

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

DEG_STATUS_RECUSA = 2L

recusar = function(...) {
  msg = paste0(...)
  cat("ERRO DE DESENHO: ", msg, "\n", sep = "", file = stderr())
  # Em sessao interativa (testes), erro com classe propria em vez de sair do R.
  if (interactive() || isTRUE(getOption("deg.nao_sair"))) {
    stop(structure(class = c("recusa_desenho", "error", "condition"),
                   list(message = msg, call = NULL)))
  }
  quit(save = "no", status = DEG_STATUS_RECUSA)
}

avisar = function(...) {
  cat("AVISO: ", paste0(...), "\n", sep = "", file = stderr())
}

# ---------------------------------------------------------------------------
# Argumentos
# ---------------------------------------------------------------------------

# Dois modos. Posicional (legado, 6 argumentos, como o Snakefile atual chama) e
# nomeado (--chave=valor). O legado continua aceito para que um Snakefile antigo
# com um DEG.R novo nao quebre; os parametros novos so existem no modo nomeado.
DEG_DEFAULTS = list(
  design        = NA_character_,
  alpha         = "0.05",
  lfc_threshold = "1",
  lfc_mode      = "filtro",          # filtro: padj<alpha & |LFC|>=limiar | teste: H0 |LFC|<=limiar no results()
  gene_info     = "./reference/GRCh38_p14_gene_info.tsv",
  counts_dir    = "./output/counts",
  rdata         = "./output/rdata/DEG.RData",
  outdir        = NA_character_,     # default derivado do rdata
  reference     = "",                # vazio: so aceito no desenho legado case/control
  contrasts     = "vs_reference",    # vs_reference | all_pairs | num:den,num:den
  lrt           = "false",
  shrink        = "apeglm",          # none | normal | ashr | apeglm
  min_reps      = "2",               # replicas BIOLOGICAS por condicao, depois de colapsar as tecnicas
  min_count     = "10",
  strandedness  = "unstranded"       # unstranded | forward | reverse (coluna do ReadsPerGene)
)

parse_args = function(args) {
  opt = DEG_DEFAULTS
  if (length(args) > 0 && all(startsWith(args, "--"))) {
    for (a in args) {
      kv = regmatches(a, regexec("^--([a-z_]+)=(.*)$", a))[[1]]
      if (length(kv) != 3) recusar("argumento mal formado: ", a, " (use --chave=valor)")
      if (!kv[2] %in% names(DEG_DEFAULTS)) recusar("argumento desconhecido: --", kv[2])
      opt[[kv[2]]] = kv[3]
    }
  } else {
    # Legado: design alpha lfc gene_info counts_dir rdata. Reproduz a semantica
    # do DEG.R antigo: limiar DENTRO do teste (lfc_mode=teste), sem shrinkage.
    pos = c("design", "alpha", "lfc_threshold", "gene_info", "counts_dir", "rdata")
    for (i in seq_along(args)) if (i <= length(pos)) opt[[pos[i]]] = args[i]
    opt$lfc_mode = "teste"; opt$shrink = "none"
  }
  if (is.na(opt$design) || opt$design == "") recusar("caminho da tabela de desenho nao informado.")
  if (is.na(opt$outdir) || opt$outdir == "") {
    opt$outdir = file.path(dirname(dirname(opt$rdata)), "deg")
  }

  num = function(nome, min, max) {
    v = suppressWarnings(as.numeric(opt[[nome]]))
    if (is.na(v) || v < min || v > max) {
      recusar("parametro ", nome, " = '", opt[[nome]], "' fora do intervalo [", min, ", ", max, "].")
    }
    v
  }
  opt$alpha         = num("alpha", 1e-6, 0.5)
  opt$lfc_threshold = num("lfc_threshold", 0, 10)
  opt$min_count     = num("min_count", 0, 1e6)
  opt$min_reps      = num("min_reps", 2, 100)
  if (!opt$lfc_mode %in% c("filtro", "teste")) {
    recusar("lfc_mode = '", opt$lfc_mode, "' invalido. Use filtro ou teste.")
  }
  opt$lrt = tolower(opt$lrt) %in% c("true", "1", "yes", "sim")
  if (!opt$shrink %in% c("none", "normal", "ashr", "apeglm")) {
    recusar("shrink = '", opt$shrink, "' invalido. Use none, normal, ashr ou apeglm.")
  }
  if (!opt$strandedness %in% c("unstranded", "forward", "reverse")) {
    recusar("strandedness = '", opt$strandedness, "' invalido. Use unstranded, forward ou reverse.")
  }
  opt
}

# ---------------------------------------------------------------------------
# Tabela de desenho
# ---------------------------------------------------------------------------

DESIGN_COLS_OBRIGATORIAS = c("sample", "condition")
DESIGN_COLS_OPCIONAIS    = c("individual", "batch", "biosample")

# Nivel de condicao vira nome de coluna no R, parte do nome de ARQUIVO de saida e
# termo do contraste. Por isso o conjunto e mais estreito que o do portal
# (_RE_VALOR_TABELA aceita "1", "a-b", "a.b"): comeca com letra, so letras,
# digitos e sublinhado, sem "_vs_" (que e o separador do id do contraste).
RE_NIVEL = "^[A-Za-z][A-Za-z0-9_]{0,39}$"
# sample/individual/batch/biosample: o mesmo conjunto do portal.
RE_ID = "^[A-Za-z0-9][A-Za-z0-9._+-]{0,254}$"

read_design = function(path) {
  if (!file.exists(path)) recusar("tabela de desenho nao encontrada: ", path)
  # TUDO como texto. O read_csv adivinhava tipo: condition "1"/"2" virava
  # numero e o DESeq2 trataria a condicao como covariavel CONTINUA, sem erro
  # nenhum -- um teste de tendencia linear no lugar de uma comparacao de grupos.
  d = read_csv(path, col_types = cols(.default = col_character()),
               trim_ws = TRUE, na = character(), progress = FALSE,
               show_col_types = FALSE)
  names(d) = trimws(names(d))

  faltam = setdiff(DESIGN_COLS_OBRIGATORIAS, names(d))
  if (length(faltam)) recusar("a tabela precisa das colunas: ", paste(faltam, collapse = ", "), ".")
  # Coluna desconhecida e RECUSADA, nao ignorada: um "individuo" ou "paciente"
  # no lugar de "individual" faria uma analise pareada sair nao-pareada, com
  # resultado plausivel e errado.
  extras = setdiff(names(d), c(DESIGN_COLS_OBRIGATORIAS, DESIGN_COLS_OPCIONAIS))
  if (length(extras)) {
    recusar("coluna(s) desconhecida(s) na tabela: ", paste(extras, collapse = ", "),
            ". Colunas aceitas: ", paste(c(DESIGN_COLS_OBRIGATORIAS, DESIGN_COLS_OPCIONAIS), collapse = ", "), ".")
  }
  if (nrow(d) == 0) recusar("a tabela de desenho esta vazia.")

  for (col in names(d)) {
    vazios = which(d[[col]] == "")
    if (length(vazios)) {
      recusar("coluna '", col, "' vazia na(s) linha(s) ", paste(vazios + 1, collapse = ", "),
              ". Se a coluna existe, todas as linhas precisam ter valor.")
    }
  }

  dup = unique(d$sample[duplicated(d$sample)])
  if (length(dup)) recusar("amostra repetida na tabela: ", paste(dup, collapse = ", "), ".")

  for (col in intersect(c("sample", "individual", "batch", "biosample"), names(d))) {
    ruins = unique(d[[col]][!grepl(RE_ID, d[[col]])])
    if (length(ruins)) {
      recusar("valor invalido em '", col, "': ", paste(ruins, collapse = ", "),
              ". Use letras, numeros, ponto, hifen ou sublinhado.")
    }
  }
  ruins = unique(d$condition[!grepl(RE_NIVEL, d$condition) | grepl("_vs_", d$condition, fixed = TRUE)])
  if (length(ruins)) {
    recusar("nome de condicao invalido: ", paste(ruins, collapse = ", "),
            ". A condicao precisa comecar com letra e ter so letras, numeros e sublinhado ",
            "(sem hifen, ponto, espaco ou '_vs_'), ate 40 caracteres. Ex.: controle, tratado_24h.")
  }
  # Maiusculas/minusculas: "Controle" e "controle" seriam dois grupos no R.
  # Quase sempre e erro de digitacao; recusar e mais barato que explicar depois.
  lw = tolower(unique(d$condition))
  if (anyDuplicated(lw)) {
    colide = unique(d$condition[tolower(d$condition) %in% lw[duplicated(lw)]])
    recusar("condicoes que so diferem em maiusculas/minusculas: ", paste(colide, collapse = ", "), ".")
  }
  as.data.frame(d)
}

# ---------------------------------------------------------------------------
# Replicas tecnicas
# ---------------------------------------------------------------------------

# Uma linha da tabela = uma unidade sequenciada (um par de FASTQ). Linhas com o
# mesmo `biosample` sao replicas TECNICAS da mesma amostra biologica e serao
# somadas (DESeq2::collapseReplicates). Sem a coluna, cada linha e a propria
# amostra biologica (comportamento antigo).
#
# Uma replica tecnica precisa concordar com as irmas em condition e individual:
# se nao concorda, ou o biosample esta errado ou a condicao esta -- e somar
# fundiria dois grupos numa amostra so. Recusa.
biological_table = function(d) {
  if (!"biosample" %in% names(d)) d$biosample = d$sample
  # batch tambem e atributo da amostra BIOLOGICA: as contagens das replicas
  # tecnicas sao somadas numa coluna so, que nao carrega dois batches.
  cols = intersect(c("condition", "individual", "batch"), names(d))
  conflito = d %>%
    group_by(biosample) %>%
    summarise(across(all_of(cols), ~ n_distinct(.x)), .groups = "drop") %>%
    filter(if_any(all_of(cols), ~ .x > 1))
  if (nrow(conflito)) {
    recusar("replicas tecnicas da mesma amostra biologica com condicao, individuo ou batch diferentes: ",
            paste(conflito$biosample, collapse = ", "),
            ". Linhas com o mesmo 'biosample' precisam concordar em: ",
            paste(cols, collapse = ", "), ".")
  }
  # Um biosample com o mesmo nome de uma unidade que nao e dele confunde o leitor
  # do resultado (a coluna do resultado se chama como uma unidade que foi somada
  # a outra). Barato de evitar.
  bio = d %>% distinct(biosample, across(all_of(cols)))
  sobrepoe = intersect(bio$biosample, d$sample[d$biosample != d$sample])
  if (length(sobrepoe)) {
    recusar("'biosample' com o mesmo nome de uma unidade de outra amostra: ",
            paste(sobrepoe, collapse = ", "), ".")
  }
  list(units = d, bio = as.data.frame(bio))
}

# ---------------------------------------------------------------------------
# Modelo
# ---------------------------------------------------------------------------

# Escolhe a referencia. Regra: explicita SEMPRE, exceto no desenho legado
# {case, control}, em que control e a referencia que o DEG.R antigo fixava.
# Nao ha default alfabetico: com "tratado" e "controle", a ordem alfabetica
# acerta por sorte; com "basal" e "tratado", tambem; com "KO" e "WT", erra o
# sinal de todo log2FoldChange sem nenhum aviso.
choose_reference = function(levels_present, reference) {
  if (nzchar(reference)) {
    if (!reference %in% levels_present) {
      recusar("a referencia '", reference, "' nao e uma das condicoes da tabela (",
              paste(levels_present, collapse = ", "), ").")
    }
    return(reference)
  }
  if (setequal(levels_present, c("case", "control"))) return("control")
  recusar("informe a condicao de referencia (deg_analysis.reference). Condicoes na tabela: ",
          paste(levels_present, collapse = ", "), ".")
}

# Valida o desenho biologico e devolve colData + formula. E aqui que mora a
# checagem de posto: o DESeq2 tambem recusa matriz deficiente, mas com
# "the model matrix is not full rank", que o pesquisador nao tem como traduzir
# em "seu individuo esta confundido com a condicao".
build_model = function(bio, reference, min_reps = 2) {
  # method = "radix": ordem de bytes (locale C), igual ao sorted() do Python no
  # common.smk. Com o locale pt_BR, sort() poe "mut" antes de "WT"; com C, depois.
  # Se as duas pontas ordenassem diferente, os ids de contraste calculados no
  # parse nao bateriam com os arquivos que o R escreve.
  levels_present = sort(unique(bio$condition), method = "radix")
  if (length(levels_present) < 2) {
    recusar("a tabela tem uma unica condicao (", levels_present, "); nao ha o que comparar.")
  }
  ref = choose_reference(levels_present, reference)

  n_por_grupo = table(bio$condition)
  # Minimo de replicas BIOLOGICAS (2, configuravel): abaixo disso nao ha como
  # estimar a variabilidade do grupo. O common.smk aplica a mesma regra no parse e
  # DESLIGA a DEG em vez de deixar a corrida chegar aqui; isto e a ultima barreira.
  poucos = names(n_por_grupo)[n_por_grupo < min_reps]
  if (length(poucos)) {
    recusar("condicao(oes) com menos de ", min_reps, " replicas BIOLOGICAS: ",
            paste(sprintf("%s (%d)", poucos, n_por_grupo[poucos]), collapse = ", "),
            ". Replicas tecnicas (mesmo 'biosample') contam como uma so.")
  }
  if (any(n_por_grupo < 3)) {
    avisar("condicao(oes) com 2 replicas biologicas: ",
           paste(names(n_por_grupo)[n_por_grupo < 3], collapse = ", "),
           ". Roda, mas o poder para detectar diferenca e baixo.")
  }

  coldata = bio
  rownames(coldata) = coldata$biosample
  coldata$condition = relevel(factor(coldata$condition, levels = levels_present), ref = ref)

  pareado = "individual" %in% names(coldata)
  if (pareado) {
    # Nivel de individuo vira nome de coeficiente; o portal aceita "1", "P-01",
    # "a.b". Recodifica para ind1..indN (injetivo por construcao) e guarda o
    # original para o relatorio.
    coldata$individual_original = coldata$individual
    coldata$individual = factor(paste0("ind", as.integer(factor(coldata$individual))))

    so_um = coldata %>% group_by(individual_original) %>%
      summarise(k = n_distinct(condition), .groups = "drop") %>% filter(k < 2)
    if (nrow(so_um) == n_distinct(coldata$individual_original)) {
      recusar("nenhum individuo aparece em mais de uma condicao: 'individual' esta totalmente ",
              "confundido com 'condition' e o desenho pareado nao tem como separar os dois. ",
              "Se as amostras nao sao pareadas, remova a coluna 'individual'.")
    }
    if (nrow(so_um)) {
      avisar(nrow(so_um), " individuo(s) aparecem numa so condicao (",
             paste(so_um$individual_original, collapse = ", "),
             "). Eles nao contribuem para nenhum contraste no modelo pareado.")
    }
  }

  # batch: covariavel aditiva (lote de diferenciacao, de extracao, de
  # biblioteca). Um nivel so e IGNORADO com aviso: a constante e absorvida pelo
  # intercepto e nao muda nada; recusar obrigaria a apagar uma coluna correta.
  usa_batch = "batch" %in% names(coldata)
  if (usa_batch && n_distinct(coldata$batch) < 2) {
    avisar("'batch' tem um nivel so; a coluna sera ignorada.")
    usa_batch = FALSE
  }
  if (usa_batch) {
    coldata$batch_original = coldata$batch
    coldata$batch = factor(paste0("lote", as.integer(factor(coldata$batch))))
  }
  fatores = c(if (usa_batch) "batch", if (pareado) "individual", "condition")
  formula = as.formula(paste("~", paste(fatores, collapse = " + ")))

  mm = model.matrix(formula, data = coldata)
  posto = qr(mm)$rank
  if (posto < ncol(mm)) {
    # Diz QUAL par de fatores esta confundido, em vez de so "nao estimavel".
    culpados = character(0)
    pares = if (length(fatores) >= 2) utils::combn(fatores, 2, simplify = FALSE) else list()
    for (par in pares) {
      m2 = model.matrix(as.formula(paste("~", paste(par, collapse = " + "))), data = coldata)
      if (qr(m2)$rank < ncol(m2)) culpados = c(culpados, paste0("'", par[1], "' com '", par[2], "'"))
    }
    recusar("o desenho nao e estimavel (posto ", posto, " de ", ncol(mm), " coeficientes). ",
            if (length(culpados)) paste0("Confundido: ", paste(culpados, collapse = "; "), ". ") else "",
            "Quando cada nivel de um fator cai num unico nivel do outro, o modelo nao separa ",
            "os dois efeitos: corrija a tabela ou remova uma das colunas.")
  }
  gl_resid = nrow(mm) - posto
  if (gl_resid < 1) {
    recusar("o desenho nao deixa graus de liberdade para estimar a variabilidade ",
            "(", nrow(mm), " amostras biologicas para ", posto, " coeficientes). ",
            "Faltam replicas biologicas.")
  }
  list(coldata = coldata, formula = formula, reference = ref, pareado = pareado,
       batch = usa_batch, fatores = fatores,
       gl_residuo = gl_resid, levels = levels(coldata$condition))
}

# ---------------------------------------------------------------------------
# Contrastes
# ---------------------------------------------------------------------------

# Devolve data.frame (id, numerator, denominator). O id e o nome dos arquivos:
# <numerador>_vs_<denominador>. Levels nao contem "_vs_", entao o id e
# inequivoco.
build_contrasts = function(spec, levels, reference) {
  spec = trimws(spec)
  if (spec == "vs_reference") {
    num = setdiff(levels, reference)
    pares = data.frame(numerator = num, denominator = reference)
  } else if (spec == "all_pairs") {
    # Ordem estavel: referencia primeiro, depois a ordem dos niveis. Em cada par
    # o denominador e o nivel que vem antes (referencia sempre no denominador).
    cmb = utils::combn(levels, 2)
    pares = data.frame(numerator = cmb[2, ], denominator = cmb[1, ])
  } else {
    itens = trimws(strsplit(spec, ",", fixed = TRUE)[[1]])
    partes = strsplit(itens, ":", fixed = TRUE)
    if (!length(itens) || any(lengths(partes) != 2)) {
      recusar("contrastes mal formados: '", spec, "'. Use vs_reference, all_pairs ou ",
              "uma lista numerador:denominador separada por virgula (ex.: tratA:controle,tratB:controle).")
    }
    pares = data.frame(numerator = vapply(partes, `[`, "", 1),
                       denominator = vapply(partes, `[`, "", 2))
    desconhecidos = setdiff(c(pares$numerator, pares$denominator), levels)
    if (length(desconhecidos)) {
      recusar("contraste com condicao que nao existe na tabela: ",
              paste(unique(desconhecidos), collapse = ", "),
              ". Condicoes presentes: ", paste(levels, collapse = ", "), ".")
    }
    if (any(pares$numerator == pares$denominator)) {
      recusar("contraste de uma condicao com ela mesma.")
    }
    chave = apply(pares, 1, function(p) paste(sort(p), collapse = "|"))
    if (anyDuplicated(chave)) {
      recusar("contraste repetido (A:B e B:A sao o mesmo teste com o sinal trocado).")
    }
  }
  pares$id = paste0(pares$numerator, "_vs_", pares$denominator)
  # O id e nome de arquivo. Proibir "_vs_" dentro do nivel nao basta, porque
  # "_vs_" se sobrepoe a si mesmo: a_vs:b e a:vs_b dao os dois "a_vs_vs_b".
  # Vale para os tres modos; o common.smk faz a mesma checagem no parse.
  dup = which(duplicated(pares$id))
  if (length(dup)) {
    i = dup[1]; j = match(pares$id[i], pares$id)
    recusar("os contrastes ", pares$numerator[j], ":", pares$denominator[j], " e ",
            pares$numerator[i], ":", pares$denominator[i],
            " gerariam o mesmo nome de arquivo (", pares$id[i], "). ",
            "Renomeie uma das condicoes (evite comecar com 'vs_' ou terminar com '_vs').")
  }
  pares[, c("id", "numerator", "denominator")]
}

# ---------------------------------------------------------------------------
# Contagens
# ---------------------------------------------------------------------------

# Coluna do ReadsPerGene.out.tab do STAR: 2 = nao-stranded, 3 = fita 1 (forward),
# 4 = fita 2 (reverse; o caso do Illumina Stranded/TruSeq Stranded). O DEG.R
# antigo usava sempre a 2.
STRAND_COL = c(unstranded = 2L, forward = 3L, reverse = 4L)

read_star_counts = function(counts_dir, samples, strandedness) {
  col = STRAND_COL[[strandedness]]
  arquivos = file.path(counts_dir, paste0(samples, "_ReadsPerGene.out.tab"))
  ausentes = samples[!file.exists(arquivos)]
  presentes_dir = sub("_ReadsPerGene\\.out\\.tab$", "",
                      list.files(counts_dir, pattern = "_ReadsPerGene\\.out\\.tab$"))
  sobrando = setdiff(presentes_dir, samples)
  if (length(ausentes) || length(sobrando)) {
    recusar("tabela de desenho e contagens nao descrevem as mesmas amostras.\n",
            "  na tabela, sem contagem : ", paste(ausentes, collapse = ", "), "\n",
            "  com contagem, sem linha : ", paste(sobrando, collapse = ", "))
  }
  lst = lapply(seq_along(samples), function(i) {
    x = data.table::fread(arquivos[i], skip = 4, header = FALSE)
    if (ncol(x) < 4) recusar("arquivo de contagem com formato inesperado: ", basename(arquivos[i]))
    v = as.integer(x[[col]]); names(v) = x[[1]]
    v
  })
  genes = names(lst[[1]])
  for (i in seq_along(lst)) {
    if (!identical(names(lst[[i]]), genes)) {
      recusar("as contagens nao tem os mesmos genes na mesma ordem (", samples[i],
              "). As amostras foram quantificadas com referencias diferentes?")
    }
  }
  m = do.call(cbind, lst)
  dimnames(m) = list(genes, samples)

  # Sanidade da fita: as colunas 3 e 4 somadas dizem se a biblioteca e
  # stranded. Biblioteca stranded contada como unstranded nao quebra nada,
  # mas soma leitura antissenso de genes sobrepostos; o contrario (fita errada)
  # zera quase tudo. So avisa -- a decisao e de quem conhece o kit.
  fita = vapply(arquivos, function(a) {
    x = data.table::fread(a, skip = 4, header = FALSE)
    c(sum(as.numeric(x[[3]])), sum(as.numeric(x[[4]])))
  }, numeric(2))
  razao = median(pmax(fita[1, ], fita[2, ]) / pmax(pmin(fita[1, ], fita[2, ]), 1))
  provavel = if (razao < 2) "unstranded" else if (median(fita[2, ] > fita[1, ]) >= 0.5) "reverse" else "forward"
  cat(sprintf("fita: razao mediana col3/col4 = %.1f -> biblioteca provavelmente '%s'; usando '%s'\n",
              razao, provavel, strandedness))
  if (provavel != strandedness && !(strandedness == "unstranded" && razao < 2)) {
    avisar("strandedness = '", strandedness, "', mas as contagens parecem de biblioteca '",
           provavel, "'. Confira o kit de preparo.")
  }
  m
}
