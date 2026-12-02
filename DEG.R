# DEG.R -- expressao diferencial (DESeq2) + enriquecimento Reactome por contraste.
#
# Uso (nomeado, recomendado):
#   Rscript DEG.R --design=exp_design.csv --counts_dir=counts --gene_info=gene_info.tsv \
#                 --rdata=rdata/DEG.RData --outdir=deg --alpha=0.05 --lfc_threshold=0 \
#                 --reference=controle --contrasts=vs_reference --lrt=false \
#                 --shrink=normal --min_count=10 --strandedness=unstranded
# Uso (legado, o que o Snakefile atual chama):
#   Rscript DEG.R design alpha lfc_threshold gene_info counts_dir rdata
#
# Tabela de desenho (CSV, uma linha por unidade sequenciada = um par de FASTQ):
#   sample      obrigatoria  nome da unidade (o prefixo do _1.fastq.gz)
#   condition   obrigatoria  grupo experimental
#   individual  opcional     doador/paciente/bloco; presente => ~ individual + condition
#   batch       opcional     lote (diferenciacao, extracao, biblioteca); covariavel aditiva:
#                            ~ batch [+ individual] + condition
#   biosample   opcional     amostra biologica; linhas com o mesmo valor sao replicas
#                            tecnicas e sao SOMADAS antes do teste
#
# Saidas em --outdir (nomes previsiveis, um conjunto por contraste):
#   contrasts.tsv                     manifesto: um contraste por linha + contagens de DEGs
#   design_used.tsv                   desenho biologico efetivo (apos colapso)
#   normalized_counts.tsv             contagens normalizadas por amostra biologica
#   <num>_vs_<den>.deg.tsv            tabela completa de genes testados
#   <num>_vs_<den>.reactome.tsv       enriquecimento Reactome dos DEGs (pode ter 0 linhas)
#   LRT_condition.tsv                 so com --lrt=true (teste omnibus entre todas as condicoes)
#   run_info.txt                      parametros + sessionInfo()
# e o --rdata (DEG.RData), mantido por compatibilidade com o entregavel antigo.
#
# Exit status: 0 ok; 2 desenho recusado ("ERRO DE DESENHO:" no stderr); 1 erro inesperado.

script_dir = local({
  f = sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f[1])) else "."
})
source(file.path(script_dir, "deg_helpers.R"))

suppressPackageStartupMessages({
  library(DESeq2)
})

opt = parse_args(commandArgs(trailingOnly = TRUE))
cat("DEG.R iniciado ", format(Sys.time()), "\n", sep = "")

# Pacote do shrinkage ANTES de qualquer conta. O parse do Snakemake nao tem
# como conferir isto (roda fora da imagem); aqui custa um segundo, e no laco
# dos contrastes custava o DESeq() inteiro.
if (!opt$shrink %in% c("none", "normal") && !requireNamespace(opt$shrink, quietly = TRUE)) {
  recusar("shrink = '", opt$shrink, "' pedido, mas o pacote nao esta no ambiente.")
}

# deg/ contem SO o que esta execucao escreve. Um work_dir reaproveitado podia
# ter tabelas de outro conjunto de contrastes, que o export entregava junto e
# a conferencia acusava como DIVERGE. Apaga so os nomes que este script
# produz (*.tsv, run_info.txt) e o aviso de DEG desligada.
if (dir.exists(opt$outdir)) {
  velhos = c(list.files(opt$outdir, pattern = "\\.tsv$", full.names = TRUE),
             file.path(opt$outdir, c("run_info.txt", "DEG_DESLIGADA.txt")))
  velhos = velhos[file.exists(velhos)]
  if (length(velhos)) {
    cat("removendo ", length(velhos), " arquivo(s) de execucao anterior em ", opt$outdir, "\n", sep = "")
    unlink(velhos)
  }
}

# --- 1. desenho -------------------------------------------------------------
design_units = read_design(opt$design)
tb = biological_table(design_units)
model = build_model(tb$bio, opt$reference, opt$min_reps)
contrasts = build_contrasts(opt$contrasts, model$levels, model$reference)

if (opt$lrt && length(model$levels) < 3) {
  avisar("lrt=true com 2 condicoes: o LRT equivale ao Wald do unico contraste; ignorado.")
  opt$lrt = FALSE
}

cat(sprintf("unidades: %d | amostras biologicas: %d | condicoes: %s | referencia: %s | pareado: %s | batch: %s | formula: %s | gl residuo: %d\n",
            nrow(tb$units), nrow(tb$bio), paste(model$levels, collapse = ","),
            model$reference, model$pareado, model$batch, deparse(model$formula), model$gl_residuo))
cat("contrastes: ", paste(contrasts$id, collapse = ", "), "\n", sep = "")

# --- 2. contagens + colapso de replicas tecnicas ----------------------------
# Toda validacao de desenho acontece ANTES de ler contagens: o que e recusavel
# so pela tabela sai em segundos, nao depois de ler N arquivos.
raw_units = read_star_counts(opt$counts_dir, tb$units$sample, opt$strandedness)

coldata_units = tb$units
rownames(coldata_units) = coldata_units$sample
dds_units = DESeqDataSetFromMatrix(raw_units, colData = coldata_units, design = ~ 1)
# collapseReplicates SOMA as contagens por biosample. Somar (e nao tirar media)
# e o que mantem a distribuicao binomial negativa: a soma de contagens de
# replicas tecnicas e uma contagem com profundidade maior.
dds_bio = collapseReplicates(dds_units, groupby = factor(coldata_units$biosample),
                             run = coldata_units$sample)
counts_bio = counts(dds_bio)[, rownames(model$coldata), drop = FALSE]
stopifnot(sum(counts_bio) == sum(raw_units))  # colapso nao pode criar nem perder leitura

dds = DESeqDataSetFromMatrix(counts_bio, colData = model$coldata, design = model$formula)
# unidades que foram somadas em cada amostra biologica, para o relatorio
dds$units = vapply(split(coldata_units$sample, coldata_units$biosample)[colnames(dds)],
                   paste, "", collapse = ";")

# --- 3. filtro de baixa contagem --------------------------------------------
# Gene precisa de >= min_count leituras em pelo menos tantas amostras BIOLOGICAS
# quanto o menor grupo (vinheta do DESeq2). Contado depois do colapso: com
# replicas tecnicas, o menor grupo em unidades e maior que em amostras.
smallest_group = min(table(model$coldata$condition))
keep = rowSums(counts(dds) >= opt$min_count) >= smallest_group
cat(sprintf("genes: %d no total, %d passam o filtro (>= %g leituras em >= %d amostras)\n",
            nrow(dds), sum(keep), opt$min_count, smallest_group))
if (sum(keep) < 100) {
  recusar("so ", sum(keep), " genes passam o filtro de contagem. Confira a fita (strandedness) ",
          "e se as contagens sao do organismo esperado.")
}
dds = dds[keep, ]

# --- 4. ajuste --------------------------------------------------------------
dds = DESeq(dds, quiet = TRUE)

# Um DESeqDataSet por denominador, para o apeglm (ver o laco dos contrastes).
cache_ref = list()
dds_por_referencia = function(ref) {
  if (ref == model$reference) return(dds)
  if (is.null(cache_ref[[ref]])) {
    d = dds
    d$condition = relevel(d$condition, ref = ref)
    cache_ref[[ref]] <<- nbinomWaldTest(d, quiet = TRUE)
  }
  cache_ref[[ref]]
}

dds_lrt = NULL
if (opt$lrt) {
  # Reduzido = tudo menos a condicao (batch e individual continuam).
  bloqueio = setdiff(model$fatores, "condition")
  reduced = if (length(bloqueio)) as.formula(paste("~", paste(bloqueio, collapse = " + "))) else ~ 1
  dds_lrt = DESeq(dds, test = "LRT", reduced = reduced, quiet = TRUE)
}

# --- 5. anotacao ------------------------------------------------------------
gene_info = readr::read_tsv(opt$gene_info, col_types = readr::cols(.default = "c"),
                            show_col_types = FALSE, progress = FALSE)
# O gene_info do NCBI tem simbolos repetidos (17 no GRCh38_hg38chr, HBD entre
# eles). O left_join antigo DUPLICAVA a linha do gene na tabela de DEGs. Simbolo
# ambiguo fica sem Entrez em vez de ganhar um escolhido ao acaso.
ambiguos = unique(gene_info$gene_symbol[duplicated(gene_info$gene_symbol)])
gene_map = gene_info |>
  dplyr::filter(!gene_symbol %in% ambiguos) |>
  dplyr::select(gene_symbol, entrez_id = gene_id)
if (length(ambiguos)) {
  cat("simbolos ambiguos no gene_info (sem Entrez): ", length(ambiguos), "\n", sep = "")
}

annotate = function(res) {
  as.data.frame(res) |>
    tibble::rownames_to_column("gene_symbol") |>
    dplyr::left_join(gene_map, by = "gene_symbol", relationship = "many-to-one")
}

REACTOME_COLS = c("ID", "Description", "GeneRatio", "BgRatio", "pvalue",
                  "p.adjust", "qvalue", "geneID", "Count")

run_reactome = function(sig_entrez, universe_entrez) {
  vazio = as.data.frame(setNames(replicate(length(REACTOME_COLS), character(0), simplify = FALSE),
                                 REACTOME_COLS))
  sig_entrez = unique(stats::na.omit(sig_entrez))
  if (length(sig_entrez) < 5) return(vazio)
  # universe = genes TESTADOS. Sem ele (DEG.R antigo) o fundo e o genoma todo,
  # e qualquer via de genes expressos no tecido parece "enriquecida".
  er = ReactomePA::enrichPathway(gene = sig_entrez,
                                 universe = unique(stats::na.omit(universe_entrez)),
                                 pvalueCutoff = opt$alpha, pAdjustMethod = "BH",
                                 readable = TRUE)
  if (is.null(er)) return(vazio)
  df = as.data.frame(er)
  if (!nrow(df)) return(vazio)
  df[, intersect(REACTOME_COLS, names(df)), drop = FALSE]
}

# --- 6. contrastes ----------------------------------------------------------
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
write_tab = function(df, nome) {
  readr::write_tsv(df, file.path(opt$outdir, nome), na = "NA")
}

results_list = list()
manifest = contrasts
manifest[c("genes_testados", "deg_up", "deg_down", "vias_reactome")] = NA_integer_

for (i in seq_len(nrow(contrasts))) {
  ct = contrasts[i, ]
  # lfc_mode = filtro (padrao): teste de H0 LFC = 0 e, depois, |LFC| >= limiar.
  #   E o que a maioria dos artigos chama de "padj < 0,05 e |log2FC| >= 1". O padj
  #   deixa de ser exatamente o FDR do subconjunto filtrado (o filtro e posterior
  #   ao BH), o que e aceito na pratica mas vale registrar.
  # lfc_mode = teste: limiar DENTRO do teste (H0 |LFC| <= limiar). O padj e o FDR
  #   de "o efeito passa do limiar". Muito mais conservador com n pequeno.
  lfc_no_teste = if (opt$lfc_mode == "teste") opt$lfc_threshold else 0
  res = results(dds, contrast = c("condition", ct$numerator, ct$denominator),
                alpha = opt$alpha, lfcThreshold = lfc_no_teste)
  tab = annotate(res)

  if (opt$shrink != "none") {
    # LFC encolhido e para ORDENAR e VISUALIZAR; o teste (pvalue/padj) continua
    # sendo o do results(). apeglm so aceita coef, nao contraste arbitrario.
    shr = if (opt$shrink == "apeglm") {
      # apeglm so encolhe COEFICIENTE, nao contraste. Para tratB_vs_tratA com
      # ctrl de referencia, o coeficiente nao existe: refaz o teste de Wald com
      # o denominador como referencia (relevel + nbinomWaldTest). As dispersoes
      # nao mudam -- o espaco do modelo e o mesmo, so a parametrizacao muda --,
      # entao o refit e barato e da o mesmo MLE do contraste.
      d = dds_por_referencia(ct$denominator)
      lfcShrink(d, coef = paste0("condition_", ct$numerator, "_vs_", ct$denominator),
                type = "apeglm", quiet = TRUE)
    } else {
      lfcShrink(dds, contrast = c("condition", ct$numerator, ct$denominator),
                type = opt$shrink, quiet = TRUE)
    }
    tab$log2FoldChange_shrunk = shr[tab$gene_symbol, "log2FoldChange"]
  }

  # O filtro de |LFC| usa o MLE (coluna log2FoldChange), o mesmo do teste, e
  # nao o encolhido: o encolhido e para ordenar e para grafico.
  tab$significant = !is.na(tab$padj) & tab$padj < opt$alpha
  if (opt$lfc_mode == "filtro") {
    tab$significant = tab$significant & abs(tab$log2FoldChange) >= opt$lfc_threshold
  }
  tab$direction = ifelse(tab$significant, ifelse(tab$log2FoldChange > 0, "up", "down"), "ns")
  tab = tab[order(tab$padj, tab$pvalue, na.last = TRUE), ]
  write_tab(tab, paste0(ct$id, ".deg.tsv"))

  testados = tab$entrez_id[!is.na(tab$padj)]
  react = run_reactome(tab$entrez_id[tab$significant], testados)
  write_tab(react, paste0(ct$id, ".reactome.tsv"))

  manifest$genes_testados[i] = sum(!is.na(tab$padj))
  manifest$deg_up[i] = sum(tab$direction == "up")
  manifest$deg_down[i] = sum(tab$direction == "down")
  manifest$vias_reactome[i] = nrow(react)
  results_list[[ct$id]] = list(results = res, table = tab, reactome = react)
  cat(sprintf("  %-40s testados %6d | up %5d | down %5d | vias %4d\n", ct$id,
              manifest$genes_testados[i], manifest$deg_up[i], manifest$deg_down[i],
              manifest$vias_reactome[i]))
}

lrt_table = NULL
if (opt$lrt) {
  # Teste omnibus: "o gene muda entre QUALQUER das condicoes?". Nao tem log2FC
  # unico (a coluna log2FoldChange do DESeq2 aqui e de um coeficiente so e nao
  # deve ser lida). Usa-se para triagem, nao para direcao.
  lrt_table = annotate(results(dds_lrt, alpha = opt$alpha))
  lrt_table = lrt_table[order(lrt_table$padj, na.last = TRUE),
                        c("gene_symbol", "entrez_id", "baseMean", "stat", "pvalue", "padj")]
  write_tab(lrt_table, "LRT_condition.tsv")
  cat(sprintf("  LRT_condition: %d genes com padj < %g\n",
              sum(lrt_table$padj < opt$alpha, na.rm = TRUE), opt$alpha))
}

write_tab(manifest, "contrasts.tsv")
design_used = as.data.frame(colData(dds))[, intersect(
  c("biosample", "condition", "individual_original", "individual", "batch_original", "batch",
    "units", "sizeFactor"),
  names(colData(dds)))]
write_tab(design_used, "design_used.tsv")
write_tab(tibble::rownames_to_column(as.data.frame(counts(dds, normalized = TRUE)), "gene_symbol"),
          "normalized_counts.tsv")

# --- 7. RData e procedencia -------------------------------------------------
# Objetos com nome estavel, em vez do save.image() antigo (que salvava o que
# estivesse no ambiente). dds_degs/dds_reactome continuam existindo no caso de
# contraste unico, para quem ja le o DEG.RData antigo.
if (nrow(contrasts) == 1) {
  dds_degs = results_list[[1]]$table
  dds_reactome = results_list[[1]]$reactome
} else {
  dds_degs = NULL; dds_reactome = NULL
}
dir.create(dirname(opt$rdata), recursive = TRUE, showWarnings = FALSE)
save(dds, dds_lrt, results_list, lrt_table, manifest, contrasts, design_units,
     dds_degs, dds_reactome, opt, file = opt$rdata)

writeLines(c(
  paste0("data: ", format(Sys.time())),
  paste0("formula: ", deparse(model$formula)),
  paste0("referencia: ", model$reference),
  paste0("parametros: ", paste(names(opt), unlist(lapply(opt, as.character)), sep = "=", collapse = " ")),
  "", capture.output(sessionInfo())
), file.path(opt$outdir, "run_info.txt"))

cat("DEG.R concluido ", format(Sys.time()), "\n", sep = "")
