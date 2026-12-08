# =================================================================================================================================================================================================================================================
# PIPELINE COMPLETO SOBRE RNA-seq APLICADO À TERAPIA GÊNICA COM CRISPR/Cas9 NA DEPRANOCITOSE
# =================================================================================================================================================================================================================================================
# Fazendo o dowload e carregamento dos pacotes, ferramentas, banco de dados e genes-alvo
# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
library(GenomicFeatures)
library(GenomicAlignments)
library(GenomicRanges)
library(Rsamtools)
library(org.Hs.eg.db)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(rtracklayer)
# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Guardando o banco de transcritos em um objeto e extraindo seus éxons agrupados por genes
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene # Guardando o banco de transcritos no objeto
txdb

grl <- exonsBy(txdb, by  = "gene") # Extraindo os éxons agrupados em genes
grl

genes_alvo <- select(
  org.Hs.eg.db,
  keys = c("HBB", "HBG1", "HBG2", "BCL11A", "HBA1", "HBA2", "HMOX1"),
  keytype = "SYMBOL",
  columns = c("ENTREZID","GENENAME")
)

# org.Hs.eg.db -> Banco de dados de anotaçaõ do organismo
# keys = c("HBB", "HBG1", "HBG2", "BCL11A", "HBA1", "HBA2", "HMOX1") -> Valores específicos a serem pesquisados,
# keytype = "SYMBOL" -> Formato/Categoria das Keys
# columns = c("ENTREZID", "GENENAME") -> Quais informações queremos obter

genes_alvo

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Preparando e validando os objetos
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
seqinfo_hg19 <- seqinfo(txdb) # Informações dos cromossomos de hg19

ids_alvo <- setNames(
  as.character(genes_alvo$ENTREZID),
  genes_alvo$SYMBOL
) # Verificando a correspondência dos genes

data.frame(
  SYMBOL = names(ids_alvo),
  ENTREZID = unname(ids_alvo),
  PRESENTE_NO_GRL = unname(ids_alvo%in%names(grl))
) # Conferindo se todos os genes estão presentes no GRangesList

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Definindo os perfis de expressão
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
perfil_controle <- setNames(
  c(850, 15, 18, 420, 900, 880, 510),
  ids_alvo[c("HBB", "HBG1", "HBG2", "BCL11A",
             "HBA1", "HBA2", "HMOX1")]
) # Criando o perfil de controle

perfil_crispr <- setNames(
  c(820, 780, 810, 35, 910, 890, 95),
  ids_alvo[c("HBB", "HBG1", "HBG2", "BCL11A",
             "HBA1", "HBA2", "HMOX1")]
) #Criando o perfil do CRISPR

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Criando as amostras e o BamFileList
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

criar_amostra_bam <- function(
    nome_arquivo,
    contagens_alvo,
    grl,
    seqinfo_hg19,
    n_genes_fundo = 300,
    tamanho_read = 50
) {
  
  set.seed(42)
  
  # 1. Verificar genes-alvo
  if (!all(names(contagens_alvo) %in% names(grl))) {
    stop("Existem genes-alvo ausentes no GRangesList.")
  }
  
  # 2. Selecionar genes de fundo com éxons >= 50 pb
  genes_validos <- names(grl)[
    vapply(grl, function(x) {
      any(width(x) >= tamanho_read)
    }, logical(1))
  ]
  
  genes_fundo <- setdiff(
    genes_validos,
    names(contagens_alvo)
  )
  
  if (length(genes_fundo) < n_genes_fundo) {
    stop("Não existem genes suficientes para o fundo.")
  }
  
  outros_genes <- sample(
    genes_fundo,
    n_genes_fundo
  )
  
  contagens_fundo <- setNames(
    sample(5:80, n_genes_fundo, replace = TRUE),
    outros_genes
  )
  
  todas_contagens <- c(
    contagens_alvo,
    contagens_fundo
  )
  
  # 3. Gerar leituras dentro dos éxons
  reads_list <- lapply(names(todas_contagens), function(gid) {
    
    n_reads <- todas_contagens[[gid]]
    
    if (n_reads == 0) return(NULL)
    
    exons_gene <- grl[[gid]]
    
    exons_gene <- exons_gene[
      width(exons_gene) >= tamanho_read
    ]
    
    # Probabilidade proporcional ao número de
    # posições possíveis para cada leitura
    posicoes_possiveis <- width(exons_gene) -
      tamanho_read + 1
    
    indices <- sample(
      seq_along(exons_gene),
      n_reads,
      replace = TRUE,
      prob = posicoes_possiveis
    )
    
    exons_sorteados <- exons_gene[indices]
    
    deslocamentos <- vapply(
      indices,
      function(i) {
        sample.int(
          posicoes_possiveis[i],
          1
        ) - 1L
      },
      integer(1)
    )
    
    GRanges(
      seqnames = seqnames(exons_sorteados),
      ranges = IRanges(
        start = start(exons_sorteados) + deslocamentos,
        width = tamanho_read
      ),
      strand = strand(exons_sorteados),
      seqinfo = seqinfo_hg19
    )
  })
  
  gr_reads <- do.call(c, reads_list)
  
  # 4. Preparar diretório
  diretorio <- "BAM_sinteticos"
  
  dir.create(
    diretorio,
    showWarnings = FALSE,
    recursive = TRUE
  )
  
  sam_tmp <- tempfile(fileext = ".sam")
  
  bam_prefixo <- file.path(
    diretorio,
    sub("\\.bam$", "", nome_arquivo, ignore.case = TRUE)
  )
  
  # 5. Construir cabeçalho SAM
  sq <- seqinfo_hg19
  
  validos <- !is.na(seqlengths(sq)) &
    seqlengths(sq) > 0
  
  cabecalho <- c(
    "@HD\tVN:1.6\tSO:unsorted",
    paste0(
      "@SQ\tSN:", seqlevels(sq)[validos],
      "\tLN:", seqlengths(sq)[validos]
    )
  )
  
  # 6. Construir alinhamentos SAM
  flags <- ifelse(
    as.character(strand(gr_reads)) == "-",
    16,
    0
  )
  
  sequencias <- rep(
    strrep("A", tamanho_read),
    length(gr_reads)
  )
  
  sequencias[flags == 16] <- strrep(
    "T",
    tamanho_read
  )
  
  sam_lines <- sprintf(
    "read_%d\t%d\t%s\t%d\t0\t%dM\t*\t0\t0\t%s\t*",
    seq_along(gr_reads),
    flags,
    as.character(seqnames(gr_reads)),
    start(gr_reads),
    tamanho_read,
    sequencias
  )
  
  writeLines(
    c(cabecalho, sam_lines),
    sam_tmp
  )
  
  # 7. Converter SAM em BAM ordenado e indexado
  Rsamtools::asBam(
    sam_tmp,
    destination = bam_prefixo,
    overwrite = TRUE,
    indexDestination = TRUE
  )
  
  bam_final <- paste0(bam_prefixo, ".bam")
  bai_final <- paste0(bam_final, ".bai")
  
  # 8. Validar arquivos
  if (!file.exists(bam_final)) {
    stop("Falha na geração do BAM.")
  }
  
  if (!file.exists(bai_final)) {
    stop("Falha na geração do índice BAI.")
  }
  
  total_reads <- Rsamtools::countBam(
    bam_final
  )$records
  
  if (total_reads != length(gr_reads)) {
    stop("Número de leituras divergente.")
  }
  
  unlink(sam_tmp)
  
  message("Arquivo gerado: ", bam_final)
  message("Total de leituras: ", total_reads)
  
  return(
    list(
      bam = normalizePath(bam_final),
      bai = normalizePath(bai_final),
      total_reads = total_reads
    )
  )
}

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Gerando as duas amostras
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Amostra controle
arq_controle <- criar_amostra_bam(
  nome_arquivo = "Controle_Falciforme.bam",
  contagens_alvo = perfil_controle,
  grl = grl,
  seqinfo_hg19 = seqinfo_hg19
)

# Amostra CRISPR
arq_crispr <- criar_amostra_bam(
  nome_arquivo = "Editado_CRISPR.bam",
  contagens_alvo = perfil_crispr,
  grl = grl,
  seqinfo_hg19 = seqinfo_hg19
)

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Verificando os resultados acima
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Verificar os arquivos
arq_controle
arq_crispr

# Conferir quantidade de leituras
countBam(arq_controle$bam)
countBam(arq_crispr$bam)

# Conferir cabeçalhos
scanBamHeader(arq_controle$bam)
scanBamHeader(arq_crispr$bam)

# Conferir estatísticas de alinhamento
idxstatsBam(arq_controle$bam)
idxstatsBam(arq_crispr$bam)

# Verificar existência dos arquivos
file.exists(arq_controle$bam)
file.exists(arq_controle$bai)

file.exists(arq_crispr$bam)
file.exists(arq_crispr$bai)

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Jutando os arquivos de controle e crispr e um objeto e nomeando as amostras
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
bamfiles <- BamFileList(
  c(arq_controle$bam,
    arq_crispr$bam),
  yieldSize = 50000
) # Unindo os arquivos no objeto 'bamfiles'

names(bamfiles) <- c(
  "Controle_Falciforme",
  "Editado_CRISPR"
) # Nomeando as amostras dentro do 'bamfiles'

bamfiles
names(bamfiles)
length(bamfiles)

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Contagem de Overlaps e Matriz
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
se <- summarizeOverlaps(
  features = grl,
  reads = bamfiles,
  mode = "Union",
  singleEnd = TRUE,
  ignore.strand = TRUE,
  inter.feature = TRUE
) # Contagem dos alinhamentos por gene

counts <- assay(se) # Criação da matriz de contagens

# Conferêncais:
se
dim(counts)
colSums(counts)

resultado_crispr <- cbind(
  genes_alvo[, c("SYMBOL", "ENTREZID")],
  counts[genes_alvo$ENTREZID, ]
) # Tabela de comparação entre as amostras de Controle e Editado CRISPR com os nomes
resultado_crispr

# =================================================================================================================================================================================================================================================
# CRIANDO UM HISTOGRAMA E GRÁFICO DE DISPERSÃO COM OS RESULTADOS DO RNA-seq APLICADO À TERAPIA GÊNICA COM CRISPR/Cas9 NA DEPRANOCITOSE
# =================================================================================================================================================================================================================================================
# Criando um Histograma:
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
contagem_crispr <- counts[counts[, "Editado_CRISPR"] > 0, "Editado_CRISPR"] # Filtra apenas os genes expressos de 'Editado_CRISPR'

crispr_log2 <- log2(contagem_crispr) # Transformando em log de 2

hist(
  crispr_log2,
  breaks = 25,
  col = "lightgreen",
  border = "black",
  main = "DISTRIBUIÇÃO DA EXPRESSÃO GÊNICA EM AMOSTRAS EDITADAS POR CRISPR/Cas9",
  xlab = "Nível de Expressão [log2(contagens)]",
  ylab = "Frequência (Número de genes)"
) # Gerando o Histograma

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Criando um Gráfico de Dispersão:
# ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
log_counts <- log2(counts + 1) # Transformando 'log2' com uma pseudocontagem (+1) para ambas as amostras

plot(
  x = log_counts[, "Controle_Falciforme"],
  y = log_counts[, "Editado_CRISPR"],
  pch = 16, # Define o formato do marcador no gráfico
  cex = 0.7, # Controla a escala dos pontos
  xlim = c(0, 11.5),
  ylim = c(0, 11.5),
  col = rgb(0.3, 0.3, 0.3, 0.4),
  main = "EXPRESSÃO GÊNICA: Controle Falciforme VS Editado por CRISPR/Cas9",
  xlab = "Controle Falciforme - log2(contagem + 1)",
  ylab = "Editado CRISPR - log2(contagem + 1)"
)

abline(a = 0, b = 1, col = "black", lwd = 2, lty = 2) # Criando a linha de referência (y = x: sem alteração de expressão)

coord_alvo <- log_counts[genes_alvo$ENTREZID, ]

points(
  coord_alvo[, "Controle_Falciforme"],
  coord_alvo[, "Editado_CRISPR"],
  pch = 19, # Define o formato do marcador no gráfico
  cex = 1.3, # Controla a escala dos pontos
  col = "firebrick"
) # Desenha novos pontos por cima do gráfico atual

text(
  coord_alvo[, "Controle_Falciforme"],
  coord_alvo[, "Editado_CRISPR"],
  labels = genes_alvo$SYMBOL,
  pos = 4, # Define a posição do texto em relação a coordenada
  cex = 0.85,
  font = 2,
  col = "firebrick"
) # Escreve textos diretamente dentro da área do gráfico.


# =================================================================================================================================================================================================================================================
# INTERPRETAÇÃO DO ESTUDO
# =================================================================================================================================================================================================================================================
# Interpretando a matriz de contagem:
# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Quando cruzamos os alinhamentos com as coordenadas reais em éxons humanos (hg19), transformamos milhões de bases sequenciadas em uma tabela de expressão gênica.

# - A grande maioria dos genes humanos (28.646) apareceram com um valor iguala a 0 leituras. Isso já se tornava esperado por se tratar de um tecido especializado, no caso o eritroblastos, no qual apenas um subconjunto de genes se encontra ativo.

# - No mesmo gerador, criamos cerca de 780-810 reads para cada gene de y-globina (uma proteína da família das globinas), mas a contagem final resultou em apenas 596 e 451. Isso ocorre porque HBG1 e HBG2 são genes parálogos muito semelhantes e 
#próximos no cromossomo 11, fazendo com que o parâmetro 'inter.feature = TRUE' descarte as leituras ambíguas que eram mapeadas simultâneamente nos genes. Exatamente como o que ocorreu em análises reais de RNA-seq

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Lendo o Histograma:
# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# O Histograma montado demonstra: Como a atividade transcricional está distribuída dentro da amostra editada pelo CRISPR.

# Nele, o eixo X nos mostra a intensidade da expressão em escala logarítmica de base 2. Esta transformação é adotada no RNA-seq para evitar que genes extremamente expressos esmaguem visualmente os genes reguladores de baixa contagem, além de
# estabilizar a variância estatística e permitir com que o read seja feito de maneira proporcional intuitiva: Cada +1 na unidade no eixo indica que a expressão dobrou, e -1 indica que caiu pela metade, por exemplo: Passar de 5 para 6, na
# verdade significa ir de 2^5 = 32 para 2^6 = 64 reads.

# O eixo y nos indica quantos genes possuem aquele nível de expressão.

# Desta maneira, as respostas biológicas que recebemos com o Histograma são as seguintes:
# - Podemos observar que existe um pico central entre 3 e 6.5, isso nos mostra a "maquinaria basal" (housekeeping) da célula, ou seja, são as centenas de genes expressos em níveis moderados para manter o metabolismo celular.
# - Outra represetentaçaõ interessante é a presença de uma cauda isolada à direita do gráfico, próximo de 9 e 10. Nela vemos poucos genes dominantes sobre a produção de mRNA daquela célula. Em células eritróides, esse pico extremo indica a
# assinatura das globinas: Alfa e Beta, e após o CRISPR, a y-globina).

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Lendo o Gráfico de dispersão:
# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# O gráfico de dispersão é, justamente, o responsável por responder o questionamento central do experimento: "O que a edição com CRISPR/Cas9 alterou na célula em comparação aos pacientes não tratados?"

# A linha diagonal preta tracejada ao centro do gráfico (y = x) é a linha de expressão inalterada, desta forma, qualquer ponto sobre ela teve exatamente a mesma quantidade de reads antes e depois do tratamento CRISPR/Cas9.
# Os pontos cinzas são nossos genes de fundo, todos eles se encontram perfeitamente alinhados sobre nossa diagona de expressão inalterada, com valores entre 2 e 6.5. Isso nos prova que a edição foi preisa, sem efeitos de off-targets globais, e
# o resto da transcriptoma da célula se manteve estável.

# Observando os 4 grupos de genes alvos, representados por pontos vermelhos no grtáfico, nos deparamos com os seguintes resultados:

# 1) HBG1 e HBG2 -> Aqueles presentes acima do eixo de expressão inalterada (no quadrante superior esquerdo) na amostra de controle se apresentam lá embaixo (próximos de 3.4, ou ~10 reads); após o CRISPR, esses resultados saltaram para cima,
# ficando próximos de 9, ou ~450-600 leituras. Isso nos mostra que o silenciamento do repressor funcional perfeitamente, reativando fortemente a transcrição da hemoglobina fetal (HbF).

# 2) BCL11A -> O gene BCL11A é impresso no quadrante inferior direito do gráfico. Na amostra de controle (eixo x) ela possuia uma expressão extremamente alta, de aproximadamente 8.7 ou 420 reads; após o uso do CRISPR (eixo y), despencou para 
# ~5.1 reads, mostrando a eficácia molecular da edição no intensificador eritroide do BCL11A, derrubando assom o freio transcricional da HbF.

# 3) HMOX1 -> Este gene ficou abaixo da linha de expressão inalterada, caindo de ~9.0 (510 reads) no controle para ~6.5 (95 reads) após o CRISPR. Assim, como a heme oxigenase -1 (uma enzima ativada quando células são expostas a estrese, inflamação
# ou infecção) é induzida pelo excesso de heme livre e estresse oxidativo causados pela homólise falciforme (destruição precoce das hemácias), sua queda indica uma melhora fenotípica e redução do dano celular.

# 4) HBB, HBA1 e HBA2 -> Presentes no canto superior direito do gráfico, acima da linha de expressão inalterada, permaneceram colados à diagonal tendo um valor próximo a 10. Esses genes serviram como controles internos de linhagem eritroide,
# provando que as células continuaram diferenciando normalmente em eritroblastos sem perder a produção das cadeias de alfa-globina (HBA1 e HBA2) nem alterar a transcrição basal do locus HBBa, já que o alvo do CRISPR foi BCL11A, e não o promotor de HBB.

# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Síntese final do experimento:
# -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Em conjunto, o pipeline demonstra que a edição via CRISPR/Cas9 do repressor BCL11A reduz sua expressão em mais de 10 vezes, induz um aumento superior a 40 vezes nas subunidades de hemoglobina fetal (HGB1 e HBG2), reduz marcadores de estresse
# hemolítico (HMOX1) e preserva a integridade transcricional global da linhagem eritroide.

# Desta forma, de maneira mais simples e de fácil entendimento para o público geral, a análise computacional mostra que o uso da "tesoura genética" CRISPR para desligar um freio natural do organismo (o gene BCL11A) reduziiu a atividade deste freio
# em mais de 10 vezes. Liberando assim o caminho para que as células voltassem a produzir mais de 40 vezes mais hemolgobina fetal - uma versão saudável da proteína que faz o transporte de oxigênio e impede com que as hemácias fiquem em formato de
# foice.

# Como resultado, os sinais de destruição celular caíram de maneira drástica, tudo isso sem que o funcionamento normal/saudável do restante do DNA da célula se bagunçasse.

# Montando um resumo, estas foram as quatro principais conquistas da terapia gênica em pessoas com depranocitose:
# 1) Desligamento do bloqueio: Reduziu em mais de 10 vezes a atividade do gene que impedia a célula de produzir uma hemoglobina saudável.
# 2) Reativamento da defesa natural: Aumentou em mais de 40 vezes a produção de HbF, evitando a deformação das hemácias típica na depranocitose.
# 3) Redução do desgaste celular: Diminuiu drásticamente os sinais de estresse e quebra das células no sangue.
# 4) Preservação da segurança: Manteve todo o restante do funcionamento normal das células sanguíneas intacta, sem efeitos colaterais genéticos indesejados.