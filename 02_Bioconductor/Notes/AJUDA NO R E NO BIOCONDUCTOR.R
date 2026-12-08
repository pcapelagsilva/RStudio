### INSTALAÇÃO DO BIOCONDUCTOR
# Instalar Bioconductor e verificar a versão
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("3.15")
BiocManager::version()

# instalar pacotes do Bioconductor
BiocManager::install("BSgenome.Hsapiens.UCSC.hg19")
BiocManager::install(c("genefilter", "geneplotter"))

# Carregar pacotes instalados
library(BSgenome.Hsapiens.UCSC.hg19)
library(genefilter)
library(geneplotter)

#### OBTENDO AJUDA NO R NO BIOCONDUCTOR
# Ajuda com a documentação 
help.start()
?mean
help(mean)
help(package="genefilter")

# Inspencionando objetos, classes e métodos
library(Biobase)
?ExpressionSet
?"ExpressionSet-class"
methods(class = ExpressionSet)

# inspecione o código-fonte em busca de funções e métodos
read.csv
plotMA
showMethods("plotMA")
getMethod("plotMA","data.frame")

# As vinhetas ensinam como utilizar diversas funções em um pacote.
vignette(package="Biobase")
vignette("ExpressionSetIntroduction")
browseVignettes(package="Biobase")

# Relatando detalhes importantes sobre sua sessão do R
sessionInfo()

# Pacotes usados na seção 1
BiocManager::install(c("genefu",
                       "COPDSexualDimorphism",
                       "gwacast",
                       "hgu133a.db",
                       "genomicsclass/tissuesGeneExpression"))
