### IMPORTANDO DADOS DE NGS USANDO Rsamtools ###
#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
## Baixando pacotes:
library(pasillaBamSubset)
library(Rsamtools)

## Criando um BamFile
filename <- untreated1_chr4()
bf <- BamFile(filename)

## Consultando informações sobre os cromossomos declarados no cabeçalho do arquivo BAM
sl <- seqlengths(bf)

## Resumo dos tipos de alinhamentos no arquivo
quickBamFlagSummary(bf)

#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
### ESPECIFICANDO what E which ###
#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
## Extraindo informações sobre reads (contando o número de readsno cromossomo 4)
gr <- GRanges("chr4", IRanges(1, sl["chr4"]))
countBam(bf, param = ScanBamParam(which = gr))

## Extraindo todas as informações
reads <- scanBam(BamFile(filename, yieldSize = 5)) # yieldSize limita o número de leituras extraídas

## Possíveis tipos de informações especificadas para what
class(reads)
names(reads[[1]])
reads[[1]]$pos # A posição inicial do alinhamento
reads[[1]]$rname # O cromossomo
reads[[1]]$strand # A fita
reads[[1]]$qwidth # A largura do read
reads[[1]]$seq # A sequencia do read
# Podemos acessar tudo isso através do ?scanBam

## Especificando what e which para definirmos quais parâmetros extrair sobre quais intervaos
gr <- GRanges("chr4", IRanges(500000, 700000))
reads <- scanBam(be, param = ScanBamParam(what = c("pos", "strand"), which = gr))

