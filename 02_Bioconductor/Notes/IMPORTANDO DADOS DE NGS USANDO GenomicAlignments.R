### IMPORTANDO DADOS DE NGS USANDO GenomicAlignments ###
#=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
## Baixando pacotes:
library(pasillaBamSubset)
library(GenomicAlignments)

## Criando um arquivo readAlignments
ga <- readGAlignments(bf)
length(ga)

## Extraindo o objeto GRanges de dentro do objeto GAlignments
granges(ga[1])

## Usando funções do GenomicRanges dentro do GAlignments
gr <- GRanges("chr4", IRanges(700000, 800000))
fo <- findOverlaps(ga, gr) # Descobre quais leituras se sobrepõem a este intervalo
countOverlaps(gr, ga) # Conta as sobreposições do intervalo com as leituras
table(ga %over% gr) # Vetor lógico de sobreposições das leituras com o intervalo