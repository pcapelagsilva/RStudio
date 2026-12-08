### CARREGANDO OS DADOS
library(ERBS)
library(GenomicRanges)
library(IRanges)
library(GenomeInfoDb)

data(GM12878)
data(HepG2)

## Exercício 1 — Reconhecendo a classe GRanges

class(HepG2)

HepG2

# regiões = 303 ranges

# colunas = 7 colummns

## Exercício 2 — Acessando regiões e metadados

HepG2[1:10]

mcols(HepG2)

values(HepG2)

HepG2$score

## Exercício 3 — Identificando cromossomos com seqnames()

cromossomos <- seqnames(HepG2)

class(cromossomos)

chr_caracteres <- as.character(cromossomos)

contagem_regioes <- table(chr_caracteres)
print(contagem_regioes)

contagem_regioes["chr20"]

## Exercício 4 — Filtragem e ordenação genômica

HepG2_chr20 <- subset(HepG2, seqnames == "chr20")

indices_ordenados <- order(seqnames(HepG2), start(HepG2))

HepG2_ordenado <- HepG2[indices_ordenados]

seqnames(HepG2_ordenado)