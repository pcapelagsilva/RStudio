### CARREGANDO OS DADOS
library(ERBS)
library(GenomicRanges)
library(IRanges)
library(GenomeInfoDb)

data(GM12878)
data(HepG2)
ir1 <- IRanges(5, 10)

## Exercício 5 — Construindo intervalos genômicos

start(ir1)

end(ir1)

width(ir1)

ir2 <- IRanges(5, width = 6)

identical(ir1, ir2)

## Exercício 6 — Métodos intra-intervalo: shift(), narrow() e flank()

ir3 <- IRanges(5, 10)

shift(ir3, -2)
start(shift(ir3, -2))
end(shift(ir3, -2))

narrow(ir3, start = 2, end = 5)
start(narrow(ir3, start = 2, end = 5))
end(narrow(ir3, start = 2, end = 5))

flank(ir3, width=3, start = TRUE, both = FALSE)
flank(ir3, width=3, start = FALSE, both = FALSE)
flank(ir3, width=3, start = TRUE, both = TRUE)

## Exercício 7 — Métodos inter-range: range(), reduce() e gaps()

ir <- IRanges(
  start = c(3, 5, 17),
  end = c(10, 8, 20)
)

range(ir)

reduce(ir)

gaps(ir)

start(ir)
end(ir)
width(ir)

## Exercício 8 - DESAFIO INTEGRADOR — Investigando regiões genômicas

class(HepG2)

cromossomos <- seqnames(HepG2)

contagem_regioes <- table(cromossomos)
contagem_regioes["chr20"]

start(HepG2)
end(HepG2)
width(HepG2)

table(seqnames(HepG2))

HepG2_chr20 <- subset(HepG2, seqnames == "chr20")

start(HepG2_chr20)
end(HepG2_chr20)
width(HepG2_chr20)
