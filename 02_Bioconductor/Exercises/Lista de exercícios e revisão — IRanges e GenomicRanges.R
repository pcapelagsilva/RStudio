### PREPARANDO O AMBIENTE ###
library(IRanges)
library(GenomicRanges)
library(GenomeInfoDb)
library(ERBS)

data(GM12878)
data(HepG2)

## PARTE I -> REVISÃO E APROFUNDAMENTO DE IRANGES

# EXERCÍCIO 1 - Construção e Propriedade dos intervalos

ir <- c(IRanges(5, 10), IRanges(15, width=8), IRanges(25,35))

width(ir) # 6 8 11

start(ir) # 5 15 25

end(ir) # 10 22 35

length(ir) # 3

# Quando definimos o intervalo indicando diretamente o "end" definimos um final exato (coordenada), onde o intervalo termina no eixo numérico, sendo a largura calculada de maneira automática pelo R; Já quando definimos diretamente o intervalo usando "width", definimos a extensão/tamanho que o intervalo deve possuir, assim o R calcula de maneira automática qual número representará o parâmetro final.

# EXERCÍCIO 2 - Métodos intra-range

ir

shift(ir, 5) # [5,10], [20,27] e [30,40]

shift(ir, -3) # [2,7], [12,19] e [22.32]

narrow(ir, 2, 5) # [6,9]. [16,19] e [26,29]

flank(ir, width = 3, start=TRUE) # [2,4], [12,14] e [22.24]

flank(ir, width = 3, start=FALSE) # [11, 13], [23, 25] e [36, 38]

# Essas operações são consideradas métodos intra-range por operarem de maneira independente e isolada em cada intervalo, sem olhar para os outros intervalos dos demais objetos.

# EXERCÍCIO 3 - Métodos inter-range

ir_ex3 <- IRanges(
  start = c(3, 5, 12, 17, 19),
  end = c(10, 8, 15, 20, 25)
)

range(ir_ex3) # retorna o intervalo que engloba todos os outros

reduce(ir_ex3) # une intervalos sobrepostos

gaps(ir_ex3) # identifica as regiões em cobertura

disjoin(ir_ex3) # divide a cobertura em intervalos que não atravessam os pontos finais dos intervalos originais

# O "reduce" e o "disjoin" podem dar resultados diferentes pois um respeita os pontos finais do intervalo original, enquanto o outro não se importa com isso.

## PARTE II -> APROFUNDAMENTO DE GRANGES

# EXERCÍCIO 4 - Construindo objetos GRanges

gr1 <- GRanges(seqnames=c("chr1", "chr1"), ranges = IRanges(start=c(5, 50), end=c(10, 80)), strand =c("+", "-") , seqlengths =c(chr1=100))

gr1

class(gr1)

seqnames(gr1)

start(gr1)

end(gr1)

strand(gr1)

seqinfo(gr1)

# EXERCÍCIO 5 - Shift e trim

shift(gr1, 10)

shift(gr1, 80)

trim(shift(gr1, 80))

# O "trim()" é importante quando trabalhamos com coordenadas genômicas porque ele limita que as ações sejam feitas entre as extremidades do genes, não permitindo com que o mesmo se desloque, corte, etc, a mais ou a menos do que a amostra permite

# EXERCÍCIO 6 - Metadados em GRanges

gr1 <- GRanges(seqnames=c("chr1", "chr1"), 
               ranges = IRanges(start=c(5, 50), end=c(10, 80)), 
               strand =c("+", "-"), 
               seqlengths =c(chr1=100))

gr1$value <- c(-1, 4)

mcols(gr1)

gr1$value #ou mcols(gr1)$value

gr1$gene <- c("Cla14", "All10")

gr1

# EXERCÍCIO 7 - Construindo um GRangesList

g1 <- GRanges(seqnames = "chr1",
              ranges = IRanges(start=c(5, 20), end=c(10, 25))
              )

g2 <- GRanges(seqnames = "chr2",
              ranges = IRanges(start = c(40, 50, 70), end = c(45, 55, 80)))

g12 <- GRangesList(g1, g2, compress = TRUE)

class(g12) # CompressedGRangesList

start(g12) # [5 20], [40 50 70]

length(g1) # 2
length(g2) # 3

# O "GRangesList" é útil para agrupar éxons pois permite que façamos a combaração entre fitas de maneira direta, de forma mais fácil.

# EXERCÍCIO 8 - Manipulando Rle

x <- c(
  1, 1, 1,
  0,
  -2, -2, -2,
  1, 1,
  0, 0,
  -2
)

x_rle <- Rle(x)

class(x_rle) # "Rle"

str(x_rle)

x # 1  1  1  0 -2 -2 -2  1  1  0  0 -2
x_rle # [3 1], [1 0], [3 -2], [2 1]. [2 0], [1 -2]

# O Rle economiza memória pois ele reduz uma lista longa de dados por apenas dois números: O valor do dados em si e quantas vezes ele repete

# EXERCÍCIO 9 - Criando views

janelas <- Views(x_rle, start=c(4,2), end=c(7,6))

print(janelas)

# Os valores são apresentados da seguinte maneira: 1ª Tabela -> [0 -2 -2 -2], 2ª Tabela [1 1 0 -2 -2]

# O "Views" não necessita que nós reconstruamos o "Rle" pois esse faz apens duas coisas: computa/mostra os dados apenas no momento exato em que são solicitados. 

## PARTE III -> OPERAÇÕES AVANÇADAS EM GRANGES

# EXERCÍCIO 10 - Reduce e disjoin em regiões genômicas

ir_10 <- IRanges(
  start = c(5, 10, 15, 25, 30, 40, 45),
  end = c(12, 20, 18, 28, 35, 50, 55)
)

gir_10 <- GRanges(
  seqname = "chr1", 
  ranges = ir_10 ,
  strand = c("+", "+", "+", "+", "-", "-", "-"),
  genome = ("hg19")
  )

reduce(gir_10)

disjoin(gir_10)

# Eles produzem organizações diferentes pois um conta os "gaps" enquanto o outro não.

# # 1. CRIANDO A FUNÇÃO PLOTGRANGE (Execute este bloco inteiro)
plotGRanges <- function(gr) {
  # Separa os dados por fita para melhor visualização
  fitas <- as.character(strand(gr))
  pos_y <- match(fitas, c("+", "-", "*"))
  
  # Configura a janela gráfica básica
  plot(0, 0, type = "n", 
       xlim = c(min(start(gr)) - 5, max(end(gr)) + 5), 
       ylim = c(0.5, 3.5),
       xlab = "Posição Genômica (bp)", ylab = "Fita", 
       yaxt = "n", main = "Visualização de Intervalos do GRanges")
  
  # Adiciona as linhas de grade e eixos
  axis(2, at = 1:3, labels = c("+", "-", "*"), las = 1)
  abline(h = 1:3, lty = 3, col = "gray")
  
  # Cores baseadas na fita
  cores <- c("+" = "lightblue", "-" = "lightpink", "*" = "lightgray")
  bordas <- c("+" = "blue", "-" = "red", "*" = "gray40")
  
  # Desenha os retângulos de cada intervalo genômico
  rect(start(gr), pos_y - 0.2, end(gr), pos_y + 0.2, 
       col = cores[fitas], border = bordas[fitas])
  
  # Adiciona o índice/número do intervalo genômico em cima dele
  text(start(gr) + width(gr)/2, pos_y, seq_along(gr), cex = 0.9, font = 2)
}

plotGRanges(gir_10)

# EXERCÍCIO 11 - Informações de fita e genoma

strand(gir_10) # Lengths: [4 3], Values: + -, Levels(3): + - *

seqinfo(gir_10) # chr1 NA NA <NA>

genome(gir_10) <- "hg19"

# As informações oferecidas são o Lengths, Values, Leves e o nome do genoma... O que não é nos oferecido são seqlengths e isCircular.

# A orientação das fitas "+ e "-" é importante, pois ela nos dita em qual direção a fita será lida, transcrita, etc.


# EXERCÍCIO 12 - Identificando os sítios de início de transcrição (TSS)

GenomicRanges::resize(gir_10, width = 1)

# O comportamento das fitas positivas se manteve igual aos originais

# O comportamento das fitas negativas se alteraram, e são apresentados os valores finais.

# Isso é útil porque o Sítio de Início de Transcrição (TSS) biologicamente acompanha o sentido 5' \(\rightarrow \) 3' da polimerase do RNA. Ao ajustar automaticamente o ponto de fixação dependendo do sinal (+ ou -), o resize() permite extrair a base exata onde a transcrição começa para milhares de genes simultaneamente com uma única linha de código, sem risco de errar a coordenada dos genes que estão na fita invertida.


# EXERCÍCIO 13 - Identificando regiões promotoras

gir_10_upstream <- flank(gir_10, width = 3, start = TRUE) # Upstream

gir_10_downstream <- flank(gir_10, width = 2, start = FALSE) # Downstream

print(gir_10)

# A fita "upstream" conta as 3 bases anteriores ao ponto incial, já a fita "downstream" conta 2 casas após ao final da fita

plotGRanges(gir_10_upstream)
plotGRanges(gir_10_downstream)

# isso acontece por conta do sentido de leitura da fita. Fitas positivas são lidas da esquerda para direita, equanto as negativas da direita para esquerda

## PARTE IV -> ENCONTRANDO SOBREPOSIÇÕES GENÔMICAS (overlaps)

# EXERCÍCIO 14 - Construindo dois conjuntos de regiões

gr14_1 <- GRanges(
  seqnames = "chr1",
  ranges = IRanges(
    start = c(1, 11, 21, 31, 41),
    end = c(5, 15, 25, 35, 45)
  )
)

gr14_2 <- GRanges(
  seqnames = "chr1",
  ranges = IRanges(
    start = c(19, 33),
    end = c(38, 35)
  )
)

print(gr14_1)
print(gr14_2)

gr14_1%in%gr14_2 # FALSE FALSE FALSE FALSE FALSE

# nenhuma das posições de gr14_1 se encontra dentro de gr14_2

# EXERCÍCIO 15 - Encontrando sobreposições com findOverlaps()

res <- findOverlaps(
  query = gr14_1,
  subject = gr14_2
)

class(res) # SortedByQueryHits

print(res) # 3 sobreposições

queryHits(res) # 3 4 4

subjectHits(res) # 1 1 2

# o "Hits" resume o mapeamento entre o query e o subject, já "queryLength:" 5 / "subjectLength:" 2: Indica que você comparou um grupo de 5 regiões contra um grupo de 2 regiões.


# EXERCÍCIO 16 - Contando e filtrando sobreposições

countOverlaps(gr14_1, gr14_2) # 0 0 1 2 0

gr14_1%over%gr14_2 # FALSE FALSE TRUE TRUE FALSE

gr14_1_filtrado <- gr14_1[gr14_1%over%gr14_2]
print(gr14_1_filtrado)

# O "findOverlaps()" nos mostra o total de sobreposições entre as fitas, o "countOverlaps()" nos mostra o número de sobreposições por posição das fitas e, por fim, o "%over%" nos mostra se existe sobreposição entre posições de forma booleana.

# a diferença esta no quão filtrada virá a resposta.

# EXERCÍCIO 17 - Integrando duas linhagens celulares

HepG2
GM12878

res_17 <- findOverlaps(HepG2, GM12878)

erbs_17 <- HepG2[queryHits(res_17)]

class(erbs_17) # integer

length(erbs_17) # 75

length(erbs_17) # 75
length(HepG2) # 303
length(GM12878) # 1873

erbs_17_puro <- granges(erbs_17)
print(erbs_17_puro)

## PARTE v -> REVISÃO INTEGRADORA

# EXERCÍCIO 18 - Investigação genômica completa