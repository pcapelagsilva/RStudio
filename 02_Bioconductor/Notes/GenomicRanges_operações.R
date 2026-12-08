library(IRanges)
library(GenomicRanges)
library(Homo.sapiens)
library(GenomicRanges)
library(ERBS)

## PARTE 1 - OPERAÇÕES AVANÇADAS E ORIENTAÇÃO DAS FITAS ##

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 1 — Diferenças entre reduce() e disjoin()

ir_ex1 <- IRanges(
  start = c(5, 10, 15, 25, 30, 40, 45),
  end = c(12, 20, 18, 28, 35, 50, 55)
)

reduce(ir_ex1)

disjoin(ir_ex1)

# O "reduce()" gerou 4 ranges, enquanto o "disjoin()" gerou 10 ranges

# A principal diferença dos resultados foi a quantidade de ranges gerados por cada função

# Sim, ambas as funções preservam a cobertura original, porém um deixa em branco apenas as partes que não tem cobertura por nenhum dos intervalos originais, enquanto o outro mantém exatamente a mesma cobertura total.

# O "disjoin()" é representa de forma mais detalhada os intervalos por respeitar a cobertura total do intervalo original, criando cortes sempre que o intervalo original inicia ou finaliza.

# Em uma análise de expressão gênica, usariamos o "reduce()" para reduzir a complexidade da amostra, mostrando apenas o que desejamos, como por exemplo: O intervalo que possuem tendência de serem expressos.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 2 — Construindo GRanges com orientação das fitas

gir_ex2 <- GRanges(
  "chr1", 
  ranges = ir_ex1, 
  strand = c(rep("+", 4), rep("-", 3))
  )

genome(gir_ex2) <- "hg19"

strand(gir_ex2) # factor-Rle of length 7 with 2 runs | Lenghts: 4 3 | Values: + - | Leves(3): + - *

seqinfo(gir_ex2) # seqnames: chr1 | seqlenghts: NA | isCircular: NA | genome: hg19

genome(gir_ex2) <- "hg19"
seqinfo(gir_ex2) # seqnames: chr1 | seqlenghts: NA | isCircular: NA | genome: hg19

# As coordenadas de um gene na fita negativa podem ser representadas em ordem descrescente biologicamente, pois a fita é transcrita de maneira inversa (da direita para esquerda)

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 3 — Identificando TSS com resize()

resize(gir_ex2, 1)

# Foram produzidos 7 intervalos

# Os intervalos na fita positiva são: 5, 10, 15, 25

# Os intervalos na fita negativa são: 35, 50, 55

# O resultado se altera de acordo com a orientação da fita, pois depedentando do strand o início da fita pode ser ou na esquerda (fita positiva) ou na direita (fita negativa)

# Identificar o Transcription Start Site (TSS) é importantíssimo biológicamente por que desta forma sabemos em que local o RNA polimerase se liga a fita de DNA para transcrevelo e, consequentemente replicá-lo.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 4 — Regiões upstream e downstream

flank(gir_ex2, 3, start = TRUE) # STRAND POSITIVO: 2-4 | 7-9 | 12-14 | 22-24 , STRAND NEGATIVO: 36-38 | 51-53 | 56-58
flank(gir_ex2, 2, start = FALSE) # STRAND POSITIVO: 13-14 | 21-22 | 19-20 | 29-30 , STRAND NEGATIVO: 28-29 | 38-39 | 43-44

# Na fita positiva, as regiões upstreams ficam para a esquerda

# Na fita negativa, as regiões upstreams ficam para a direita

# A direção das regiões downstreams ficam invetidas quando comparamos as fitas.

# A orientação da fita deve ser considerada ao identificarmos regiões promotoras, pois são elas quem nos mostram onde o RNA polimerase se ligam

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

## PARTE 2 - GENES COMO OBJETOS GRanges ##

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 5 — Obtendo informações de genes

ghs <- genes(Homo.sapiens)

class(ghs) # GRanges

ghs

seqnames(ghs)
range(ghs)
strand(ghs)

mcols(ghs)
values(ghs)

colnames(mcols(ghs)) # Extrai o nome da coluna
mcols(ghs) # Exibe a coluna "GENEID" com os códigos numéricos de cada gene.
ghs$GENEID # Extrai os valorres da coluna

# O identificador é de extrema importância por que funciona como um CPF do gene na bioinformática, garantindo que a sequencia biológica seja identificada igual em qualquer plataforma.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 6 — Interpretando a orientação dos genes

genes_pos <- ghs[strand(ghs) == "+"] # Extrai as informações da fita positiva.
head(genes_pos) # Mostra apenas os primeiros 6 genes

genes_neg <- ghs[strand(ghs) == "-"]
head(genes_neg)

# os Ranges, tanto das fitas positivas quanto negativas, sempre são representados do menor ao maior.

# Na fita positiva, a extremidade correspondente ao início da transcrição é o "start" (extremidade a esquerda), enquanto na fita negativa, a extremidade correspondente ao início da transcrição e o "end" (extremidade a direita)

# Não podemos interpretar o início da transcrição considerando apenas o menor valor de coordenada justamente por conta da orientação em que a fita se encontra, pois se for negativa ou positiva, a direção em que a fita se desenvolve pode se alterar.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

## PARTE 3 - ENCONTRANDO O GENE MAIS PRÓXIMO ##

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 7 — Utilizando precede()

data(HepG2) # Puxando o objeto para o nosso ambiente
HepG2

data(GM12878) # Puxando o objeto para o nosso ambiente
GM12878

fo <- findOverlaps(HepG2, GM12878) # Encontrando sobreposições entre os objetos

erbs <- HepG2[queryHits(fo)] # Extrai as regiões correspondentes à HepG2, e cria o objeto "erbs"
erbs

erbs <- granges(erbs) # Extrai somento as localizações com "granges()"
erbs

index <- precede(erbs, ghs)
index

# A função "precede()" • procura, para cada região do query, qual região do subject vem logo depois dela (ou seja, é precedida por ela) ao longo do cromossomo, respeitando o sentido da fita. Não é qualquer região próxima (como as que vêm antes ou que se sobrepõem), mas especificamente a primeira região localizada à frente (downstream) no sentido da transcrição.

# Para reproduzir a análise da aula, investigar a relação entre os sítios de ligação e os genes, o query deve ser os sítios de ligação (erbs), enquanto o subject deve representar os genes, ou seja, será "ghs".

# Os números retornados são os índices (posições/linhas) dentro do objeto ghs correspondentes aos genes que são precedidos por cada sítio de erbs. Por exemplo, se o primeiro valor de index for 15, significa que o primeiro sítio de ligação em erbs precede o 15º gene listado em ghs (ghs[15]).

# A fita define o que significa "vir antes" ou "vir depois" no genoma. Na fita positiva (+), o gene que vem depois está à direita (coordenadas maiores) do sítio de ligação. Na fita negativa (-), o sentido de leitura é invertido, então o gene que vem depois está à esquerda (coordenadas menores) do sítio de ligação.

# O NA significa que não existe nenhum gene no subject (ghs) localizado depois daquele sítio de ligação (naquele mesmo cromossomo e naquela mesma fita), ou que a fita do sítio de ligação é desconhecida (*) e não há correspondência válida à frente dele até o final do cromossomo.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 8 — Investigando os genes encontrados

validos <- !is.na(index) # ignora os valores "NA" do 'index'
erbs_val <- erbs[validos] # escolhe apenas os valores validos de erbs
genes_correspondentes <- ghs[index[validos]] # escolhe apenas os valores validos em genes

comparacao <- data.frame(
  chr_erbs = as.character(seqnames(erbs_val)), # transforma os valores de 'erbs_val' em caracter
  inicio_erbs = start(erbs_val), # valores de inicio de 'erbs_val'
  fim_erbs = end(erbs_val), # valores finais de 'erbs_val'
  fita_erbs = as.character(strand(erbs_val)), # verifica se a fita de 'erbs_val' é positiva ou negativa
  chr_ghs = as.character(seqnames(genes_correspondentes)), # transforma os valores de 'genes_correspondentes' em caracter
  inicio_ghs = start(genes_correspondentes), # valores de inicio de 'genes_correspondentes'
  fim_ghs = end(genes_correspondentes), # valores finais de 'genes_correspondentes'
  fita_ghs = as.character(strand(genes_correspondentes)) # verifica se a fita de 'genes_correspondentes' é positiva ou negativa
)
head(comparacao) # imprime os 6 primeiros resultados
# Com a tabela de 'comparacao' vemos que quando o gene (ghs) se encontra na fita positiva as coordenadas de start e end do gene são numericamente maiores que as do sítios de ligação (erbs).
# o inverso ocorre na fita negativa, as coordenadas de gene (ghs) são numericamente menores que as dos sítios de ligação (erbs).



all(as.character(seqnames(erbs_val)) == as.character(seqnames(genes_corrrespondentes))) # verifica se os cromossomos são iguais em todos os pares (retorna um booleano)
# O código nos confirma que todos os sítios de ligação (erbs) e os genes (ghs) correspondentes estão localizados exatamente no mesmo cromossomo.

# Sim, todos os genes que encontramos se encontram biológicamente à frente (downstream) dos sítios de ligação. Na fita (+), a transcrição avança para a direita (valores crescentes), e o gene aparece em coordenadas maiores. Na fita (-), a transcrição avança para a esquerda (valores decrescentes), e o gene aparece em coordenadas menores.Dessa forma, em ambos, o sítio de ligação precede o início da transcrição (TSS) do gene.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 9 — Calculando distâncias com distance()

distance(erbs_val, genes_correspondentes)

# A função 'distance()' calcula o número de bases que separam os sítios de ligação dos genes correspondentes.

# Porque elementos regulatórios frequentemente se se ligam ao DNA em regiões vizinhas (upstream ou downstream) fora do corpo do gene transcrito, ou porque os dados experimentais capturam sítios de regulação a distância, e não apenas dentro do gene.

# As funções 'precede()' e 'distance()' possuem relação porque 'precede' procura a entrada de um query que se encontra mais próxiam a um subject, enquanto o 'distance' calcula o valor dessa distância

# Biologicamente, a regulação da transcrição ocorre na região promotora, que fica logo antes do 
# Sítio de Início da Transcrição (TSS). Medir até o intervalo completo do gene pode gerar viés 
# (especialmente na fita negativa ou em genes muito longos), enquanto o TSS marca o ponto exato 
# onde a RNA polimerase inicia a leitura do gene.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 10 — Identificando o TSS e o gene mais próximo
erbs
erbs_val
genes_correspondentes
ghs


tssgr <- resize(genes_correspondentes, width = 1)
tssgr

tss_conferido <- data.frame(
  fita_gene = as.character(strand(genes_correspondentes)),
  inicio_gene = start(genes_correspondentes),
  fim_gene = end(genes_correspondentes),
  tss = start(tssgr)
)
head(tss_conferido, 10)

teste_positivo <- all(start(tssgr[strand(tssgr) == "+"]) == start(genes_correspondentes[strand(genes_correspondentes) == "+"]))
teste_positivo

teste_negativo <- all(end(tssgr[strand(tssgr) == "-"]) == end(genes_correspondentes[strand(genes_correspondentes) == "-"]))
teste_negativo

d <- distanceToNearest(erbs_val, tssgr)
d

queryHits(d) # De 1 até 75
subjectHits(d) # De 1 até 75

distancias_tss <- mcols(d)$distance
distancias_tss
summary(distancias_tss)

# O "distance()" calcula o número de bases que separam os erbs (sítios de ligação) dos ghs (genes), enquanto o "distanceToNearest()" encontra, pra cada região do query, qual região mais próxima no subject e calcula a distância exata entre esses pares entre elas. 

# O "distanceToNearest()" pode ser igual a zero pois a região do query pode estar exatamente sobre a região do subject

# queryHits(d) retorna o índice das regiões do objeto query, equanto subjectHits(d) retorna os índices das regiões mais próximas encontradas no objeto subject.

# O objeto "d" não deve ser tratado com um data frame normal justamente por possuir uma classe Hits.

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

# Exercício 11 — Selecionando sítios próximos aos TSS

d
distancias_tss

perto_tss <- mcols(d)$distance < 1000
perto_tss

sum(perto_tss) # 4

index_11 <- subjectHits(d)

genes_selecionados <- tssgr[index_11]
genes_selecionados

# -===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-===-

## PARTE 4 - ANOTAÇÃO DE GENES COM SELECT() ##

# Exercício 12 — Consultando informações no banco Homo.sapiens



## PARTE 5 - DESAFIO INTEGRADOR ##

# Exercício 13 — Da região genômica à identificação de genes candidatos