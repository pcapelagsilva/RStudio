### FUNÇÕES DE INDEXAÇÃO ###

## Exercício 1
# Dados base:
x <- c(FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE)

# Analisando os dados:

which(x) # 2 4 5 7

sum(x == TRUE) # 4

# A diferença entre os resultados é que o "which(x)" nos entrega as posições onde o elementos são iguais a "TRUE", enquanto o "x" nos mostra todos os elementos

## Exercício 2
# Dados base:
genes <- c("BRCA1", "TP53", "EGFR", "MYC", "KRAS")

# Analisando os dados:

genes == "EGFR" # FALSE FALSE  TRUE FALSE FALSE

which(genes == "EGFR") # 3

genes[3] # "EGFR"

## Exercício 3
# Dados base:
genes <- c("BRCA1", "TP53", "EGFR", "MYC", "KRAS")
procurados <- c("MYC", "BRCA1", "KRAS")

# Analisando os dados:

posicoes <- match(procurados, genes) # 4 1 5

genes[posicoes] # "MYC" "BRCA1" "KRAS"

# Os resultados aparecem na ordem de procurados e não na ordem original de genes porque a função match(x, table) funciona iterando sobre cada item do primeiro argumento (x, que é procurados) para buscar onde ele se encaixa no segundo argumento (table, que é genes). O vetor resultante de match() sempre possui o mesmo comprimento e a mesma ordem de elementos do vetor de consulta (procurados). Portanto, a busca é direcionada pela ordem em que você perguntou ("MYC", depois "BRCA1", depois "KRAS"), e não pela ordem sequencial em que eles aparecem no banco de dados original (genes).

## Exercício 4
# Dados base:
genes <- c("BRCA1", "TP53", "EGFR", "MYC")
procurados <- c("TP53", "PTEN", "MYC")

match(procurados, genes)

# Analisando os dados:

# 2 NA 4

# O resultado correspondente a "PTEN", no caso "NA", significa que o elemento buscado não tem nenhuma correspondência no vetor "genes"

# Ao tentarmos fazer a indexação do vetor "genes" usando o "match" iremos receber a seguinte resposta: "TP53" "NA" "MYC", isso nos mostra que um dos elementos que buscamos, "PTEN" que recebeu "NA", não esta presente no conjunto do objeto "genes".

## Exercício 5
# Dados base:
genes_conhecidos <- c("BRCA1", "TP53", "EGFR", "MYC")
genes_amostra <- c("TP53", "PTEN", "MYC", "ALK")

# Analisando os dados:

genes_amostra %in% genes_conhecidos # FALSE  TRUE FALSE  TRUE

# Interpretamos o resultado da seguinte maneira: TRUE indica que o gene está presente nos dois grupos, FALSE mostra que essa correspondência não existe

genes_amostra[genes_amostra %in% genes_conhecidos] # "TP53" "MYC" 

## Exercício 6
# Dados base:
referencia <- c("A", "B", "C", "D", "E")
amostra <- c("D", "A", "X")

# Analisando os dados:

match(amostra, referencia) # 4 1 NA

amostra %in% referencia # TRUE TRUE FALSE

# A principal diferença entre as respostas é a seguinte, o "match" nos entrega a posição onde os elementos de amostra estão dentro da referencia. Enquanto o "%in%" indica se os elementos da amostra também estão contidos dentre os elementos de referencia.

## Exercício 7
# Dados base:
library(dslabs)
rate <- murders$total / murders$population * 100000
estados <- c("New York", "Florida", "Texas")

# Analisando os dados:

posicoes <- match(c("New York", "Florida", "Texas"), murders$state) # 33 10 44

rate[posicoes] # 2.667960 3.398069 3.201360

estados %in% murders$state # TRUE TRUE TRUE

## Exercício 8
# Dados base:
genes_referencia <- c("BRCA1", "TP53", "EGFR", "MYC", "KRAS", "PTEN")
genes_amostra <- c("TP53", "MYC", "ALK", "BRCA1")

# Analisando os dados:

genes_amostra %in% genes_referencia # TRUE  TRUE FALSE  TRUE

pertence_referenca <- genes_amostra[genes_amostra %in% genes_referencia] # "EGFR"

match(pertence_referenca, genes_referencia) # 3

# which() retorna as posições dos valores TRUE de um vetor lógico. Essas posições podem então ser utilizadas para selecionar os elementos correspondentes.