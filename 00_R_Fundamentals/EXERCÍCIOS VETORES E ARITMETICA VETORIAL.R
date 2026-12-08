### ETAPA 1 ###

## Exercício 1
# Dados base:
x <- c(31, 4, 15, 92, 65)

# Analisando os dados:
sort(x)

order(x)

rank(x)


## Exercício 2
# Dados base:
x <- c(31, 4, 15, 92, 65)

# Analisando os dados:

a) sort()
b) order()
c) rank()

## Exercício 3
# Dados base:
x <- c(31, 4, 15, 92, 65)
index <- order(x)

# Analisando os dados:

x[index]


### ETAPA 2 ###

## Exercício 1
# Dados base:
homicidios <- c(120, 80, 150, 60)
regioes <- c("A", "B", "C", "D")

# Analisando os dados:
max(homicidios)

which.max(homicidios)

regioes[which.max(homicidios)]

## Exercício 2
# Dados base:
homicidios <- c(120, 80, 150, 60)
regioes <- c("A", "B", "C", "D")

# Analisando os dados:
min(homicidios)

which.min(homicidios)

regioes[which.max(homicidios)]

## Exercício 3
# Dados base:
regioes <- c("A", "B", "C", "D")
homicidios <- c(120, 80, 150, 60)

# Analisando os dados:
order(regioes)
order(homicidios)
index_homicidios <- order(homicidios)
sort(index_homicidios)

regioes[index_homicidios]
homicidios[index_homicidios]

### ETAPA 3 ###

## Exercício 1
# Dados base:
alturas <- c(65, 69, 72, 67)

# Analisando os dados:
alturas * 2.54
alturas - 69

## Exercício 2
# Dados base:
homicidios <- c(120, 80, 150, 60)
populacao <- c(200000, 50000, 500000, 30000)

# Analisando os dados:

taxas <- (homicidios / populacao) * 100000

(120 / 200000) * 100000

## Exercício 3
# Dados base:
homicidios <- c(120, 80, 150, 60)
populacao <- c(200000, 50000, 500000, 30000)

# Analisando os dados:



### ETAPA 4 ###

## Exercício 1
# Dados base:
regioes <- c("A", "B", "C", "D")
taxas <- c(60, 160, 30, 200)

# Analisando os dados:
index_taxas <- order(taxas, decreasing = TRUE)

regioes[index_taxas]

taxas[index_taxas]
  
## Exercício 2
# Dados base:
regioes <- c("A", "B", "C", "D")
taxas <- c(60, 160, 30, 200)

# Analisando os dados:
regioes[order(regioes, decreasing = TRUE)][1:2]

taxas[order(taxas, decreasing = TRUE)][1:2]

## Exercício 3
# Dados base:
regioes <- c("A", "B", "C", "D", "E")
homicidios <- c(90, 140, 70, 200, 100)
populacao <- c(150000, 70000, 350000, 500000, 40000)

# Analisando os dados:
taxas <- (homicidios / populacao) * 100000

max(homicidios)
regioes[order(max(homicidios))]

max(taxas)
regioes[order(max(taxas))]

index_taxas <- order(taxas, decreasing = TRUE)

sort(regioes)
sort(taxas)

regioes[order(regioes, decreasing = TRUE)][1:2]

# A classificação por taxa e quantidade absoluta se difere por que, como já sabemos, o tamanho da população varia diretamente a taxa de homicidios.