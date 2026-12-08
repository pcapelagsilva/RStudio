### ETAPA 1 ###

## Exercício 1
# Dados base:
valores <- c(12, 5 ,18, 3, 9, 21)

# Analisando os dados:

valores <= 9

FALSE FALSE FALSE FALSE  TRUE FALSE

valores[valores == 9]

## Exercício 2
# Dados base:
valores <- c(12, 5, 18, 3, 9, 21)

# Analisando os dados:
indice <- valores <= 10

sum(indice)

# O sum() consegue contar os elementos verdadeiros porque o vetor lógico é convertido para numérico, no qual Verdadeiros são iguais a 1 e Falsos são iguais a 0. Portanto, ao somarmos, estamos basicamente contando os casos que são verdadeiros.

## Exercício 3
# Dados base:
library(dslabs)

# Analisando os dados:
rate <- murders$total / murders$population * 100000

murders$state[murders$region == "West" & rate <= 1]

## Exercício 4
# Dados base:
library(dslabs)

rate <- murders$total / murders$population * 100000

murders$state[murders$region == "West" & rate <= 1]

# Analisando os dados:
index <- murders$state[murders$region == "West" & rate <= 1]

sum(index)

# O resultado do sum(index) corresponde à quantidade de estados selecionados por conta do vetor lógico ser convertido para numérico (1 = TRUE e 0 = FALSE) e soma os resultados.

# A vantagem de armazenar a condição em um index é deixar o código mais dinâmico e rápido.

## Exercício 5
# Dados base:
x <- c(FALSE, TRUE, FALSE, TRUE, TRUE, FALSE)
state <- murders$state

# Analisando os dados:
which(x)

# O x mostra todos os elementos, enquanto o which(x) nos mostra as posições daqueles que tiveram o resultado igual a TRUE

which(state == "Massachusetts")

## Exercício 6
# Dados base:
library(dslabs)
state <- murders$state

# Analisando os dados:
match(c("New York", "Florida", "Texas"), state)

state[match(c("New York", "Florida", "Texas"), state)]

estados <- c("Boston", "Dakota", "Washigton")

## Exercício 7
# Dados base:
x <- c("a", "b", "c", "d", "e")
y <- c("a", "d", "f")

# Analisando os dados:

y %in% x

# O resultado possui TRUE e FALSE porque ele indica o que existe em ambos os grupos

estados %in% murders$state

## Exercício 8
# Dados base:


# Analisando os dados:

# A) murders$state <= 1
# B) sum()
# C) which()
# D) match(c("New York", "Florida", "Texas"), murders$state)
# E) %in%

## Exercício 9
# Dados base:
library(dslabs)
# estados ao oeste que tenham taxa de homicídios menor igual a 1

# Analisando os dados:
rate <- (murders$total / murders$population) * 100000

murders$state[rate <= 1 & murders$region == "West"]


match(c("Hawaii", "Idaho", "Oregon", "Utah", "Wyoming"), murders$state)

murders$state[rate <= 1 & murders$region == "West"] %in% murders$state
