### VISUALIZAÇÃO EXPLORATÓRIA DE DADOS EM R ###

# Dados Base:

library(dslabs)
data(murders)

# Taxa de homicídos por 100 mil habitantes
rate <- murders$total / murders$population * 100000

# População em milhões
population_in_millions <- murders$population / 1000000

## EXERCÍCIO 1:
# Analisando os dados:

plot(population_in_millions, murders$total)

# Sim, existe uma tendência do aumento do número de homícidios conforme a população aumenta.

# Não, essa afirmação é incorreta, a taxa de homicídios deve ser comparada a população de maneria direta não em proporção.

## EXERCÍCIO 2:
# Analisando os dados:

plot( population_in_millions, murders$total, 
      xlab = "População (milhões)",
      ylab = "Total de homicídios",
      title("População versus total de homicídios"))

## EXERCÍCIO 3:
# Analisando os dados:

hist(rate)

# Os valores estão concentrados no intervalo de 0 a 5 (aproximadamente).

# Sim, a distribuição apresenta um valor extremo em 15

# O histograma nos apresenta uma visão mais detalhada de um dos nossos objetos, no caso o rate - taxa de homicídios, enquanto o gráfico de dispersão nos mostra a comparação entre dois objetos (rate e populatio_in_million).

## EXERCÍCIO 4:
# Analisando os dados:

which.max(murders$total)

murders$state[which.max(murders$total)]

rate[which.max(murders$total)]

# Identificar um valor durante a exploração de dados é de extrema importância para que consiguemos analisar o gráfico da maneira correta e, assim, descobrir onde a anomalias na amostra.

## EXERCÍCIO 5:
# Analisando os dados:

boxplot(rate ~ murders$region, data = murders)

# A região com a taxa mais elavada é a região "South".

# Este traço escuro representa a mediana dos dados daquela região.

# Esses pontos fora das caixas representam "outliers" (ou valores discrepantes); Eles são valores atípicos e extremos.

## EXERCÍCIO 6:
# Dados BAse:
genes <- c("BRCA1", "TP53", "EGFR", "MYC", "KRAS", "PTEN")

expressao <- c(12, 45, 18, 80, 25, 10)

# Analisando os dados:

plot(1:length(genes), expressao,
     xlab = "Posição do gene",
     ylab = "Expressão gênica",
     main = "Expressão por gene",
     xaxt = "n")

axis(1, at = 1:length(genes), labels = genes)

hist(expressao)

genes[which.max(expressao)]

# O histograma resume os valores numéricos, enquanto o gráfico de dispersão permite observar cada observação individualmente.