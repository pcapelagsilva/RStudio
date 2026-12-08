# 1. Garantir que o pacote devtools está instalado (caso dê erro na linha 1)
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# 2. Carregar o pacote devtools
library(devtools)

# 3. Instalar o pacote do GitHub (se já tiver instalado, podes comentar esta linha nas próximas vezes)
install_github("genomicsclass/ERBS")

# 4. Carregar a biblioteca do pacote ERBS
library(ERBS)

# 5. Carregar o conjunto de dados da linha celular de origem hepática
data(HepG2) # cell line of liver origin

# 6. Visualizar os dados carregados
HepG2