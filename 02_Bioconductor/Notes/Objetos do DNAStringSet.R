library(Biostrings)

## FUNDAMENTOS DOS DNAStringSet ##

# Definindo um DNAStringSet
set1 <- DNAStringSet(c("TCA", "AAATCG", "ACGTGCCTA", "CGCGCA", "GTT", "TCA"))
set1

# Extraindo um subconjunto de sequências
set1[2:3]

# Extraindo uma sequência como um único DNAString
set1[[4]]

# Número de DNAStrings no conjunto
length(set1)

# Tamanho de cada DNAString
width(set1)

# Detectando quais sequências estão duplicadas
duplicated(set1)

# Mantendo apenas sequências únicas
unique(set1)

# Extraindo as sequências em ordem alfabética
sort(set1)
