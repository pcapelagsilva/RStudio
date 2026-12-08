library(Biostrings)

## CORRESPONDÊNCIA E CONTAGEM COM BIOSTRINGS ##

## Contando e localizando em BioStrings individuais

# Criando uma DNAString
dna_seq <- DNAString("ATCGCGCGCGGCTCTTTTAAAAAAACGCTACTACCATGTGTGTCTATC")
dna_seq

# Contando quantas vezes um par ocorre
countPattern("CG", dna_seq)

# Local em que o par ocorre
matchPattern("CG", dna_seq)

# Local inicial do padrão
start(matchPattern("CG", dna_seq))

# Localizar padrões de qualquer tamanho
matchPattern("CTCTTTTAAAAAAACGCTACTACCATGTGT", dna_seq)

# Verificando o padrão e seu complemento reverso
countPattern("TAG", dna_seq)
countPattern(reverseComplement(DNAString("TAG")), dna_seq)

## Contando e localizando em conjuntos de BioStrings

# Criando uma DNAString
set2 <- DNAStringSet(c("AACCGGTTTCGA", "CATGCTGCTACA", "CGATCGCGCCGG", "TACAACCGTACA"))
set2

# Contagem de pares "CG" para todo o DNAStringSet
vcountPattern("CG", set2)

# Localizando padrões em várias BioStrings
vmatchPattern("CG", set2)

# Acessando correspondências para o primeiro elemento do DNAStringSet
vmatchPattern("CG", set2)[[1]]
