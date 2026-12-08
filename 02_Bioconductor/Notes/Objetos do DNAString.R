library(Biostrings)

# Definindo um DNAString
dna <- DNAString("TCGAGCAAT")
dna

# Medindo o comprimento do DNAString para contar seu número de bases
length(dna)

# Nem todos os caracteres são permitidos em objetos DNAString. Definir um DNAString com caracteres inválidos resultará em um erro.
DNAString("JQX") # exemplo de bases inválidas

# Na prática, os caracteres mais comuns em DNAStrings são as quatro bases (A, C, T, G), o coringa para bases desconhecidas (N) e o hífen, que representa uma lacuna (-).
# Letras do código genético IUPAC estendido são permitidas, mas são raramente encontradas em dados de sequenciamento.
DNAString("NNNACGCGC-TTA-CGGGCTANN")

# Podemos indexar um DNAString por meio de colchetes "[]" para extrair uma substring.
dna[4:6]

# Pode ser que precisemos converter DNAStrings de volta em strings de caracteres, para que possamos manipulá-las no R. Para isso usaremos a função "as.character"
as.character(dna)