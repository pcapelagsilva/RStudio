library(Biostrings)

## OPERAÇÕES MAIS COMUNS USADAS NO DNAStrings ##

# Criando uma DNAString
dna_seq <-  DNAString("ATCGCGCGCGGCTCTTTTAAAAAAACGCTACTACCATGTGTGTCTATC")
dna_seq

## ANALISANDO A DNAString

# Contando bases na sequência
frequencia_de_A <- letterFrequency(dna_seq, "A")
frequencia_de_C <- letterFrequency(dna_seq, "C")
frequencia_de_T <- letterFrequency(dna_seq, "T")
frequencia_de_G <- letterFrequency(dna_seq, "G")
frequencia_de_N <- letterFrequency(dna_seq, "N")
frequencia_de_hifen <- letterFrequency(dna_seq, "-")

# Contando uma base ou outra na sequência
frequencia_de_GC <- letterFrequency(dna_seq, "GC")

# Frequência de todos os dinucleotídeos
numero_de_dinucleotídeos <- dinucleotideFrequency(dna_seq)

# Frequência de todos os trinucleotídeos
numero_de_trinucleotídeos <- trinucleotideFrequency(dna_seq)

## CONVERTENDO DNAStrings

# Encontrando a fita complementar reversa
fita_reversa_complementar <- reverseComplement(dna_seq)

# Tradução para aminoácidos
traducao_em_aminoacido <- translate(dna_seq)
