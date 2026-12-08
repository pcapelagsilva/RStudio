## DNAString, DNAStringSet e Obtenção de sequências ##
# -=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
library(Biostrings)
# -=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
## Parte I - Objetos DNAString
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## EXERCÍCIO 1 - Criação e Propriedades

dna1 <- DNAString("ATGCGTACGTTAG")
dna2 <- DNAString("GGCATTAAC")

class(dna1) # DNAString

length(dna1) # 13
length(dna2) # 9

# O "length" conta quantas bases a string possui e nos devolve o resultado como um número, por exemplo dna = ATCG -> length(dna) = 4, enquanto o "as.character" nos apresenta as bases em si, letra por letra, por exemplo dna = ATCG -> as.character(dna) = "ATCG"

dna_novo <- DNAString("ATGXZ") # Se criamos um "DNAString" com uma sequência igual a "ATGXZ", recebemos um erro como resposta porque "X" não é um caracter aceitável para sequências de DNAString.

## EXERCÍCIO 2 - Indexação e Conversão

head(dna1)[1:5] # ATGCG

subseq(dna1, 4, 9) # CGTACG

subseq(dna1)[9] # G

str_convencional <- as.character(dna1) # "ATGCGTACGTTAG"
class(str_convencional) # character


# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte II - Objetos DNAString
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## EXERCÍCIO 3 - Construção de conjuntos

set1 <- DNAStringSet(c(
  "TCA",
  "ATTGCGTAA",
  "GTT",
  "TCA",
  "AGCGCGCATGATATTAA",
  "CGAT"
))

class(set1) # DNAStringSet

length(set1) # 6

width(set1) # 3 9 3 3 17 4

# O "length()" no entrega o número de sequências quo conjunto possui, enquanto o "width()" resulta no número de bases que cada sequência do conjunto possui.

## EXERCÍCIO 4 - Extração de sequências

set1[2:4] # [1] 9 ATTGCGTAA | [2] 3 GTT | [3] 3 TCA

set1[[4]] # seq: TCA

# A diferença de um colchetes único para o duplo é 1 colchetes simples filta e exporta conjuntos, enquanto o colchetes duplos analisam uma sequência isolada.

# O resultado que representa um DNAString indivídual é o resultado da operação com dois colchetes.

## Exercício 5 - Sequências duplicadas e únicas

duplicated(set1) # A única sequência duplicada é a quarta sequência do conjunto ("TCA")

unique(set1) # "TCA" | "ATTGCGTAA" | "GTT" | "AGCGCGCATGATATTAA" | "CGAT"

sort(set1) # "AGCGCGCATGATATTAA" | "ATTGCGTAA" | "CGAT" | "GTT" | "TCA" | "TCA"

# Identificar duplicatas apresenta para nós as sequências que se repetem no conjunto, enquanto remover duplicatas retira uma das sequências que se repete.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte III - Operações em DNAString e DNAStringSet
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## EXERCÍCIO 6 - Frequência de nucleotídeos

dna_seq <- DNAString("ATGCGCGTAATCG-NNATGC")

letterFrequency(dna_seq,"A") # 4

letterFrequency(dna_seq,"T") # 4

letterFrequency(dna_seq, c("A", "T", "C", "G")) # 4 4 4 5

letterFrequency(dna_seq, c("N", "-")) # 2 1

# A base mais frequente nessa sequência é a Guanina (G)

## Exercício 7 - Frequência de combinações

letterFrequency(dna_seq, "GC") # 9

letterFrequency(dna_seq, "AT") # 8

# O segundo termo da função é quem determina o que será lido, assim, se colocarmos dois termos, ele nos apresenta quantos de cada há de maneira unificada.

## Exercício 8 - Dinucleotídeos e Trinucleotídeos

dinucleotideFrequency(dna_seq) # AA = 1 | AC = 0 | AG = 0 | AT = 3 | CA = 0 | CC = 0 | CG = 3 | CT = 0 | GA = 0 | GC = 3 | GG = 0 | GT = 1 | TA = 1 | TC = 1 | TG = 2 | TT = 0

# Os dinucletídeos mais frenquentes na fita são AT, CG, GC.

trinucleotideFrequency(dna_seq)

# A diferença no calculo das tuas frequências (dinucletídeos e trinucletídeos) se dá pela probabilidade de ligações que as bases tem, desta forma, estatísticamente, três bases possuem mais probabilidades estatísticas de formarem diferentes ligações em comparação aos dinucletídeos que possuem apenas duas bases.

## Exercício 9 - Complemento reverso

reverseComplement(dna_seq) # GCATNN-CGATTACGCGCAT

as.character(reverseComplement(dna_seq)) # "GCATNN-CGATTACGCGCAT"

# A diferença entre a fita original e a fita complementar reversa se dá, principalmente, pelo sentido de leitura da mesma. A fita complementar apenas troca as bases mantendo a mesma ordem da esquerda para direita, porém, a fita complementar reversa faz a mesma troca e depois inverte a sequência, respeitando assim o sentido biológico.

# O sentido de leitura é importante na análise genômica pois tanto a biologia quanto os algritmos de leitura fazem a leitura do DNA exclusivamente no sentido "5' -> 3'", alterar esse sentido de leitura altera completamente o significado biológico da amostra podendo gerar proteínas totalmente diferentes ou impedindo que enzimas funcionem.

## Exercício 10 - Tradução

dna_coding <- DNAString("ATGGCTTTTGAATAG")

translate(dna_coding) # MAFE*

codons(dna_coding) # 5 codons: ATG (1 a 3) | GCT (4 a 6) | TTT ( 7 a 9) | GAA (10 a 12) | TAG (13 a 15)

start_codons <- matchPattern("ATG", dna_seq) # 2 start códons = ATG
start_codons

end_codons_TAA <- matchPattern("TAA", dna_seq)
end_codons_TAG <- matchPattern("TAG", dna_seq)
end_codons_TGA <- matchPattern("TGA", dna_seq)
end_codons_TAA # 1 stop códon TAA
end_codons_TAG # 0 stop códon TAG
end_codons_TGA # 0 stop códon TGA

# A tradução necessita de trincas de nucleotídeos pois a tradução depende da leitura em códons (trincas) logo, o código genético combina 4 tipos de nucletídeos para codificar 20 aminoácidos diferentes, e o número mínimo de bases por grupo para atingir esta variedade é, justamente, três. 

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte IV - Correspondência e Contagem de padrões
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 11 - Contagem de padrões

dna_seq_mod_IV <- DNAString("ATGCGCGTAATCGATGCGCGT")

countPattern("CG", dna_seq_mod_IV) # 5

countPattern("ATG", dna_seq_mod_IV) # 2

countPattern("GCG", dna_seq_mod_IV) # 4

# A diferença entre procurarmos um dinucleotídeo e um padrão de três bases se dá na estrutura que cada padrão representa biológicamente. Buscar por um dinucleotídeo serve para analises de característias químicas, estruturais e regulatórias do DNA, equanto, ao buscarmos por trinucleotídeos normalmente foca na codificação de proteínas e na fase de leitura (reading frame).

## Exercício 12 - Localização de padrões

matchPattern("CG", dna_seq_mod_IV) # CG (4 a 5, 6 a 7, 12 a 13, 17 a 18, 19 a 20)

start(matchPattern("CG", dna_seq_mod_IV)) # 4 | 6 | 2 | 17 | 19

matchPattern("ATG", dna_seq_mod_IV) # ATG (1 a 3, 14 a 16)

# Ao usarmos o "countPattern()" recebemos quantas vezes determinado número de códons, bases, etc aparecem na sequência, enquanto ao usarmos o "matchPattern()" ele compara e o que queremos com o que existe na fita e nos indica a localização de cada códon, base, etc da sequência, indicando sua posição de início e seu fim.

## Exercício 13 - Busca na fita complementar reversa

countPattern("TAG", dna_seq_mod_IV) # 0

reverseComplement(DNAString("TAG")) # CTA

countPattern(reverseComplement(DNAString("TAG")), dna_seq_mod_IV) # 0

# A análise de motivos de ligação deve considerar as duas orientações da fita pois as proteínas reguladoras (como fatores de transcrição) interagem fisicamente com a dupla hélice do DNA podendo reconhecer um motivo funional tanto na fita senso (5' -> 3') quanto na fita antissenso (3' -> 5').
# Desta forma, como os bancos de dados e arquivos armazenam apenas uma das fitas como referência, ignorar a fita oposta faz com que perdamos metade dos sítios de ligação reais do genoma.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte V - Operações com conjuntos de sequências
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 14 - Contagem em múltiplas sequências 

set2  <- DNAStringSet(c(
  "ATGCGCGT",
  "CGATCGAT",
  "TTACGCGC",
  "GCGATGCA",
  "ATATATAT"
))

vcountPattern("CG", set2) # 2 2 2 1 0

sum(vcountPattern("CG", set2)) # 7

# As sequências que possuem a maior quantidade de "CG" são: "ATGCGCGT", "CGATCGAT", "TTACGCGC",

# A função "countPattern()" não é a ideal para contarmos a ocorrência de algo diretamente em um DNAStringSet pois ela faz a contagem diretamente em apenas uma fita, deixando as demais de lado.

## Exercício 15 - Localização de múltiplas sequências

vmatchPattern("CG", set2)

vmatchPattern("CG", set2)[[1]] # 4 5 2 | 6 7 2

vmatchPattern("CG", set2)[[3]] # 4 5 2 | 6 7 2

# A diferença entre "vcountPattern()" e "vmatchPattern()" é a mesma que falamos entre "countPattern()" e "matchPattern()", ou seja, uma nos devolve o total do que queremos na sequência e a outra nos devolve a localização do que queremos dentro da fita.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte VI - Obtendo sequências de regiões genômicas
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 16 - Preparação dos dados:

library(ERBS)
library(BSgenome.Hsapiens.UCSC.hg19)

data(HepG2)
HepG2

class(HepG2) # GRanges

granges(HepG2) # 303 Ranges

data(Hsapiens)
Hsapiens

class(Hsapiens) # BSgenome

# A diferença entre HepG2 e Hsapiens é a seguinte: o HepG2 contém apenas um "mapa de endereços" (coordenadas) de onde uma proteína se ligou ao DNA durante um experimento, enqunato o Hsapiens seria o "livro completo" contendo todas as bases reais do genoma humano.

## Exercício 17 - Acesso à sequência de um cromossomo

Hsapiens$chr17 # seq: AAGCTTCTCACCCTGTTCCTGCAT...GTGGTGTGTGGGTGTGGGTGTGGT"

class(Hsapiens$chr17) # DNAString

length(Hsapiens$chr17) # 81195210

# O objeto Hsapiens é de extrema importância para obtermos sequências correspondentes a regiões genômicas pois esse arquivo possui o genoma humano por completo.

## Exercício 18 - Obtenção das sequências dos picos

hepseq <- getSeq(Hsapiens, HepG2)
hepseq

class(hepseq) # DNAStringSet

# Foram obtidas 303 sequências

# Cada elemento de hepseq representa a sequência real de DNA (nucleotídeos A, T, C, G) correspondente a uma das regiões genômicas (sítios de ligação) registradas no objeto HepG2.

# O resultado da classe de "hepseq" é um DNAStringSet e não um DNAString pois ele representa um conjunto de sequências e não uma em específico.

## Exercício 19 - Criação de um controle negativo

rhepseq <- getSeq(Hsapiens, shift(HepG2, 100000))

# O "shift()" nada mais faz do que deslocar a sequência o número de bases que desejamos, no casom, 100000

# A finalidade de criarmos um "rhepseq" é criar um conjunto de sequências de controle negativa (background) para comparar estatisticamente com as sequências reais de ligação (hepseq)

# Porque um deslocamento de 100.000 pares de bases (100 kb) é grande o suficiente para tirar as coordenadas de dentro dos sítios específicos de ligação da proteína (os picos do ChIP-seq), mas pequeno o suficiente para manter o mesmo contexto genômico local (mesmo cromossomo, composição de bases regional e estrutura da cromatina semelhante). Assim, essas regiões representam o "ruído de fundo" (background) natural daquela vizinhança do genoma onde a proteína não se ligou.

# Manter o mesmo comprimento (width) garante uma comparação estatística justa e livre de viés de tamanho, pois sequências mais longas têm naturalmente maior probabilidade de conter qualquer padrão ou motivo por puro acaso. 

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte VII - Busca por motivos de ligação
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 20 - Busca do motivo nas reigões de ligação

mot <- DNAString("TCAAGGTCA")

vcountPattern(mot, hepseq)

sum(vcountPattern(mot, hepseq)) # 20

# Utilizamos "vcountPattern" ao invés de "countPattern()" porque estamos contando o quantas vezes este motivo aparece dentro de um conjunto de regiões de ligação, assim precisando comparar com todas as sequências do conjunto e não com apenas uma delas.

# Dizer que "TCAAGGTCA" é um 9-mer significa simplesmente que se trata de uma subsequência contínua composta por exatamente 9 nucleotídeos (letras) de comprimento.

## Exercício 21 - Considerando a fita complementar reversa

vcountPattern(mot, hepseq)

vcountPattern(mot, rhepseq)

sum(vcountPattern(mot, hepseq), vcountPattern(mot, rhepseq)) # 22

# Devemos considerar as duas orientações da fita de DNA para que não percamos nenhum possível sítio de ligação da fita, independente do sentido em que ela será lida (senso ou antissenso)

## Exercício 22 - Comparação com o controle negativo

vcountPattern(mot, rhepseq)
sum(vcountPattern(mot, rhepseq)) # 2

# Ao comparármos o número de ocorrências do motivo (mot) na sequência real (hepseq) e na sequências reversa (rhepseq), vemos que existe uma difereça de 18 ocorrências (20 no hepseq e 2 no rhepseq)

enriquecimento = sum(vcountPattern(mot, hepseq)) / sum(vcountPattern(mot, rhepseq))
enriquecimento # 10

# Um enriquecimento elevado como o nosso (muito acima de 1) sugere que o motivo não ocorreu por acaso, mas funciona como o sítio específico de reconhecimento onde a proteína (o receptor de estrogênio) se ancora no DNA.

# Essa comparação é considerada uma verificação de pausibilidade (sanity check) e não uma prova definitiva de ligação, pois funciona mostrando que os dados experimentais possuem um sentido biológico e não são apenas um ruído aleatório. Isso ocorre porque uma análise puramente computacional da sequência de DNA não comprova o que realmente acontece fisicamente dentro da célula viva.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte VIII - Exercício integrador
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
# Exercício 23 - Análise de enriquecimento de um motivo de ligação

# CARREGANDO OS PACOTES NECESSÁRIOS
library(ERBS)
library(BSgenome.Hsapiens.UCSC.hg19)
library(Biostrings)
library(GenomicRanges)

# ACESSANDO AS REGIÕES GENÔMICAS DE HepG2
data(HepG2)
HepG2

# OBTENDO AAS SEQUÊNCIAS CORRESPONDENTES
hepseq_23 <- getSeq(Hsapiens, HepG2)
hepseq_23

# CRIANDO UM CONTROLE NEGATIVO
rhepseq_23 <- getSeq(Hsapiens, shift(HepG2, 100000))
rhepseq_23

# DEFININDO UM MOTIVO DE LIGAÇÃO
motivo <- DNAString("TCAAGGTCA")
motivo

# CONTANDO AS OCORRÊNCIAS DO MOTIVO NAS SEQUÊNCIAS EXPERIMENTAIS
cont_hep_direta <- vcountPattern(motivo, hepseq_23)
cont_hep_direta

# CONTANDO AS OCORRÊNCIAS DO MOTIVO NO COMPLEMENTO REVERSO
cont_hep_reversa <- vcountPattern(motivo, reverseComplement(hepseq_23))
cont_hep_reversa

# CONTANDO AS OCORRÊNCIAS DO MOTIVO NO CONTROLE NEGATIVO
cont_rhep_direta <- vcountPattern(motivo, rhepseq_23)
cont_rhep_reversa <- vcountPattern(motivo, reverseComplement(rhepseq_23))
cont_rhep_direta
cont_rhep_reversa

# CALCULANDO O TOTAL DE OCORRÊNCIAS EM CADA GRUPO
total_hepseq_23 <- sum(cont_hep_direta) + sum(cont_hep_reversa)
total_rhepseq_23 <- sum(cont_rhep_direta) + sum(cont_rhep_reversa)
total_hepseq_23
total_rhepseq_23

# CALCULANDO O ENRIQUECIMENTO DO MOTIVO NAS REGIÕES EXPERIMENTAIS EM RELAÇÃO AO CONTROLE
enriquecimento_23 <- total_hepseq_23 / total_rhepseq_23
enriquecimento_23

cat("Total em HepG2 (experimental):", total_hepseq_23, "\n")
cat("Total em controle (deslocado):", total_rhepseq_23, "\n")
cat("Enriquecimento:", round(enriquecimento_23, 2), "\n")

# Significa que a presença de "TCAAGGTCA" nos picos não são por acaso, e sim uma característica estrutural enriquecida especificamente nos locais onde a proteína interagiu com o DNA. Como "rhpeseq_23" tem o mesmo tamanho e contexto genômico local, o excersso de ocorrências em "hepseq_23" indica uma seleção biológica por esse padrão específico.

# Como o motivo ("TCAAGGTCA") corresponde a sequência de reconhecimento clássica de Estrogênio (Estrogen Response Element - ERE half-site) conhecida na literatura para receptores nucleares de estrogênio, encontrar um alto enriquecimento desse padrão validabiologicamente o experimento de ChIP-seq. Demonstrando que os picos detectados não são meros artefatos técnicos do sequenciamento, mas sítios reais onde o receptor de estrogênio (ou seu complexo proteico) foi recrutado.

# A busca por uma string exata e fixa sem tolerância a variações possui limitações como a falta de flexibilidade (degeneração), ignora possíveis afinidades relativas e viés de conhecimento prévio.

# Algumas das ferramentas e abordagens avançadas que poderiam ser usadas na descoberta de motivos de ligação são: A matrizes de Peso posicional - PWMs (Usa uma matriz de probabilistica que atribui diferentes pesos para cada base em cada posição do motivo, nos permitindo encontrar variações degeneradas), Descoberta de motivos de novo (varrem a sequência dos picos atrás de padrões super-representados automaticamente, como MEME, HOMER ou pacotes do Bioconductor como rGADEM e BCRANK) e a visualização com Sequence Logs (representa graficamente a conservação e o conteúdo de informação de cada posição do motivo descoberto).