## ExpressionSet, SummarizedExperiment e Análise de dados genômicos ##
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-#
# Instalando pacotes:
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
mat <- matrix(runif(2000 * 3, min = 50, max = 5000), nrow = 2000, ncol = 3)
colnames(mat) <- c("amostra1.CEL", "amostra2.CEL", "amostra3.CEL")
if (!require("affydata", quietly = TRUE)) BiocManager::install("affydata", update = FALSE, ask = FALSE)
data(Dilution)
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
BiocManager::install("affydata")
BiocManager::install("parathyroidSE", type = "source")
install.packages(
  "https://bioconductor.org/packages/3.19/data/experiment/src/contrib/parathyroidSE_1.42.0.tar.gz",
  repos = NULL,
  type = "source"
)
BiocManager::install("TxDb.Dmelanogaster.UCSC.dm3.ensGene", update = FALSE, ask = FALSE)
library(Biostrings)
library(Biobase)
library(affy)
library(limma)
library(Rsamtools)
library(parathyroidSE)
library(GenomicAlignments)
library(TxDb.Dmelanogaster.UCSC.dm3.ensGene)
library(GEOquery)
library(AnnotationDbi)
data("parathyroidGenesSE")
data(sample.ExpressionSet)
data(affybatch.example)
extdata <- system.file("extdata", package = "parathyroidSE")
caminhos_bam <- list.files(extdata, pattern = "\\.bam$", full.names = TRUE)
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte I - Classe ExpressionSet
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## EXERCÍCIO 1 - Conceitos fundamentais:

# A finalidade de ExpressionSet é armazenar, integrar e gerenciar de maneira sincronizada todos os dados de um experimento em um único objeto. Isso evita com que erros de desalinhamento ocorram ao filtrarmos ou reogarnizarmos amostras e genes, mantendo matrizes de expressão e metadados sempre conectados.

# Este pacote é definida e disponibilizada pelo pacote "Biobase".

# Essa classe tem como principal utilidade experimentos de microarrays, além de também poder ser aplicadas a dados de expressão já normalizados e resumidos.

# Features (linhas) são as entidades moleculares que são medidas ou quantificadas, como os genes, trasncritos, sondas/probes ou proteínas, enquanto os Samples (colunas) representam amostras biológicas, indivíduos, condições experimentais ou réplicas avaliadas em estudos.

# As três principais estruturas de dados de um experimento genômico são a Matriz de ensaio (Assay data), os Metadados das amostras (Phenotype data - phenoData) e os Metadados das features (Feature data - featureData).

## EXERCÍCIO 2 - Dimensões e expressão gênica:
e <- sample.ExpressionSet

dim(e) # retorna a dimensão/tamanho do set
nrow(e) # retorna o número de linhas
ncol(e) # retorna o número de colunas
exprs(e) # retorna os genes expressos do conjunto

# Se dim(e) retornasse um valor igual 9335 x 8, significaria que o conjunto possui 9335 linhas e 8 colunas

exprs(e)[, 1] # Acessa os valores de expressão da primeira amostra

exprs(e)[1, ] # Acessa os valores de expressão da primeira característica

# exprs(e)["NOME_DA_CARACTERISTICA", ] # Acessa uma característica específica através do seu nome

# A diferença entre acessar os dados por posição ou por nome é justamente a especificidade na qual desejamos obter o resultado.

## EXERCÍCIO 3 - Dados fenotípicos:

pData(e) # Nos permite acessar ou modificar os metadadps fenotípicos e experimentais da amostra (phenoData) armazenadas no objeto ExpressionSet
dim(pData(e)) # As linhas do pData() representam as amostras (samples) do exeprimento, enquanto as colunas representam as variáveis fenotípicas, clínicas ou experimentais de cada amostra
names(pData(e))

# Pois cada linha do pData() descreve uma amostra da matriz de expressão (exprs()) onde as amostras ficam em colunas. Isso garante a integridade e o alinhamento dos dados.

# Para vermos os nomes das variáveis da tabela de metadados das amostras, podemos usar funções como "varLabels(e)" que especifíca as listas e rótulos das variáveis fenotípicas e "colnames(pData())" ou "names(pData())" que nos mostram os nomes das colunas do data.frame.

# A variável "characteristics_ch1" representa as características experimentais, clínicas ou biológicas da amostra hibridizada no canal 1, registrada pelo autor do estudo aos submeter os dados aos bancos.

## EXERCÍCIO 4 - Dados de caracterísitcas:

fData(e) # nos permite acessar ou modificar os metadados e anotações biológicas das features armazenadas no featureData do ExpressionSet.
dim(fData(e))
names(fData(e))

# As linhas do fData() representam as características (features) do experimento.

# Porque cada linha de fData(e) contém a anotação correspondente a uma linha específica da matriz de expressão (exprs(e)).

# Nele temos: O Símbolo oficial do gene, identificadores de banco de dados públicos e a localização genômica e descrição funcional.

# Essa informação é importante para que possamos traduzir identificadores técnicos das plataformas para nomes de genes compreensíveis biologicamente, para análises de enriquecimento funcional e para filtragem e controle de qualidade da amostra.

## EXERCÍCIO 5 - Metadados experimentais e anotação:

experimentData(e) # acessa ou modifica metadados descritivos gerais do estudo
annotation(e) # retorna ou define uma string que identifica o nome da plataforma ou do pacote de anotações do Bioconductor

# A diferença entre esses dois dados é que um descreve o contexto humano, administrativo e metodológico do estudo (experimentData) enquanto o outro, annotation, descreve a identidade biológica e técnica da plataforma e das moléculas medidas.

# O annotation é importante para o experimentData pois permite com que nós possamos traduzir os identificadores, atualizar constantemente o genoma e agrupar e fazer análises funcionais.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte II - Importação de dados brutos de microarrays Affymetrix
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 6 - Organização dos Arquivos:
basedir <- "c:/Projeto/Microarray"
tab <- file.path(basedir, "sample_info.txt")

# basedir representa nosso diretório base

# file.path() é utilizado para  encontrar o caminho direto do documento do nosso interesse, neste caso o arquivo "sample_info.txt" dentro do diretório basedir.

# Organizar os caminhos dos arquivos se torna muito importante para dinâmica e simplificação dos estudos, facilitando muito a pesquisa.

# A finalidade de um arquivo de informações de amostra, como o "sample_info.txt", é nos deixar claro quem, onde, qual, de onde vem e foi feita a amostra que estamos usando para o estudo.

## Exercício 7 - Identificação dos arquivos CEL:
fns <- list.celfiles(basedir)
fns

# Os arquivos ".CEL" são arquivos de dados brutos gerados pelo software de análide de imagens dos scanners de microarrays da Affymetrix.

# A finalidade da função "lis.celfiles()" é, justamente, como o próprio nome já nos diz, apresentar os arquivos ".CEL" que existem dentro do nosso diretório.

# A variável "fns" é quem irá diretamente armazenar a lista de arquivos ".cel" do nosso diretório.

all(fns%in%tab) # Verificamos se todos os arquivos ".CEL" que enconramos estão descritos dentro da tabela "tab".

## Exercício 8 - Utilização do operador %in%:
fns_8 <- c("amostra1.CEL", "amostra2.CEL", "amostra3.CEL")

tab_8 <- data.frame(
  arquivo = c("amostra1.CEL", "amostra2.CEL", "amostra3.CEL")
)

fns_8%in%tab_8$arquivo # Retorna: TRUE TRUE TRUE

# Esses significam: TRUE indica que o arquivo ".cel" de fns está contido na tabela "tab", e FALSE indica justamente o contrário.

all(fns_8%in%tab_8$arquivo) # Verifica se todos os arquivos estão presentes na tabela.

# A principal diferença é que o "%in%" responde "está lá?" (retornando TRUE ou FALSE), enquanto o "match()" responde "em qual posição está?" (retornando o número do índice ou NA).

## Exercício 9 - Leitura dos dados brutos:
ab <- ReadAffy(
  filenames = file.path(basedir, tab_8$arquivo)
)

# A função de "ReadAffy()" é justamente ler os arquivos brutos em formato ".CEL" e importá-los ao nosso ambiente R.

# "ab", justamente, representa o o conjunto de arquivos ".CEL" importados à nossa plataforma R.

# Podemos afirmar isso pois as informações fenotípicas fazem parte do arquivo ".CEL", desta forma, "ab" possui uma estrutura interna dedicada aos metadados das amostras, podendo ser acessasa pelo slot "phenoData".

# Os arquivos ".CEL" são os dados brutos individuais armazenados no disco, enquanto o objeto "ab" é a unificação e organização estruturada de todos esses arquivos na memória do R.

## Exercício 10 - Intensidade das sondas:
ab_10.1 <- new("AffyBatch", exprs = mat, nrow = 40, ncol = 50)
ab_10 <- Dilution

pm_data <- pm(ab_10)

dim(pm_data)

# A função "pm()" significa Perfect Match (correspondência perfeita). No pacote affy, o "pm()" fica responsável por extrair as intensidades de fluorescência das sondas cuja sequência de bases é 100% complementar à sequência do transcrito (RNA/cDNA) alvo que buscamos detectar.

# Representa o valor bruto de fluorescência medido pelo scanner naquela sonda específica do chip. Biologicamente, esse sinal reflete a abundância (nível de expressão) do RNA alvo que se hibridizou com a sonda, somado ao ruído de fundo (background) e a eventuais ligações inespecíficas.

# 200000 representa as linhas, representando o total de sondas perfect match individuais presetnas no microarray analisado, enquanto o 6 as colunas são o número total de amostras, arquivos ".cel", carregadas no experimento.

# Porque plataformas como a Affymetrix utilizam uma estratégia de redundância e controle de qualidade chamada probe set.

# O nível de sonda (probe-level) são os dados brutos indivíduais, já o nível de gene (gene-level) são os dados já processados, normalizados e sumarizados onde todos os valores são resumidos em um único valor de expressão para cada gene por amostra.


## Exercício 11 - Relação entre expressão e amostras:
pData(ab_10)
dim(pData(ab_10))

colnames(pm(ab_10))
rownames(pData(ab_10))

# Cada linha de "pData(ab_10)" representa uma amostra diferente, ou arquivo ".CEL", do experimento.

# Cada coluna de "pm(ab_10)" representam justamente uma amostra diferente, ou arquivo ".CEL", do experimento.

# Tanto o "rownames(pData(ab_10))" quanto o "colnames(pm(ab_10))" nos devolvem o mesmo resultado, devendo ser identicos e possuir ordem idêntica.

# Essa correspondência é importante porque garante que os dados numéricos de expressão sejam atribuídos à condição biológica correta durante a análise.

# Quando filtramos ou selecionamos apenas um subconjunto de amostras, o objeto AffyBatch filtra automaticamente tanto a matriz de expressão quanto a tabela, tudo isso de maneria sincronizada.

## Exercício 12 - Pré-processamento com RMA:

# O algoritmo "rma()" é quem realiza a correção de fundo, normalização e sumarização dos dados em nível de sonda para dados em nível de gene.

# O RMA executa três etapas principais em sequência, são elas: Correção do background, Nomralização quantílica (ajusta a distribuição de intensidades entre as amostras, eliminando variações técnicas experimentais) e, por fim, a Sumarização (combina as intensidades normalizadas de um probe set em um valor de expressão por gene).

# A diferença entre os dados em nível de sonda e de gene se dá pela sumarização, os dados em sonda são intensidades brutas indivíduais espalhados antes da sumarizaçõa, já os em nível de genes são o resultado deste sumarização, onde as múltiplas sondas são combinadas em um probe set em um valór unificado de expressão.

# A função "justRMA()" serve para ler arquivos brutos (.CEL) diretamente do disco rígido e já aplicar o pré-processamento RMA, tudo isso em uma etapa única.

# Em determinadas análises, o "justRMA()" se torna conveniente por economizar muita memória RAM do computador e ter um poder de processamento muito veloz em comparação ao demais tipos.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte III - Microarrays Agilent de duas cores
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 13 - Conceitos de arrays de duas cores:

# O pacote que utilizamos para trabalhar com arrays de duas cores é o pacote "limma".

# A principal diferença entre arrays de uma e de duas cores é a forma em que os analisamos, para arrays de duas cores hibridizamos mais de uma amostra simultaneamente em cada chip além de medir a expressão da amostra em relativa. Enquanto em arrays de apenas uma cor hibridizamos apenas uma amostra por vez e fazemos a expressão de maneira absoluta.

# Os canais Red (vermelho) e Green (verde) representam as instensidades de fluorescência emitidas pelos dois corantes usados para marcar as duas amostras que se misturam e hibridizam o mesmo chip.

# Estes arquivos são diferentes pois cada arquivo de leitura, ou seja, cada linha da tabela representa a hibridização de duas amostras distintas no mesmo chip, e não só uma.

## Exercício 14 - Importação dos dados:
targets <- readTargets("TargetBeta7.txt")
rg <- read.maimages(
  targets,
  source = "agilent"
)

# A finalidade de "readTargets()" é ler um arquivo de texto estruturado com os metadados do experimento, e importar estas informações para o R em formato de data.frame.

# O objeto "targets" representa uma tabela dos metadados de "TargetBeta7.txt" em data.frame de metadados e desenho experimental. Onde cada linha corresponde a um chip/arquivo de leitura e as colunas ao nome do arquivo às condições experimentais testadas em cada canal, sendo um guia para "readmimages()" localizar e carregar os dados brutos em ordem.

# A finalidade de "readmimages()" é ler e importar as informações dos dados brutos.

# O "RG" é quem armazena os dados brutos em canais Red e Green.

# Porque diferentes plataformas e softwares de análise de imagem exportam arquivos de texto com layouts, cabeçalhos e nomes de colunas totalmente diferentes.

## Exercício 15 - Transformação de RG para MA:
MA <- normalizeWithinArrays(RG)

# A diferença entre os objetos RG e MA se dá pela classe em que estão os arquivos, o RG pertence a classe RGList, armazenando as intensidades brutas indivíduais, equanto o MA se encontra na classe MAList, armazenando os dados já transformados em escala logarítimica e organizados em medidas comparativas.

# O R representa a intensidade bruta de fluorescência do canal Red.

# O G representa a intesidade bruta de fluorescência do canal Green.

# M significa Minus/Razão Logarítmica, representando a diferença relativa da expressão entre os canais. Já o A é o Avarage/Intensidade média logarítmica, que representa a intensidade média geral de brilho da sonda considerando ambos os canais.

# Transformamos os valores de Red e Green em razões logarítmicas é útil por deixar a interpretação mais simétrica, estabilizar a variância e normalidade, além de permitir com que possamos detectar vieses técnicos.

## Exercício 16 - Gráfico MA e inspeção visual:

# Um gráfico MA nada mais é do que um gráfico de dispersão (scatter plot) usado no controle de qualidade e comparação de expressão gênica, que relaciona a diferença relativa de expressão entre amostras (M) com a intensidade média do sinal delas (A).

# O eixo X representa o valor A, ou seja, a intensidade média logarítmica do sinal dos canais. Já o eixo Y represneta M, que é a razão logarítmica de expressão de diferencial entre os canais.

# A finalidade é realizar um controle de qualidade espacial (visual) da superfície física do chip, reconstruindo a imagem bidimensional do microarranjo a partir das intensidades de fundo (Rb, Gb) ou dos valores de M. 

# A visualização espacial permite detectar falhas físicas e técnicas ocorridas na manipulação ou leitura da lâmina.

# Porque as sondas de diferentes genes são distribuídas de forma aleatória pela superfície do microarranjo. Em um experimento bem-sucedido, não deve existir nenhum padrão geométrico ou regional de brilho na lâmina. Caso isso não ocorra, a variação medida naquela área foi causada por um defeito técnico/físico e não por atividade biológica real, o que distorce os valores de expressão dos genes localizados naquela parte do chip.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte IV - Classe SummarizedExperiment
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## EXERCÍCIO 17 - Conceitos fundamentais

# O "SummarizedExperiment" é uma classe semelhante à "ExpressuinSets", porém formada para acomodar experimentos onde a localização genômica é um aspecto fundamental dos dados. Além de ser útil para armazenar e organizar a matriz de dados experimentais junto aos metadados das amostras e das características genômicas.

# Essa classe é mais comumente utilizada para em dados de sequenciamento de nova geração (NGS), mas pode ser utilizada para armazenar e organizar dados de outros tipos de ensaio.

# A principal diferença entre as duas classe se da pelo que as linhas representam. No "ExpressionSet", as linhas são apenas características genéticas, como features e sondas, enquanto no "SummarizedSet" elas são os intervalos genômicos (genomic ranges) que são representado por um GRanges ou uma GRangeList.

# As linhas representam os genes e as colunas as amostras.

# Porque, em experimentos de sequenciamento (como RNA-seq ou ChIP-seq), as leituras (reads) são alinhadas a coordenadas específicas do genoma de referência. Como o SummarizedExperiment vincula diretamente cada linha da matriz de contagens a um intervalo genômico (rowRanges com cromossomo, início, fim e fita), ele permite realizar operações baseadas em localização e sobreposição genômica de forma integrada aos dados experimentais.

## EXERCÍCIO 18 - Estrutura e dimensões
SE <- parathyroidGenesSE

SE
dim(SE)
assay(SE)

# O objeto "SE" representa um objeto "SummarizedExperiment" contendo os dados resumidos de um experimento de RNA-seq em células humanas, reunindo a matriz de contagem de reads por gene e os metadados da amostra e das coordenadas genômicas.

# Cada linha representa uma característica genômica (feature), neste caso um gene, no qual as coordenadas correspondem a uma coleção de éxons armazenadas em GRanges.

# Cada coluna representa uma amostra

# O "assay()" extrai e acessa a matriz de dados armazenada no objeto "SummarizedExperiment". Neste caso, a matriz "counts" com as contagens brutas de leituras de RNA-seq mapeadas para cada gene da amostra. 

# Significa que o experimento leu 63.193 genes/características genômicas ao longo de 27 amostras.

## EXERCÍCIO 19 - Metadados das amostras
colData(SE)
dim(colData(SE))

# O "colData()" tem como finalidade acessar a tabela de metadados das amostras associadas às colunas do objeto "SummarizedExperiment".

# Ambas possuem a mesma finalidade: Retornar os metadados fenotípicos/experimentais das amostras, sendo o "colData()" usado para a classe "SummartizedExperiment" e o "pData()" para o "ExpressionSet".

# Pois existe uma correspondência de 1 para 1, onde cada linha da tabela de "colData(SE)" possui informações descritivas referentes a uma amostra (coluna) da matriz de dados do "SummarizedExperimnet".

# Essas variáveis definem os grupos de comparação no desenho experimental (design), permitindo agrupar as réplicas biológicas e aplicar testes estatísticos entre as amostras tratadas e o grupo controle (referência) para identificar genes diferencialmente expressos.

## EXERCÍCIO 20 - Regiões genômicas das características
rowRanges(SE)
class(rowRanges(SE))

# A finalidade de "rowRanges()" é acessar e retornar as coordenadas genômicas (cromossomo, início, fim e fita) das características (features) associadas às linhas do SummarizedExperiment (neste exemplo, os genes).

# Porque cada gene é composto por múltiplos intervalos genômicos descontínuos (vários éxons separados por íntrons). Assim, o GRangesList permite agrupar, em cada linha, uma lista contendo todos os intervalos (GRanges) que pertencem àquele gene.

# Representa um gene distinto, armazenando o conjunto de intervalos genômicos correspondentes aos seus éxons.

# Os genes são formados por éxons

# Usar apenas um colchete "[]" serve para abrirmos um subconjunto da lista e retorna um objeto ainda pertencente a classe "GRangeList", enquanto dois colchetes "[[]]" extrai o conteúdo de apenas um elemento específico, retornando um objeto de classe "GRanges".

## EXERCÍCIO 21 - Metadados e reprodutibilidade
metadata(SE)
metadata(rowRanges(SE))

# A função "metadata()" tem como finalidade acessar informações descritivas globais e extras associadas ao objeto, tanto sobre o experimento como um todo quanto sobre a origem e construção das coordenadas genômicas.

# Podem ser armazenadas duas categorias principais: Dados do experimento (MIAME): nome do pesquisador, laboratório, instituição, título, resumo do estudo e informações de contato; e Dados técnicos da anotação: organismo estudado, fonte dos dados (ex.: UCSC, Ensembl), versão do genoma/banco de genes, data de criação do objeto e versões dos pacotes do R/Bioconductor utilizados.

# Porque bancos de dados genômicos e pacotes de bioinformática são atualizados frequentemente (alterando coordenadas de genes, anotações de éxons e comportamento de funções). Registrar essas versões evita discrepâncias e permite rastrear exatamente como a matriz de contagens foi gerada.

# Como os metadados ficam armazenados dentro do próprio objeto SummarizedExperiment, eles acompanham os dados em todas as etapas da análise, permitindo que outros pesquisadores reconstruam o mesmo ambiente computacional, utilizem as mesmas referências genômicas e reproduzam os resultados com precisão.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte V - Importação e manipulação de dados NGS
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-

## Exercício 22 - Formatos de arquivos de sequenciamento

# O pacote 'Rsamtools' é quem nos fornece funções de baixo nível que nos permitem ler e analisar dados brutos de NGS que foram armazenados em formato padrão.

# Assim como o 'Rsamtools', o pacote 'GenomicAlignments' oferece funções, porém as de alto nível, para leitura e organização de dados NGS como objetos do Bioconductor, tudo isso baseado na classe "GRanges".

# Arquivos SAM e BAM são arquivos que possuem informações sobre o alinhamento de leituras de NGS a um genoma de referência. Sendo produzidos por meio de arquivos FASTQ inseridos em uma máquina de sequenciamento.

# A principal diferença entre SAM e BAM é o tamanho do arquivo gerado.

# AS informações armazenadas nesses arquivos são informações sobre o alinhamento de leituras de NGS a u genôma de referência.

## Exercício 23 - Processo de alinhamento

# Os arquivos utilizados como entrada por um software de alinhamento são arquivos FASTQ.

# Arquivos FASTQ são arquivos  de textos usados na bioinformática para armazenar sequências biológicas geradas por sequenciamento, junto à pontuação de qualdiade de cada base.

# O índice genômico serve como um resumo do potencial genético de um animal em uma única nota, facilitando a seleção entre indivíduos.

# O sequenciamento 'single-end' o sequenciamento é feito usando apenas um arquivo para uma amostra, enquanto o 'paired-end' usa dois arquivos para apenas uma amostra.

# Os programa de alinhamento entre RNA-seq e DNA se diferem, principalmente, por causa do processamento pós-transcricional, em especial em splicing onde temos a remoçãos dos íntros e a união dos éxons.

# A relação entre esses três parâmetros descreve o processo molecular que transforma um transcrito primário de RNA (pré-RNA) em um mRNA maduro, pronto para ser traduzido em proteína em organismos eucariotos.

## Exercício 24 - Objeto BamFile
bam <- BamFile("amostra.bam")

# A função "BamFile()" é quem cria um objeto de referência para um arquivo BAm armazenado no disco, servindo como uma interface para acessá-lo sem precisar carregá-lo inteiro na memória RAM.

# Porque o objeto "BamFile" nos permite gerenciar o uso da memória, associar arquivos de índices para consultas rápidas oir região genômica e validar o formato de arquivo antes da análise.

# Com o cabeçalho podemos acessar os nomes e tamanhos dos cromossomos/sequência de referência, versão do formato, ordenação do arquivo (sorting), grupos de amostras e o histórico dos softwares/parâmetros usados para gerar e alinhar o arquivo.

# Porque ele garante a compatibilidade das coordenadas genômicas, confirmando qual a versão do genoma de referência usada no alinhamento, padrão de nomenclatura do cromossomo o arquivo adota e se as leituras se encontram ordenadas, evitando assim cruzamento incorretos com bancos de anotações no momento da contagem de reads.

## Exercício 25 - Parâmetros de leitura com ScanBamParam

# A função "ScanBamParam()" é agrupar filtros de leitura, como 'what' e 'which'.

# O argumento 'what' se refere à quais campos/informações devem ser extraídas.

# o argumento 'which' se refere de quais intervalos genômicos as informações/campos devem ser extraídos.

# Esses argumentos nos permitem  selecionar informações específicas de um arquivo BAM, justamente por permitir que acessemos o local e informação exata que desejamos.

# Limitar a extração a certas regiões permite com que poupemos memória RAM do nosso computador, além de facilitar ainda mais com que achemos o que desejamos.

## Exercício 26 - Indexação e extração de leituras

# A finalidade de 'indexBam()' é gerar um índice (.bai) para que possamos acessar rapidamente regiões específicas do arquivo BAM.

# Arquivos BAM frequentemente possuem índices associados principalmente por conta do seu tamanhao, e possuir um índice torna achar as informações que desejamos nesse arquivo gigantesco muito mais fácil e simples.

# O arquívo índice (.bai) mapeia as coordenadas genômicas para posições físicas exatas (offsets) dentro do arquivo BAM comprimido, permitindo com que o programa salte diretamente ao bloco de dados desejados no disoc sem a necessidade de ler o arquivo por inteiro.

# A indexação melhora significativamente o desempenho computacional por reduzir drasticamente o tempo de leitura, economizando memória ao extrair apenas as fatias específicas e viabiliza o processamento paralelo por regiões genômicas.

## Exercício 27 - Extração com scanBam e yieldSize
bam2 <- BamFile("amostra2.bam", yieldSize = 5)
reads <- scanBam(bam2)

# A função 'scanBam()' é quem extrai reads como lista de listas, na qual as listas externas representam os intervalos no which e as internas os campos de what.

# O argumento 'yieldSize = ' presente dentro da função 'BamFile()', representa o número de leituras a serem feitas por chamada.

# Significa que cada chamada de 'scanBam(bam)' importará apenas 5 reads por vez e avançará um cursor interno no arquivo; chamadas subsequentes continuarão a leitura exatamente do ponto onde a anterior parou até o fim do arquivo.

# Porque arquivos BAM completos são gigantescos e poderíam esgotar a memória RAM do pc. O 'yieldSize' justamente viabiliza o processamento em fluxo (streaming), mantendo o uso de memória baixo e controlado independentemente do tamanho total do arquivo.

# Pois permite que, na depuração, trabalhemos com pequenos exemplos enquanto escrevmos o software.

# O objeto retornado pela função 'scanBam()' é estruturado por meio de uma lista de listas.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte VI - GenomicAlignments e alinhamentos genômicos
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-

## Exercício 28 - Leitura com readGAligments
ga <-  readGAlignments("amostra.bam")

# A função 'readGAligments()' é responsável por importar arquivos BAM/SAM como um objeto da classe 'GAligments'.

# A classe de 'ga' é GAlingments

# Cada elemento do objeto 'ga' representa um read alinhado ao genoma de referência, no qual a um seqname, strand, start, width, end, string CIGAR e o njunc.

# O objeto 'GAlingments' funciona como uma versão especializada de um 'GRanges' adpatada para alinhamentos de sequenciamento. Enquanto o 'GRanges' representa apenas um intervalo genômico simples, o 'GAlignments' incorpora também a estrutura interna de alinhamento sem perder as informações de onde cada bloco de read realmente mapeou.

# Porque a classe 'GAlignments' herda e implementa a maioria das operações métodos padrão de intervalos genômicos do GenomicRanges.

## Exercício 29 - Sobreposição de alinhamentos
findOverlaps(ga, gr)
countOverlaps(ga, gr)
ga %over% gr

# 'findOverlaps()' encontra sobreposições de reads entre os objetos.

# 'countOverlaps()' conta o número de sobreposição de reads entre os objetos.

# '%over%' verifica se um objeto esta dentro ou é pertencente ao outro.

# A diferença entre contar sobreposições e verificar sua existência está em como a resposta é retornada, uma de forma numérica e a outra de forma booleana, além de uma nos dar realmente o número de sobreposições que existem, enquanto a outra apenas nos diz se há ou não.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte VII - Construção de matrizes de contagem a partir de arquivos BAM
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-

## Exercício 30 - Banco de dados transcritos
txdb <- TxDb.Dmelanogaster.UCSC.dm3.ensGene

# Um banco de dados de transcritos (TranscriptDb/TxDb) possuem como finalidade armazenar de maneira estruturada as coordenadas genômicas e relações hierárquicas entre genes, trasncristos, éxons e regiões codificantes (CDS) de um genoma de referência.

# O pacote 'Dmelanogaster.UCSC.dm3.ensGene' é um TxDb pré-construído contendo as anotações gênicas de Drosophila melanogaster para montagem dm3 do genoma (UCSC), usando a nomenclatura de genes do Ensembl.

# A função 'makeTxDbFromGFF()' serve para construirmos um objeto 'TxDb' a partir da importação de arquivos locais GFF ou GTF, permitindo com que trabalhemos com organismos ou anotações que não possuem pacotes pré-compilados no Bioconductor.

# Ambos os arquivos, GFF e GTF, são arquivos de texto padronizados em colunas que armazenam as anotações e coordenadas genômicas de genes, transcritos, éxons e outras características funcionais ao longo dos cromossomos.

# A função 'exonsBy()' é respondável por entrar no banco de dados de transcristos e, para cada um dos genes, extrair seus éxons.

## Exercício 31 - Extração de éxons
grl <- exonsBy(txdb, by = "gene")
grl

class(grl) # "GRangesList" (ou "CompressedGRangesList")

# Cada elemento representa um gene, contendo o conjunto (GRanges) dos seus éxons.

grl[100]

grl[[100]]

grl[[100]][1]

## Exercício 32 - Organização dos arquivos BAM
bamfile <- BamFileList(
  caminhos_bam, 
  yieldSize = 50000)

# A função 'BamFileList()' monta um conjunto de arquivos .bam. Isso permite com que gerenciemos estes arquivos em conjunto  sem necessitar carregar todo o conteúdo para  memória RAM.

# Cada elemento dessa lista, justamente representa arquivos .bam e seu arquivo de índice (.bai), pertencendo a classe BamFile.

# O argumento 'yieldsize' define o tamanho do lote (chunk) de leitura. Instruindo o R a processar os arquivos BAM em blocos de 50000 reads por vez, evitando assim que a memória RAM estoure a lidar com arquivos de sequenciamento muito grandes.

# Porque o objeto BamFileList funciona como uma lista nomeada no R, permitindo associar rótulos legíveis e significativos a cada arquivo. Esses nomes são propagados automaticamente para os resultados posteriores, o que facilita a identificação e rastreabilidade das amostras.

# Essa estrutura facilita a análise  de múltiplas amostras por permitir com que as salvemos em um único objeto, permitindo que agrupemos apenas aqueles arquivos que condizem com nossa necessidade.

## Exercício 33 - Contagem com summarizeOverlaps

so1 <- summarizeOverlaps(
  features = grl,
  reads = bamfile,
  ignore.strand = TRUE
)

# A finalidade de "summarizeOverlaps()" é contar quantos alinhamentos sobrepõem cada região genômica definida para gerar uma matriz de contagem.

# O argumento 'features' se refere ao tipo de características que desejamos, ou seja, representa as regiões genômicas de referência onde queremos contar os sinais, enquanto os 'reads' é o tipo de leitura que desejamos, representando assim os dados de alinhamento do sequenciamento das amostras.

# 'ignore.strand = TRUE' diz ao R para  que ignore a orientaçaõ da fita de DNA. Ou seja, um read alinhado em determinada coordenada genômica será contabilizado para o gene daquela região independentemente de ter sido mapeado na fita senso (+) ou antissenso (-).

# A relação é de sobreposição espacial (coordenadas genômicas). A função compara as posições cromossômicas (cromossomo, início e fim) onde cada read foi alinhado com os intervalos das características genômicas (features). Quando há sobreposição segundo o modo de contagem definido, o read é somado à contagem daquele gene/região.

class(so1) # RangedSummarizedExperiment

# Porque esta é uma classe na qual experimentos onde a localização genômica é fundamental são acomodadas.

## Exercício 34 - Parâmetros de contagem

# O argumento 'inter.feature' determina que, caso uma leitura se sobreponha em múltiplas características, esta não dee ser contada.

# O comportamento padrão seria justamente este, não contar leituras que se sobreponham em múltiplas características.

# Quando definimos 'inter.feature = FALSE' falamos que o padrão deve ser alterado, ou seja, os reads que se sobrepõem em múltiplas características também devem ser contados.

# O 'sinlgeEnd' nos informa se o arquivo que esta sendo analisado possui reads de extremidade única, ao invés de paired-end.

# Quando usamos 'fragments', indicamos que ao lermos um experimento paired-end (múltiplas extremidades) também desejamos contar os reads onde apenas uma das duas leituras de um par se alinha.

# É importante que configuremos esses argumentos pois eles são quem ditam o quão especificados desejamos que seja nossa análise, garantindo assim que a fidelidade biológica e estátistica da matriz de contagem seja maximizada.

## Exercício 35 - Extração e interpretação da matriz de contagem
counts <- assay(so1)
counts
dim(counts)
colSums(counts)

# A matriz 'counts' representa a matriz de contagem bruta de sequenciamento. Nela cada célula contém o número inteiro de reads de cada uma das amostras que se alinham e se sobrepõem a cada característia genômica.

# As linhas são as características genômicas de referência avaliadas no estudo, podendo ser, por exemplo, um gene.

# As colunas representam as amostras estudadas no experimento.

# O 'colSums()' nada mais faz do que somar as colunas da matriz, ou seja, soma o número total de reads contabilizadas em cada amostra, sendo também conhecida como tamanho efetivo da biblioteca (library size) mapeada em regiões anotadas.

# Esse valor funciona como um indicador de profundidade de sequenciamento e qualidade de amostra, assim nos permitindo fazer um controle de qualidade da amostra e a necessidade de normalização.

# A matriz counts é o núcleo quantitativo armazenado dentro do 'assay' do objeto 'SummarizedExperiment', no qual as linhas se sincronizam posicionalmente as anotações genômicas de 'rowRanges' e as colunas com os metadados experimentais de 'colData'

## Exercício 36 - Análise exploratória das contagens

x <- counts[, 1]
x

hist(
  x,
  main = "Histograma das contagens da Amostra 1",
  xlab = "Número de reads",
  ylab = "Frequência (Genes)"
) # Histograma das contagens

hist(
  x[x > 0],
  main = "Histograma das contagens > 0 (Amostra 1)",
  xlab = "Número de reads",
  ylab = "Frequência (Genes)"
) # Histograma das contagens diferentes de zero

hist(
  x[x > 0 & x <= 10000], 
  main = "Histograma das contagens maiores que zero e menores que 10.000 na Amostra 1",
  xlab = "Número de reads",
  ylab = "Frequência (Genes)"
) # Histograma das contagens menores que 10000

plot(
  counts[, 1],
  counts[, 2],
  main = "Dispersão Amostra 1 & Amostra 2",
  xlab = "Contagens Amostra 1",
  ylab = "Contagens Amostra 2",
  pch = 16,
  col = rgb(0, 0, 0, 0.3)
) # Gráfico de dispersão comparando as contagens das amostras

## Exercício 37 - Single-end versus Paired-end

# Contar reads individualmente significa contabilizar cada alinhamento do arquivo BAM como uma unidade separada. Já contar fragmentos significa reconhecer que, em sequenciamento paired-end, cada par de reads provém das duas extremidades da mesma molécula original de cDNA; portanto, o par completo é agrupado e contabilizado como apenas 1 único evento (1 fragmento) para aquele gene.

# Porque um experimento paired-end gera duas leituras alinhadas a partir de uma única molécula original de cDNA. Se ele for tratado como single-end, a função não pareará os deois reads, contando cada molécula duas vezes e acabando por inflar os níveis de expressão, além de perder a informação espacial combinada do par para resolver ambiguidades.

# Ela dobra

# Para que a função 'summarizeOverlaps()' agrupe pares de leituras e conte os fragmentos em paired-end, devemos configurar o argumento 'singleEnd' igualando-o a FALSE e, opcionalmente, adicionar a função 'fargments' igual a TRUE caso também queiramos contabilizar fragmentos incompletos.

# Quando singleEnd = FALSE está ativo, a finalidade de fragments = TRUE é permitir que fragmentos paired-end incompletos (singletons) — ou seja, aqueles em que apenas uma das duas extremidades do par conseguiu se alinhar ao genoma enquanto seu par não mapeou — também sejam incluídos na contagem.

# Porque a matriz de contagem deve representar a abundância real de moléculas de transcritos presentes na amostra. Ao distinguir corretamente entre leituras individuais e fragmentos pareados (singleEnd = FALSE), garantimos que um único fragmento de cDNA sequenciado em ambas as pontas seja contado apenas uma vez, evitando a duplicação artificial dos dados (superestimação) que distorceria análises estatísticas de expressão diferencial e comparações entre amostras.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte VIII - GEOquery e repositórios públicos
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 38 - Gene Expression Omnibus

# GEO, ou Gene Expression Omnibus, é um repositório público no qual são armazenados diversos experimentos, plataformas, séries, etc.

# Sua finalidade é disponibizar diversas ferramentas, experimentos, dados, amostras, para que demais pesquisadores possam usar para estudos e pesquisas.

# GSE representa GEO Series, um identificador único de um experimento ou estudo no repositóriopúblico do NCBI GEO.

# O pacote 'GEOquery' é quem  nos permite baixar e importar dados diretamente do GEO à nossa sessão do R.

# O repositório de dados é como se fosse um ármario, onde todos os experimentos, amostras, dados, etc, estão armazenados. A ferramenta de acesso faz com que nós acessemos esse repositório sem tê-lo que baixá-lo em nosso computador e esoclher apenas as ferramentas que julguêmos necessárias ao nosso projeto.

## Exercício 39 - Acesso a experimentos com getGEO

glioMA <- getGEO("GSE78703")
glioMA

# A função 'getGEO()' é responsável por buscar o arquivo desejado no NCBI GEO e importá-lo para nosso R.

# O objeto retornado é uma lista do R, onde estão um ou mais objetos da classe 'ExpressionSet'.

# Pois esta classe é a estrutura padrão do Bioconductor, principalmente no armazenamento de microarrays. Matendo assim, em apenas um objeto, diversas informações sobre o arquivo.

eset <- glioMA[[1]]
eset
dados_fenotípicos <- pData(eset)
dados_fenotípicos

# Inspecionando colunas da tabela retornada por 'pData(eset)' com funções como 'colnames()', 'head()' ou 'View()'. No padrão GEO, as informações biológicas e experimentais de cada amostra costumam ficar armazenadas em 'title' ou 'source_name_ch1', 'characteristics_ch1', 'characteristics_ch1.1', 'characteristics_ch1.2'

## Exercício 40 - Investigação dos dados fenotípicos

names(pData(glioMA))

# Este comando nos apresenta uma lista das colunas de metadados fenotípicos/experimentais das amostras, seguindo o esquema padrão do GEO.

# Para acessarmos a variável 'molecule_ch1' basta imprimí-la como as demais colunas, através do seguinte código: glioMA$molecule_ch1

# Ela apresenta o tipo de molécula biológica (ácido nucleico) extraída de cada amostra.

table(glioMA$characteristics_ch1) # Identifica as condições experimentais

# Porque o desenho experimental define como os dados devem ser modelados estatisticamente e quais comparações fazem sentido biológico. Sem entender previamente quais amostras pertencem a cada grupo (ex: controle vs. tratamento), quantas réplicas biológicas existem por condição, se há amostras pareadas (mesmo paciente antes/depois) ou fatores de confusão / efeitos de lote (batch effects), corremos o risco de montar contrastes errados, misturar grupos distintos ou interpretar variações técnicas como alterações biológicas reais.

# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Parte IX - Anotações orientadas a arrays
# -=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=--=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-
## Exercício 41 - Plataformas e anotações

# GPL no GEO é o identificador que cataloga as diferentes plataformas de microarrays e ensaios

# Mapear e identificar sondas (probe-sets) oara genes.

# A relação se dá pois na Affymetrix, cada pobre set é formado de diversas sondas curtas espalhadas pelas posições diferentes do Chip para diluir possiveis artefatos.

# POis assim sabemos a confiabilidade do estudo

## Exercício 42 - Consulta de anotações com select
select(
  hgu133plus2.db,
  keys = "1007_s_at",
  keytype = "PROBEID",
  columns = c("SYMBOL", "GENENAME")
)

# mapear indetificadores de sondas para os genes.

# o identificador específico buscado.

# o tipo da chave fornecida.

# as colunas de informação desejadas.

# Isso ocorre por motivos biológicos e técnicos na arquitetura dos microarrays (relação 1-para-muitos): Hibridização cruzada / Sequências compartilhadas, Genes sobrepostos no genoma e Atualizações nas anotações genômicas, por exemplo.

## Exercício 43 - Probe sets e oligonucletídeos

# Probes sets são um conjunto de sondas curtas desenhadas para hibridizar com diferentes regiões de um mesmno gene/transcrito, permitindo que as leituras individuais de todas elas sejam combinadas em uma única medida consolidada de expressão gênica.

# Os oligonucletídeos de 25-mer, que são pequenas sequências sintéticas de DNA com exatamente 25 bases de comprimento, são as unidades individuais que compõem um probe set.

# Isso pode ocorrer em dois níveis, um deles é dentro de um mesmo probe set. Como cada sonda tem só 25 bases, o fabricante espalha de 11 a 20 sondas de 25-mer ao longo de uma sequência do mRNA para obter medições redundantes, especifica e estatísticamente robusta do gene.
# O outro seria os múltiplos pobre set para o mesmo gene, no qual um único gene pode ser representado por mais de um probe set distinto no mesmo chip para capturar isoformas de splicing alternativo, diferentes sítios de poliadenilação ou por meio de atualizações históricas nas anotações do genoma.

# Como sondas do mesmo probe set se distribuem fisicamente em posições aleatórias por toda a superfície do chip, um defeito físico localizado, afetará apenas uma ou poucas sondas isoladas neste conjunto. Durante a sumarização, o sinal "errado' da sonda afetada é disluído ou descartado pelo consenso de demais sondas do mesmo probe set espalhadas pelo chip.

# O hgu133plus2probe é um pacote específico que armazena a geometria do chip e a sequncia  dos oligonucleotídeos, nos permitindo analisar probe sets e fazer correções de pré-processamento.

# Os pares G-C (Guanina-Citosina) formam 3 ligações de hidrogênio, enquanto pares A-T (Adenina-Timina) formam apenas 2 desses. Por conta disso, sondas de 25-mer ricas em GC tem maior afinidade termodinâmica mais elevada, fazendo ligações muito mais fortes tanto ao alvo específico quanto a sequência inespecíficas.
# Como consequência, estes tipos de sonda tem intensidades de fluorescência artificialmente mais altas do que sondas pobres em GC para a mesma concentração real de RNA.

