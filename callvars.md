# Mutect2 no Google Colab · Tumor–normal e tumor-only em JAK2

**Prática de análise somática · Renato Puga**

Vamos rodar o **GATK Mutect2 4.2.2.0** duas vezes sobre o mesmo BAM tumoral. O objetivo é comparar como as leituras do normal pareado influenciam as chamadas e os filtros.

| Modo | BAM tumoral | BAM normal |
|---|---|---|
| Tumor–normal | `tumor_JAK2.bam` · WP043 | `normal_JAK2.bam` · WP044 |
| Tumor-only | `tumor_JAK2.bam` · WP043 | — |

As chamadas usam o cromossomo **9 de GRCh37**, a janela `9:5021937-5126899` e a mesma referência de frequências populacionais. Os BAMs alinhados e o recurso de frequências vêm do repositório de origem. [renatopuga/somatico](https://github.com/renatopuga/somatico/tree/1a30e28e3cd9646c7a7172a87efe530383b93d98)

## Como usar

Abra um notebook em branco no [Google Colab](https://colab.research.google.com/) e conecte um runtime de CPU. Crie uma célula com **+ Código** para cada bloco. Copie também a primeira linha, `%%bash`, e execute com **Shift + Enter**. O GATK e o FASTA do chr9 somam cerca de 500 MiB de download.

## 1. Baixar e preparar os arquivos

### Célula 01 · Criar as pastas

Separe os dados de entrada, a referência, as ferramentas e os resultados de cada modo.

~~~bash
%%bash
set -euo pipefail

mkdir -p /content/mutect2-jak2/{dados,referencias,ferramentas,resultados/pareado,resultados/tumor-only}
cd /content/mutect2-jak2
pwd
ls
~~~

### Célula 02 · Preparar as ferramentas

O Java executa o GATK. O SAMtools inspeciona e indexa BAM e FASTA. O Tabix indexa o VCF populacional e o BCFtools consulta os VCFs gerados.

~~~bash
%%bash
set -euo pipefail

if ! command -v java >/dev/null || ! command -v samtools >/dev/null ||
   ! command -v bcftools >/dev/null || ! command -v tabix >/dev/null ||
   ! command -v unzip >/dev/null; then
    apt-get update -qq
    apt-get install -y -qq default-jre-headless samtools bcftools tabix unzip
fi

java -version
samtools --version | sed -n '1p'
bcftools --version | sed -n '1p'
~~~

### Célula 03 · Baixar os BAMs e as frequências populacionais

O commit fixado identifica os arquivos usados na aula. O campo `INFO/AF` do VCF populacional fornece as frequências que o Mutect2 usa para estimar a origem germinativa de um alelo. Esse mesmo arquivo fornece os sítios do cálculo de contaminação.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

revisao=1a30e28e3cd9646c7a7172a87efe530383b93d98
origem="https://raw.githubusercontent.com/renatopuga/somatico/$revisao"

for arquivo in tumor_JAK2.bam normal_JAK2.bam af-only-gnomad-chr9.vcf.gz; do
    curl -fLsS --retry 2 --max-time 120 "$origem/$arquivo" -o "dados/$arquivo.part"
    mv "dados/$arquivo.part" "dados/$arquivo"
done

sha256sum dados/tumor_JAK2.bam dados/normal_JAK2.bam \
    dados/af-only-gnomad-chr9.vcf.gz > resultados/entradas.sha256
ls -lh dados/
~~~

### Célula 04 · Identificar as amostras e criar os índices

No cabeçalho do BAM, `@RG` descreve o grupo de leitura e `SM` guarda o nome da amostra. O argumento `-normal` do Mutect2 usará esse nome. O índice `.bai` dá acesso ao intervalo dos BAMs. O `.tbi` faz o equivalente para o VCF populacional.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

for bam in dados/tumor_JAK2.bam dados/normal_JAK2.bam; do
    samtools quickcheck -v "$bam"
    printf '\n%s\n' "$bam"
    samtools view -H "$bam" | awk -F '\t' '
        $1=="@SQ" && $2=="SN:9" {print}
        $1=="@RG" {for (i=2;i<=NF;i++) if ($i ~ /^SM:/) print $i}
    ' | sort -u
    samtools index "$bam"
done

tabix -f -p vcf dados/af-only-gnomad-chr9.vcf.gz
bcftools view -h dados/af-only-gnomad-chr9.vcf.gz | awk '/^##INFO=<ID=AF,/'
~~~

**Conferência.** O tumor deve mostrar `SM:WP043`, o normal `SM:WP044` e ambos devem usar `SN:9` com `LN:141213431`.

### Célula 05 · Baixar o FASTA do chr9

Baixe a sequência do chr9 de hg19 da UCSC. O cabeçalho muda de `>chr9` para `>9` para corresponder aos BAMs e ao VCF populacional. A sequência e as coordenadas do chr9 são preservadas.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

url=https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr9.fa.gz
arquivo=referencias/chr9.hg19.fa.gz

curl -fLsS --retry 2 --max-time 240 "$url" -o "$arquivo.part"
printf '%s  %s\n' 53d7bb0185376de6a20084c2476a3c80c0e5146d08134d26f884d6dbf03a9826 \
    "$arquivo.part" | sha256sum -c -
mv "$arquivo.part" "$arquivo"

gzip -dc "$arquivo" | sed '1s/^>chr9$/>9/' > referencias/chr9.grch37.fa
awk '/^>/ {print}' referencias/chr9.grch37.fa
~~~

**Conferência.** O cabeçalho deve ser `>9`. [Referências hg19 por cromossomo](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/)

### Célula 06 · Baixar e conferir o GATK 4.2.2.0

O SHA‑256 verifica o pacote antes da extração.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

versao=4.2.2.0
arquivo="ferramentas/gatk-$versao.zip"
url="https://github.com/broadinstitute/gatk/releases/download/$versao/gatk-$versao.zip"

curl -fLsS --retry 2 --max-time 480 "$url" -o "$arquivo.part"
printf '%s  %s\n' ddd902441d1874493796566159288e9df178714ac18216ba05092136db1497fd \
    "$arquivo.part" | sha256sum -c -
mv "$arquivo.part" "$arquivo"
unzip -oq "$arquivo" -d ferramentas

ferramentas/gatk-4.2.2.0/gatk --version
~~~

**Conferência.** A versão impressa deve ser `4.2.2.0`. [Release GATK 4.2.2.0](https://github.com/broadinstitute/gatk/releases/tag/4.2.2.0)

### Célula 07 · Indexar o FASTA e criar o dicionário

O `.fai` permite consultas ao FASTA. O `.dict` registra os contigs para o GATK. Consulte a base de referência na posição que vamos comparar.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

ref=referencias/chr9.grch37.fa
samtools faidx "$ref"

if [[ ! -s referencias/chr9.grch37.dict ]]; then
    ferramentas/gatk-4.2.2.0/gatk CreateSequenceDictionary \
        -R "$ref" -O referencias/chr9.grch37.dict
fi

cut -f1,2 "$ref.fai"
samtools faidx "$ref" 9:5073770-5073770
~~~

**Conferência.** O índice mostra `9` e `141213431`. A base na posição consultada deve ser `G`.

## 2. Fazer as duas chamadas

### Célula 08 · Mutect2 pareado

Passe os dois BAMs. `-normal WP044` identifica o normal pelo valor `SM` conferido na célula 04. O VCF desta etapa contém as chamadas antes de `FilterMutectCalls`.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

ferramentas/gatk-4.2.2.0/gatk Mutect2 \
    -R referencias/chr9.grch37.fa \
    -L 9:5021937-5126899 \
    -I dados/tumor_JAK2.bam \
    -I dados/normal_JAK2.bam \
    -normal WP044 \
    --germline-resource dados/af-only-gnomad-chr9.vcf.gz \
    -O resultados/pareado/chamadas.raw.vcf.gz
~~~

### Célula 09 · Mutect2 tumor-only

Passe apenas o BAM de WP043. A versão, o FASTA, o intervalo e as frequências populacionais são os mesmos da célula anterior. [Mutect2](https://gatk.broadinstitute.org/hc/en-us/articles/360036485152-Mutect2)

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

ferramentas/gatk-4.2.2.0/gatk Mutect2 \
    -R referencias/chr9.grch37.fa \
    -L 9:5021937-5126899 \
    -I dados/tumor_JAK2.bam \
    --germline-resource dados/af-only-gnomad-chr9.vcf.gz \
    -O resultados/tumor-only/chamadas.raw.vcf.gz
~~~

**Conferência.** Cada pasta deve conter `chamadas.raw.vcf.gz`, seu índice e o arquivo `.stats` que o filtro usará.

## 3. Estimar a contaminação e filtrar

### Célula 10 · Contar leituras em sítios populacionais

`GetPileupSummaries` tabula leituras em sítios germinativos com frequências conhecidas. A tabela do tumor será usada nos dois modos. [GetPileupSummaries](https://gatk.broadinstitute.org/hc/en-us/articles/4404607537947-GetPileupSummaries)

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

for amostra in tumor normal; do
    ferramentas/gatk-4.2.2.0/gatk GetPileupSummaries \
        -I "dados/${amostra}_JAK2.bam" \
        -V dados/af-only-gnomad-chr9.vcf.gz \
        -L 9:5021937-5126899 \
        -O "resultados/$amostra.pileup.table"
done
~~~

### Célula 11 · Calcular a contaminação de cada modo

No pareado, passamos também a tabela do normal com `-matched`. No tumor-only, usamos a tabela do tumor. A estimativa trata de contaminação cruzada entre amostras. [CalculateContamination](https://gatk.broadinstitute.org/hc/en-us/articles/30332023942555-CalculateContamination)

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

gatk=ferramentas/gatk-4.2.2.0/gatk

"$gatk" CalculateContamination \
    -I resultados/tumor.pileup.table \
    -matched resultados/normal.pileup.table \
    -O resultados/pareado/contaminacao.table

"$gatk" CalculateContamination \
    -I resultados/tumor.pileup.table \
    -O resultados/tumor-only/contaminacao.table
~~~

### Célula 12 · Aplicar FilterMutectCalls

Cada VCF usa a tabela de contaminação do próprio modo de chamada. O campo `FILTER` guarda o resultado da filtragem. [FilterMutectCalls](https://gatk.broadinstitute.org/hc/en-us/articles/30332021620379-FilterMutectCalls)

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

for modo in pareado tumor-only; do
    ferramentas/gatk-4.2.2.0/gatk FilterMutectCalls \
        -R referencias/chr9.grch37.fa \
        -V "resultados/$modo/chamadas.raw.vcf.gz" \
        --contamination-table "resultados/$modo/contaminacao.table" \
        -O "resultados/$modo/chamadas.filtradas.vcf.gz"
done
~~~

## 4. Comparar os resultados

### Célula 13 · Contar registros totais e PASS

Conte os registros do VCF filtrado e repita a contagem com o filtro `PASS`.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

{
    printf 'modo\ttotal\tPASS\n'
    for modo in pareado tumor-only; do
        vcf="resultados/$modo/chamadas.filtradas.vcf.gz"
        total=$(bcftools view -H "$vcf" | wc -l)
        pass=$(bcftools view -H -f PASS "$vcf" | wc -l)
        printf '%s\t%s\t%s\n' "$modo" "$total" "$pass"
    done
} | tee resultados/contagem.tsv
~~~

| Modo | Registros no VCF filtrado | PASS |
|---|---:|---:|
| Tumor–normal | 4 | 1 |
| Tumor-only | 22 | 14 |

Essas contagens descrevem esta execução, neste intervalo. `PASS` indica que o registro passou pelos filtros do caller. Para atribuir origem somática aos candidatos adicionais, revise o suporte nas leituras, o contexto do gene e os dados populacionais.

### Célula 14 · Inspecionar JAK2 p.Val617Phe nos dois modos

Busque o alelo `9:5073770 G>T` em GRCh37. A tabela mostra o filtro e as métricas por amostra. `DP` é a profundidade, `AD` contém as contagens de referência e alternativa e `AF` é a estimativa do Mutect2.

~~~bash
%%bash
set -euo pipefail
cd /content/mutect2-jak2

{
    printf 'modo\tlocus\talelo\tFILTER\tamostra\tDP\tAD\tAF\n'
    for modo in pareado tumor-only; do
        bcftools query -r 9:5073770 -i 'REF="G" && ALT="T"' \
            -f '[%CHROM:%POS\t%REF>%ALT\t%FILTER\t%SAMPLE\t%DP\t%AD\t%AF\n]' \
            "resultados/$modo/chamadas.filtradas.vcf.gz" |
            awk -v modo="$modo" '{print modo "\t" $0}'
    done
} | tee resultados/jak2-v617f.tsv
~~~

**Conferência.** O alelo JAK2 é `PASS` nos dois modos. WP043 tem `AD=130,35` em ambos. A fração observada pelo AD é **35/165 = 21,2%**. WP044 tem `AD=75,0` no pareado.

**Pergunta para discussão.** Que informação a análise ganha com o normal pareado e que verificações você faria nos candidatos que aparecem apenas entre os `PASS` de tumor-only?

Baixe os dois VCFs filtrados, `contagem.tsv` e `jak2-v617f.tsv` pela aba **Arquivos** do Colab para guardar os resultados.
