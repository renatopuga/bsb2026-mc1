# BSB2026 MC1 mini-course
**MC1: Somatic variant analysis: tumor vs. normal and tumor-only**

Renato David Puga / Hospital Israelita Albert Einstein / 46 seats

# BSB 2026 · Análise somática no Google Colab

**Minicurso de Renato Puga · FMRP-USP, Ribeirão Preto**
**30 de novembro de 2026 · 08h30–12h00** · [Programação oficial](https://bsb.sbc.org.br/2026/#schedule)

Vamos montar um notebook do zero. Baixaremos o FASTA, o GTF, as bases de anotação e os VCFs. Depois vamos preparar esses arquivos, anotar três variantes em **CALR**, **JAK2** e **TP53** com VEP-rs e interpretar os resultados.

O ponto de partida são os **VCFs pareados do Mutect2 em GRCh38**. Para manter a prática cabível no Colab, baixamos as sequências completas dos três cromossomos usados no exercício, **9, 17 e 19**.

## Antes da primeira célula

1. Abra o [Google Colab](https://colab.research.google.com/), crie um **novo notebook** e conecte um runtime de CPU.
2. Use **+ Código** para criar uma célula por bloco. Execute com **Shift + Enter** e confira a saída antes de avançar.
3. Mantenha `%%bash` na primeira linha das células Bash. Nas células Python, cole o código diretamente. As últimas células Python usam variáveis criadas nas anteriores.

Cada download aponta para a fonte pública. Reserve cerca de **450 MB de downloads** e espaço para os arquivos descompactados no runtime. O ClinVar e o CIViC são baixados da versão disponível no dia. O roteiro registra a data e os SHA‑256 das fontes.

## 1. Preparar o ambiente

### Célula 01 · Criar as pastas

`brutos/` recebe os downloads. `referencias/` guarda os arquivos preparados. `entradas/` recebe os VCFs da prática e `resultados/` guarda as saídas.

~~~bash
%%bash
set -euo pipefail

mkdir -p /content/bsb2026-pratica/{brutos,referencias,entradas,bin,resultados}
cd /content/bsb2026-pratica
pwd
ls
~~~

**Conferência.** As cinco pastas aparecem em `/content/bsb2026-pratica`.

### Célula 02 · Instalar SAMtools, BCFtools e Tabix

Vamos usar `samtools faidx` para o FASTA, `bcftools` para os VCFs, `bgzip` para compactar os recortes e `tabix` para indexá-los.

~~~bash
%%bash
set -euo pipefail

if ! command -v samtools >/dev/null || ! command -v bcftools >/dev/null ||
   ! command -v bgzip >/dev/null || ! command -v tabix >/dev/null; then
    apt-get update -qq
    apt-get install -y -qq samtools bcftools tabix
fi

samtools --version | sed -n '1p'
bcftools --version | sed -n '1p'
tabix --version | sed -n '1p'
~~~

**Conferência.** Veja a versão de cada ferramenta.

## 2. Construir a referência GRCh38

### Célula 03 · Baixar os FASTAs de três cromossomos

A UCSC distribui um FASTA compactado por cromossomo. Baixe os cromossomos de JAK2, TP53 e CALR. `gzip -t` verifica os arquivos antes de renomeá-los.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

url=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes

for chr in 9 17 19; do
    arquivo="brutos/chr${chr}.fa.gz"
    curl -fLsS --retry 2 --max-time 240 "$url/chr${chr}.fa.gz" -o "$arquivo.part"
    gzip -t "$arquivo.part"
    mv "$arquivo.part" "$arquivo"
done

ls -lh brutos/*.fa.gz
~~~

**Conferência.** Devem aparecer `chr9.fa.gz`, `chr17.fa.gz` e `chr19.fa.gz`. [FASTA GRCh38 da UCSC](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/)

### Célula 04 · Juntar os cromossomos em um FASTA

A UCSC chama os contigs de `chr9`, `chr17` e `chr19`. O GTF do Ensembl e o ClinVar usam `9`, `17` e `19`. Vamos padronizar os cabeçalhos do FASTA com esses nomes e manter as mesmas coordenadas.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

gzip -dc brutos/chr9.fa.gz brutos/chr17.fa.gz brutos/chr19.fa.gz |
    LC_ALL=C awk '/^>/ {sub(/^>chr/, ">"); print; next} {print toupper($0)}'     > referencias/GRCh38.chr9_17_19.fa

grep '^>' referencias/GRCh38.chr9_17_19.fa
~~~

**Conferência.** Os três cabeçalhos devem ser `>9`, `>17` e `>19`. As sequências completas desses cromossomos ficam no mesmo arquivo `.fa`.

### Célula 05 · Indexar o FASTA

O arquivo `.fai` permite consultar uma região da referência sem ler o FASTA inteiro.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

samtools faidx referencias/GRCh38.chr9_17_19.fa
cut -f1,2 referencias/GRCh38.chr9_17_19.fa.fai

samtools faidx referencias/GRCh38.chr9_17_19.fa 9:5073770-5073770
~~~

**Conferência.** O índice mostra as três sequências e seus comprimentos. Na posição consultada de JAK2, a base de referência é `G`.

### Célula 06 · Baixar o GTF do Ensembl

O GTF fornece as coordenadas de genes, transcritos, éxons e regiões codificantes. A aula usa **Ensembl 116 em GRCh38**.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

url=https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens
curl -fLsS --retry 2 --max-time 300 \
    "$url/Homo_sapiens.GRCh38.116.gtf.gz" -o brutos/ensembl116.gtf.gz.part
gzip -t brutos/ensembl116.gtf.gz.part
mv brutos/ensembl116.gtf.gz.part brutos/ensembl116.gtf.gz
ls -lh brutos/ensembl116.gtf.gz
~~~

### Célula 07 · Filtrar o GTF por gene

Mantemos o cabeçalho e todas as linhas dos três genes, usando o atributo `gene_name` na coluna 9. Isso mantém as estruturas dos transcritos usadas pelo anotador.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

gzip -dc brutos/ensembl116.gtf.gz |
    awk -F '\t' '/^#/ || ($1 ~ /^(9|17|19)$/ && $9 ~ /gene_name "(CALR|JAK2|TP53)";/)' \
    > referencias/ensembl116.3genes.gtf

awk -F '\t' '$3=="gene" {print $1, $4, $5, $9}' referencias/ensembl116.3genes.gtf
~~~

**Conferência.** Deve haver uma linha de gene para cada um dos três cromossomos.

## 3. Baixar e preparar as bases de anotação

### Célula 08 · Baixar o ClinVar GRCh38

Baixe o **VCF completo** do NCBI. Anote quando a versão foi obtida. Na próxima célula veremos a data de publicação registrada no próprio cabeçalho.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

url=https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
curl -fLsS --retry 2 --max-time 300 "$url" -o brutos/clinvar.grch38.vcf.gz.part
gzip -t brutos/clinvar.grch38.vcf.gz.part
mv brutos/clinvar.grch38.vcf.gz.part brutos/clinvar.grch38.vcf.gz
date -u '+%Y-%m-%dT%H:%M:%SZ' > brutos/clinvar.download_utc.txt
ls -lh brutos/clinvar.grch38.vcf.gz
~~~

[Downloads do ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/docs/downloads/)

### Célula 09 · Conferir e indexar o ClinVar

Verifique `fileDate` e a definição dos campos `CLNSIG`, `ONC` e `SCI`. O ClinVar é distribuído em BGZF. O `tabix` cria o índice genômico `.tbi`.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

bcftools view -h brutos/clinvar.grch38.vcf.gz |
    awk '/^##fileDate=|^##INFO=<ID=(CLNSIG|ONC|SCI),/'

tabix -f -p vcf brutos/clinvar.grch38.vcf.gz
ls -lh brutos/clinvar.grch38.vcf.gz.tbi
~~~

**Conferência.** O cabeçalho informa a data da versão. O índice `.tbi` aparece ao lado do VCF.

### Célula 10 · Recortar, normalizar e indexar o ClinVar da aula

Selecionamos uma janela ao redor de cada variante para manter indels próximos que possam mudar de posição após normalização. O BCFtools confere o REF contra o FASTA, alinha indels à esquerda e separa registros multialélicos. Depois ordenamos, compactamos em BGZF e geramos um índice local.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

regioes=9:5073670-5073870,17:7669562-7669762,19:12943650-12943850

bcftools view -r "$regioes" -Ou brutos/clinvar.grch38.vcf.gz |
    bcftools norm -f referencias/GRCh38.chr9_17_19.fa -c e -m -any -Ou |
    bcftools sort -Ov |
    bgzip -c > referencias/clinvar.aula.vcf.gz

tabix -f -p vcf referencias/clinvar.aula.vcf.gz
tabix -l referencias/clinvar.aula.vcf.gz
~~~

**Conferência.** O índice do recorte lista `9`, `17` e `19`. O VEP-rs usará esse recorte para fazer a correspondência por alelo.

### Célula 11 · Baixar o MANE Select

O MANE relaciona os acessos de transcrito do Ensembl e do RefSeq. Usaremos o resumo oficial da versão **1.5**.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

url=https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5
curl -fLsS --retry 2 --max-time 90 "$url/MANE.GRCh38.v1.5.summary.txt.gz" \
    -o brutos/mane1.5.tsv.gz.part
gzip -t brutos/mane1.5.tsv.gz.part
mv brutos/mane1.5.tsv.gz.part brutos/mane1.5.tsv.gz
~~~

### Célula 12 · Selecionar as linhas MANE dos três genes

Preserve o cabeçalho. Filtre pelo símbolo do gene e pelo status `MANE Select`.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

gzip -dc brutos/mane1.5.tsv.gz |
    awk -F '\t' 'NR==1 || ($4 ~ /^(CALR|JAK2|TP53)$/ && $10=="MANE Select")'     > referencias/mane.aula.tsv

cut -f4,6,8,10 referencias/mane.aula.tsv
~~~

**Conferência.** Veja os pares RefSeq–Ensembl com versão dos três genes.

### Célula 13 · Baixar as evidências do CIViC

Baixe o TSV público `ClinicalEvidenceSummaries`. Mais adiante vamos filtrar itens específicos para discutir perfil molecular, doença e tipo de evidência.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

url=https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv
curl -fLsS --retry 2 --max-time 120 "$url" -o brutos/civic-evidence.tsv.part
mv brutos/civic-evidence.tsv.part brutos/civic-evidence.tsv
date -u '+%Y-%m-%dT%H:%M:%SZ' > brutos/civic.download_utc.txt
ls -lh brutos/civic-evidence.tsv
~~~

[Releases de dados do CIViC](https://docs.civicdb.org/en/latest/using/data_releases.html)

## 4. Preparar os VCFs de tumor e normal

### Célula 14 · Baixar os VCFs do Mutect2

Os arquivos de origem já estão em **GRCh38**. A revisão do repositório está fixada para que a turma comece com os mesmos dados.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

revisao=b514d68a953787d595e5b9b672c090bd08349fb5
url="https://raw.githubusercontent.com/renatopuga/lmabrasil-hg38/$revisao"

for tumor in WP017 WP019; do
    curl -fLsS --retry 2 --max-time 90 \
        "$url/liftOver_${tumor}_hg19ToHg38.vcf.gz" -o "brutos/$tumor.vcf.gz.part"
    gzip -t "brutos/$tumor.vcf.gz.part"
    mv "brutos/$tumor.vcf.gz.part" "brutos/$tumor.vcf.gz"
done

ls -lh brutos/WP*.vcf.gz
~~~

[VCFs de origem](https://github.com/renatopuga/lmabrasil-hg38/tree/b514d68a953787d595e5b9b672c090bd08349fb5)

### Célula 15 · Conferir amostras, FORMAT e índices

Leia o cabeçalho antes de usar as colunas de amostra. `DP` é a profundidade, `AD` são as contagens por alelo e `AF` é a fração alélica estimada pelo caller. Crie os índices dos VCFs para consultar os loci da aula.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

for tumor in WP017 WP019; do
    printf '\n%s\n' "$tumor"
    bcftools view -h "brutos/$tumor.vcf.gz" |
        awk '/^#CHROM|^##(tumor_sample|normal_sample)=|^##FORMAT=<ID=(DP|AD|AF),/'
    tabix -f -p vcf "brutos/$tumor.vcf.gz"
done
~~~

**Conferência.** WP017 vem com WP018. WP019 vem com WP020. O tumor aparece antes do normal nos arquivos da prática.

### Célula 16 · Recortar as três variantes

Usamos posição, REF e ALT para selecionar os registros. O REF da deleção de CALR tem **53 bases**, contando a base de ancoragem e as 52 bases deletadas. O `FILTER` original fica no VCF, inclusive em TP53 para a discussão de revisão técnica.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

bcftools view -r chr17:7669662,chr19:12943750 -Ov brutos/WP017.vcf.gz |
    awk -F '\t' '/^#/ ||
        ($1=="chr17" && $2==7669662 && $4=="T" && $5=="G") ||
        ($1=="chr19" && $2==12943750 && length($4)==53 && $5=="A")'     > entradas/WP017.recorte.vcf

bcftools view -r chr9:5073770 -Ov brutos/WP019.vcf.gz |
    awk -F '\t' '/^#/ || ($1=="chr9" && $2==5073770 && $4=="G" && $5=="T")'     > entradas/WP019.recorte.vcf

awk -F '\t' '!/^#/ {print FILENAME, $1, $2, $4, $5, $7}' entradas/*.recorte.vcf
~~~

**Conferência.** Você deve ver dois registros em WP017 e um em WP019.

### Célula 17 · Padronizar os nomes dos contigs

Os VCFs de origem usam o prefixo `chr`. O mapa define os três nomes que serão usados no VCF para corresponder ao FASTA e ao ClinVar.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

printf 'chr9\t9\nchr17\t17\nchr19\t19\n' > referencias/mapa_contigs.tsv

for tumor in WP017 WP019; do
    bcftools annotate --rename-chrs referencias/mapa_contigs.tsv \
        -Ov -o "entradas/$tumor.contigs.vcf" "entradas/$tumor.recorte.vcf"
done

awk -F '\t' '!/^#/ {print FILENAME, $1, $2}' entradas/*.contigs.vcf
~~~

**Conferência.** As variantes agora aparecem nos contigs `9`, `17` e `19`. As posições continuam em GRCh38.

### Célula 18 · Normalizar, ordenar, compactar e indexar

Aplique a mesma referência e as mesmas regras de normalização usadas no ClinVar. `-c e` interrompe se o alelo de referência divergir do FASTA. Depois, ordene os registros, compacte com BGZF e indexe.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

for tumor in WP017 WP019; do
    bcftools norm -f referencias/GRCh38.chr9_17_19.fa -c e -m -any -Ou \
        "entradas/$tumor.contigs.vcf" |
        bcftools sort -Ov |
        bgzip -c > "entradas/$tumor.norm.vcf.gz"

    tabix -f -p vcf "entradas/$tumor.norm.vcf.gz"
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\n' "entradas/$tumor.norm.vcf.gz"
done
~~~

**Conferência.** São três registros bialélicos ao todo. Compare o `FILTER` com o da célula 16. [BCFtools](https://samtools.github.io/bcftools/bcftools.html)

## 5. Anotar com VEP-rs

### Célula 19 · Instalar o VEP-rs

Baixe o binário **1.0.0 para Linux x86_64**, confira o SHA‑256 e extraia os executáveis em `bin/`.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

pacote=vep-1.0.0-x86_64-unknown-linux-gnu-v2.tar.gz
url=https://github.com/natera-open-source/vep-rs/releases/download/v1.0.0
curl -fLsS --retry 2 --max-time 180 "$url/$pacote" -o "bin/$pacote"
printf '%s  %s\n' \
    530957d23930af7aec78c381fb8e73072cb7004dc9433541a25c68f238c2c42d \
    "bin/$pacote" | sha256sum -c -
tar -xzf "bin/$pacote" -C bin --strip-components=1

bin/vep --version
~~~

**Conferência.** Deve aparecer `vep 1.0.0`. [Release do VEP-rs](https://github.com/natera-open-source/vep-rs/releases/tag/v1.0.0)

### Célula 20 · Construir o cache de transcritos

O cache é construído a partir do FASTA indexado na célula 05 e do GTF filtrado na célula 07.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

bin/vep-cache-builder --species homo_sapiens --assembly GRCh38 --release 116 \
    --gtf referencias/ensembl116.3genes.gtf \
    --genome-fasta referencias/GRCh38.chr9_17_19.fa \
    --output-dir referencias/cache-grch38
~~~

**Conferência.** O cache deve conter **96 transcritos em três cromossomos**.

### Célula 21 · Anotar os VCFs e cruzar com o ClinVar

`--check_ref` confere o REF. `--hgvs` inclui a nomenclatura HGVS. `--custom` consulta o ClinVar local com `type=exact`, usando a posição e os alelos normalizados.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

clinvar=referencias/clinvar.aula.vcf.gz
campos=CLNSIG%CLNREVSTAT%CLNDN%ONC%ONCREVSTAT%ONCDN%SCI%SCIREVSTAT%SCIDN

for tumor in WP017 WP019; do
    bin/vep --offline --assembly GRCh38 \
        --json_cache referencias/cache-grch38 \
        --fasta referencias/GRCh38.chr9_17_19.fa --check_ref \
        --vcf --hgvs --allele_number --fork 2 --no_stats --force_overwrite \
        --custom "file=$clinvar,short_name=ClinVar,format=vcf,type=exact,coords=0,fields=$campos" \
        -i "entradas/$tumor.norm.vcf.gz" -o "resultados/$tumor.vep.vcf"
done

ls -lh resultados/*.vep.vcf
~~~

**Conferência.** As saídas são `WP017.vep.vcf` e `WP019.vep.vcf`.

### Célula 22 · Ler o cabeçalho de CSQ

No `CSQ`, `|` separa campos de uma anotação e a vírgula separa anotações. Encontre `SYMBOL`, `Consequence`, `HGVSc` e os campos vindos do ClinVar.

~~~bash
%%bash
grep '^##INFO=<ID=CSQ,' /content/bsb2026-pratica/resultados/WP017.vep.vcf
~~~

## 6. Construir e interpretar a tabela

### Célula 23 · Transformar CSQ e FORMAT em uma tabela

Leia a ordem de `CSQ` no cabeçalho e combine cada anotação com as contagens do tumor e do normal. A célula 15 mostrou a ordem das amostras nestes VCFs.

~~~python
from pathlib import Path
from urllib.parse import unquote
import pandas as pd

pasta = Path("/content/bsb2026-pratica")
campos_vep = [
    "SYMBOL", "Consequence", "Feature", "HGVSc", "HGVSp", "EXON",
    "ClinVar", "ClinVar_CLNSIG", "ClinVar_CLNDN", "ClinVar_CLNREVSTAT",
    "ClinVar_ONC", "ClinVar_ONCDN", "ClinVar_ONCREVSTAT",
    "ClinVar_SCI", "ClinVar_SCIDN", "ClinVar_SCIREVSTAT",
]
linhas = []

for caso in ("WP017", "WP019"):
    with (pasta / f"resultados/{caso}.vep.vcf").open() as vcf:
        for linha in vcf:
            # O cabeçalho determina a ordem dos campos de cada anotação.
            if linha.startswith("##INFO=<ID=CSQ,"):
                campos_csq = linha.split("Format: ", 1)[1].split('"')[0].split("|")
            if linha.startswith("#"):
                continue

            col = linha.rstrip("\n").split("\t")
            info = dict(campo.split("=", 1) for campo in col[7].split(";") if "=" in campo)
            formato = col[8].split(":")
            registro = dict(zip(["CHROM", "POS", "REF", "ALT", "FILTER"],
                                [col[0], col[1], col[3], col[4], col[6]]))
            registro["Caso"] = caso

            # FORMAT identifica DP, AD e AF nas duas colunas de amostra.
            for papel, valores in zip(("tumor", "normal"), col[9:11]):
                amostra = dict(zip(formato, valores.split(":")))
                for campo in ("DP", "AD", "AF"):
                    registro[f"{campo}_{papel}"] = amostra.get(campo, ".")

            # Uma mesma variante pode ter várias anotações por transcrito.
            for texto in info["CSQ"].split(","):
                efeito = dict(zip(campos_csq, texto.split("|")))
                anotacao = {campo: unquote(efeito.get(campo) or ".") for campo in campos_vep}
                linhas.append({**registro, **anotacao})

variantes = pd.DataFrame(linhas)
variantes.to_csv(pasta / "resultados/consequencias.tsv", sep="\t", index=False)
display(variantes[["Caso", "SYMBOL", "Consequence", "Feature"]].head(8))
~~~

**Conferência.** A tabela tem mais linhas do que variantes porque cada alelo pode ter várias anotações.

### Célula 24 · Encontrar os transcritos MANE Select

Usamos o acesso Ensembl **com versão** que aparece antes dos dois-pontos no `HGVSc`.

~~~python
mane = pd.read_csv(pasta / "referencias/mane.aula.tsv", sep="\t", dtype=str)

variantes["Ensembl_nuc"] = variantes["HGVSc"].str.split(":", n=1).str[0]
resumo = variantes.merge(
    mane[["Ensembl_nuc", "RefSeq_nuc"]], on="Ensembl_nuc", how="inner",
    validate="many_to_one",
)

display(resumo[["Caso", "SYMBOL", "RefSeq_nuc", "HGVSc", "Consequence", "FILTER"]])
~~~

**Conferência.** O resumo contém **CALR, JAK2 e TP53**, com um transcrito MANE Select para cada variante.

### Célula 25 · Calcular a VAF observada

Para os registros bialélicos, calculamos `100 × AD_alt / (AD_ref + AD_alt)`. A tabela preserva também o campo `AF` do Mutect2.

~~~python
def vaf_observada(ad):
    if ad in ("", "."):
        return None
    ref, alt = map(int, ad.split(","))
    total = ref + alt
    return round(100 * alt / total, 1) if total else None

for papel in ("tumor", "normal"):
    resumo[f"VAF_{papel}_pct"] = resumo[f"AD_{papel}"].map(vaf_observada)

resumo.to_csv(pasta / "resultados/resumo_mane.tsv", sep="\t", index=False)
display(resumo[["Caso", "SYMBOL", "AD_tumor", "VAF_tumor_pct", "AD_normal", "VAF_normal_pct"]])
~~~

**Conferência.** CALR tem **40 de 102** leituras alternativas no tumor, cerca de **39,2%**. Compare o valor com o normal e com `AF_tumor`.

### Célula 26 · Ler as classificações no ClinVar

`CLNSIG` trata da classificação germinativa, `ONC` da oncogenicidade e `SCI` do impacto clínico somático. Leia a condição e o status de revisão correspondentes. Um ponto indica campo ausente no recorte.

~~~python
display(resumo[["SYMBOL", "ClinVar", "ClinVar_CLNSIG", "ClinVar_ONC",
                "ClinVar_SCI", "ClinVar_SCIDN", "ClinVar_SCIREVSTAT"]])
~~~

**Conferência.** Localize o identificador de CALR, **97006**. Registre a versão do ClinVar junto aos valores consultados. [Classificações do ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/)

### Célula 27 · Filtrar e ler as evidências do CIViC

Separe os itens aceitos **19, 1387 e 1482** do TSV integral baixado na célula 13. Observe o perfil molecular, a doença e o tipo de evidência.

~~~python
civic = pd.read_csv(pasta / "brutos/civic-evidence.tsv", sep="\t", dtype=str)
selecionados = civic.loc[
    civic["evidence_id"].isin(["19", "1387", "1482"])
    & civic["evidence_status"].str.lower().eq("accepted")
]

colunas = ["evidence_id", "molecular_profile", "disease",
           "evidence_type", "evidence_level", "evidence_civic_url"]
selecionados[colunas].to_csv(pasta / "resultados/civic.aula.tsv", sep="\t", index=False)
display(selecionados[colunas])
~~~

**Conferência.** Os itens de CALR investigam a mesma classe de alterações em contextos diferentes. [CIViC 1387](https://civicdb.org/links/evidence_items/1387) · [CIViC 1482](https://civicdb.org/links/evidence_items/1482)

### Célula 28 · Registrar versões e hashes

Guarde as versões das fontes e ferramentas, as datas de download e os SHA‑256 dos arquivos de origem. Esses dados identificam a corrida e permitem comparar duas execuções.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

{
    printf 'Montagem\tGRCh38\nEnsembl\t116\nMANE\t1.5\n'
    bcftools view -h brutos/clinvar.grch38.vcf.gz | awk '/^##fileDate=/'
    printf 'ClinVar baixado em UTC\t'
    cat brutos/clinvar.download_utc.txt
    printf 'CIViC baixado em UTC\t'
    cat brutos/civic.download_utc.txt
    samtools --version | sed -n '1p'
    bcftools --version | sed -n '1p'
    bin/vep --version
} > resultados/versoes.txt

sha256sum brutos/chr{9,17,19}.fa.gz brutos/ensembl116.gtf.gz \
    brutos/clinvar.grch38.vcf.gz brutos/mane1.5.tsv.gz brutos/civic-evidence.tsv \
    brutos/WP{017,019}.vcf.gz > resultados/fontes.sha256

cat resultados/versoes.txt
~~~

## Discussão em duplas

1. **CALR.** Qual é a consequência no MANE Select? Qual registro CIViC discute prognóstico em mielofibrose?
2. **TP53.** Há leituras alternativas no normal? Quais filtros justificam revisão?
3. **JAK2.** Quais informações desapareceriam se tivéssemos apenas o tumor?

Para guardar a análise, baixe `resumo_mane.tsv`, `civic.aula.tsv`, `versoes.txt` e `fontes.sha256` pela aba **Arquivos** do Colab.

### Célula extra · Ocultar o normal em uma cópia

Compare as colunas de amostra nos dois VCFs. A cópia preserva o resultado da chamada pareada e oculta o normal. A demonstração do docente usa BAMs para executar a chamada tumor-only.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

awk 'BEGIN {FS=OFS="\t"}
    /^##normal_sample=/ {next}
    /^##/ {print; next}
    {NF=10; print}' resultados/WP019.vep.vcf > resultados/WP019.normal-oculto.vcf

grep -H '^#CHROM' resultados/WP019.vep.vcf resultados/WP019.normal-oculto.vcf
~~~

A demonstração complementar do Mutect2 usa WP043/WP044 em **GRCh37**. [Comandos de apoio para o docente](TERMINAL.md)



