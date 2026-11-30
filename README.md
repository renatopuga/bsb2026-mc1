# BSB2026 MC1 mini-course
**MC1: Somatic variant analysis: tumor vs. normal and tumor-only**

Renato David Puga / Hospital Israelita Albert Einstein / 46 seats

## BSB 2026 · Análise somática no Google Colab

**Minicurso de Renato Puga · FMRP-USP, Ribeirão Preto**
**30 de novembro de 2026 · 08h30–12h00** · [Programação oficial](https://bsb.sbc.org.br/2026/#schedule)

Vamos montar um notebook do zero e seguir três variantes de **CALR**, **JAK2** e **TP53**. O ponto de partida são dois VCFs do Mutect2. Ao final, teremos um VCF anotado por amostra e uma tabela para discutir a consequência molecular, o suporte nas leituras e a evidência para a doença.

## Antes da primeira célula

1. Abra o [Google Colab](https://colab.research.google.com/), crie um **novo notebook** e conecte um runtime de CPU.
2. Clique em **+ Código** para cada etapa abaixo. Copie um bloco inteiro por célula e execute com **Shift + Enter**.
3. Mantenha `%%bash` na primeira linha das células Bash. Nas células Python, cole o código como está. As últimas células Python usam tabelas criadas nas anteriores.

O repositório fornece os recortes de referência e das bases. Os VCFs das amostras serão baixados na célula 03. Cada célula Bash começa no diretório de que precisa. Os arquivos ficam no runtime do Colab durante a sessão.

## Preparação

### Célula 01 · Criar as pastas

Uma pasta para cada tipo de arquivo. `mkdir -p` cria as pastas e permite repetir a célula.

~~~bash
%%bash
set -euo pipefail

mkdir -p /content/bsb2026-pratica/{entradas,referencias,bin,resultados}
cd /content/bsb2026-pratica
pwd
ls
~~~

**Conferência.** Você deve ver `bin`, `entradas`, `referencias` e `resultados`.

### Célula 02 · Trazer o material para o Colab

A célula usa o clone do GitHub quando ele estiver acessível. Se estiver usando o pacote da aula, envie o **bsb2026.zip** atualizado para `/content` pela aba **Arquivos** antes de executar. Com o ZIP presente, a célula o descompacta.

~~~bash
%%bash
set -euo pipefail

if [[ ! -d /content/bsb2026/recursos ]]; then
    if [[ -f /content/bsb2026.zip ]]; then
        unzip -qn /content/bsb2026.zip 'bsb2026/*' -d /content
    else
        GIT_TERMINAL_PROMPT=0 git clone --depth 1 \
            https://github.com/renatopuga/bsb2026-mc1.git /content/bsb2026
    fi
fi

ls /content/bsb2026/recursos
~~~

**Conferência.** Procure `grch38.aula.fa.gz` e `clinvar.2026-11-22.aula.vcf.gz`.

### Célula 03 · Baixar dois VCFs de entrada

Copiamos os VCFs GRCh38 de **WP017** e **WP019**, fixando a revisão do repositório de origem. Cada VCF inclui o tumor e seu normal pareado.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

revisao=b514d68a953787d595e5b9b672c090bd08349fb5
origem="https://raw.githubusercontent.com/renatopuga/lmabrasil-hg38/$revisao"

for tumor in WP017 WP019; do
    curl -fLsS --retry 2 --max-time 90 \
        "$origem/liftOver_${tumor}_hg19ToHg38.vcf.gz" \
        -o "entradas/$tumor.vcf.gz"
    gzip -t "entradas/$tumor.vcf.gz"
done

ls -lh entradas/
~~~

**Conferência.** Os dois arquivos devem aparecer em `entradas/`. [VCFs de origem](https://github.com/renatopuga/lmabrasil-hg38/tree/b514d68a953787d595e5b9b672c090bd08349fb5)

### Célula 04 · Identificar tumor, normal e campos do VCF

`gzip -dc` lê o VCF compactado. `awk` mostra as linhas que identificam as amostras e definem três campos de `FORMAT`. Leia o cabeçalho `#CHROM` da esquerda para a direita.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

for vcf in entradas/WP017.vcf.gz entradas/WP019.vcf.gz; do
    printf '\n%s\n' "$vcf"
    gzip -dc "$vcf" | awk '/^#CHROM|^##(tumor_sample|normal_sample)=|^##FORMAT=<ID=(DP|AD|AF),/'
done
~~~

**Conferência.** WP017 vem com WP018 e WP019 com WP020. `DP` é profundidade, `AD` contém as contagens de leitura para os alelos e `AF` traz a fração alélica estimada pelo caller.

### Célula 05 · Separar o FASTA e as bases de anotação

O FASTA didático preserva as coordenadas de **GRCh38** nas janelas de CALR, JAK2 e TP53. Os índices permitem que o VEP-rs busque regiões do FASTA e do ClinVar. MANE e CIViC entram nas tabelas ao final.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

kit=/content/bsb2026/recursos
cp "$kit"/grch38.aula.fa.gz{,.fai,.gzi} referencias/
cp "$kit"/clinvar.2026-11-22.aula.vcf.gz{,.tbi} referencias/
cp "$kit"/mane-1.5.aula.tsv "$kit"/civic.aula.tsv referencias/

cut -f1,2 referencias/grch38.aula.fa.gz.fai
~~~

**Conferência.** O índice FASTA mostra os contigs `9`, `17` e `19` e seus comprimentos. [Proveniência dos recursos](recursos/FONTES.md)

### Célula 06 · Construir o GTF de três genes

A entrada é um recorte regional do Ensembl 116. Mantemos o cabeçalho e usamos a coluna 9 para selecionar CALR, JAK2 e TP53. O GTF contém as coordenadas de genes, transcritos e éxons.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica/referencias

gzip -dc /content/bsb2026/fontes-recursos/ensembl.gtf.gz |
    awk -F '\t' '/^#/ || ($1 ~ /^(9|17|19)$/ && $9 ~ /gene_name "(CALR|JAK2|TP53)";/)' |
    gzip -6 -n > ensembl116.3genes.gtf.gz

sha256sum -c /content/bsb2026/recursos/SHA256SUMS
~~~

**Conferência.** A lista de SHA‑256 deve indicar `OK` para o GTF, o FASTA e os demais recursos da aula.

### Célula 07 · Instalar o VEP-rs

Baixamos o binário **1.0.0 para Linux x86_64**, verificamos o SHA‑256 e extraímos os executáveis em `bin/`.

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

### Célula 08 · Montar o cache a partir do FASTA e do GTF

O cache organiza os modelos de transcritos que o VEP-rs consulta. Compare os dois argumentos de entrada com os arquivos que acabamos de preparar.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

bin/vep-cache-builder --species homo_sapiens --assembly GRCh38 --release 116 \
    --gtf referencias/ensembl116.3genes.gtf.gz \
    --genome-fasta referencias/grch38.aula.fa.gz \
    --output-dir referencias/cache-grch38
~~~

**Conferência.** O cache deve conter **96 transcritos em três cromossomos**.

## Anotação e leitura dos resultados

### Célula 09 · Recortar os alelos da aula

Selecione as três variantes por posição e alelo. O trecho mantém os cabeçalhos, as colunas do tumor e do normal e o `FILTER` original. TP53 entra como caso de revisão técnica.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

gzip -dc entradas/WP017.vcf.gz |
    awk -F '\t' '/^#/ ||
        ($1=="chr17" && $2==7669662 && $4=="T" && $5=="G") ||
        ($1=="chr19" && $2==12943750 && length($4)==53 && $5=="A")' \
    > entradas/WP017.aula.vcf

gzip -dc entradas/WP019.vcf.gz |
    awk -F '\t' '/^#/ || ($1=="chr9" && $2==5073770 && $4=="G" && $5=="T")' \
    > entradas/WP019.aula.vcf

awk -F '\t' '!/^#/ {print FILENAME, $1, $2, $4, $5, $7}' entradas/*.aula.vcf
~~~

**Conferência.** Você deve ver dois registros em WP017 e um em WP019. A deleção de CALR tem 53 bases no REF do VCF porque o alelo inclui a base de ancoragem.

### Célula 10 · Anotar os dois VCFs com VEP-rs

`--check_ref` compara REF com a referência. `--vcf` grava a anotação em `INFO/CSQ`. A opção `--custom` adiciona dados locais do ClinVar por correspondência de alelo.

~~~bash
%%bash
set -euo pipefail
cd /content/bsb2026-pratica

clinvar=referencias/clinvar.2026-11-22.aula.vcf.gz
campos=CLNSIG%CLNREVSTAT%CLNDN%ONC%ONCREVSTAT%ONCDN%SCI%SCIREVSTAT%SCIDN

for tumor in WP017 WP019; do
    bin/vep --offline --assembly GRCh38 \
        --json_cache referencias/cache-grch38 \
        --fasta referencias/grch38.aula.fa.gz --check_ref \
        --vcf --hgvs --allele_number --fork 2 --no_stats --force_overwrite \
        --custom "file=$clinvar,short_name=ClinVar,format=vcf,type=exact,coords=0,fields=$campos" \
        -i "entradas/$tumor.aula.vcf" -o "resultados/$tumor.vep.vcf"
done

ls -lh resultados/
~~~

**Conferência.** Saídas `WP017.vep.vcf` e `WP019.vep.vcf`. Cada registro pode ter várias anotações, uma para cada consequência reportada no modelo de transcrito.

### Célula 11 · Ler o cabeçalho do CSQ

O cabeçalho define a ordem dos campos. No `CSQ`, `|` separa os campos de uma anotação e a vírgula separa anotações. Encontre `SYMBOL`, `Consequence`, `HGVSc` e os campos de ClinVar.

~~~bash
%%bash
grep '^##INFO=<ID=CSQ,' /content/bsb2026-pratica/resultados/WP017.vep.vcf
~~~

### Célula 12 · Transformar CSQ e FORMAT em uma tabela

Agora usamos Python. O código lê a ordem de `CSQ` do cabeçalho, depois combina cada anotação com as leituras de tumor e normal. Na célula 04 conferimos que, nestes arquivos, o tumor é a primeira coluna de amostra.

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

**Conferência.** Você deve ver mais linhas do que variantes. Cada linha representa uma anotação do `CSQ`.

### Célula 13 · Encontrar o transcrito MANE Select

O MANE relaciona um transcrito Ensembl a um transcrito RefSeq. Usamos o identificador **com versão** que aparece antes dos dois-pontos no `HGVSc`.

~~~python
mane = pd.read_csv(pasta / "referencias/mane-1.5.aula.tsv", sep="\t", dtype=str)

variantes["Ensembl_nuc"] = variantes["HGVSc"].str.split(":", n=1).str[0]
resumo = variantes.merge(
    mane[["Ensembl_nuc", "RefSeq_nuc"]], on="Ensembl_nuc", how="inner",
    validate="many_to_one",
)

display(resumo[["Caso", "SYMBOL", "RefSeq_nuc", "HGVSc", "Consequence", "FILTER"]])
~~~

**Conferência.** O resumo deve trazer **CALR, JAK2 e TP53**, com um transcrito MANE Select por variante.

### Célula 14 · Calcular a VAF observada

Para estes registros bialélicos, calculamos `100 × AD_alt / (AD_ref + AD_alt)`. A tabela mantém também `AF`, a estimativa original do Mutect2.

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

**Conferência.** CALR tem **40 de 102** leituras alternativas no tumor, cerca de **39,2%**. Compare o normal pareado e o valor de `AF_tumor`.

### Célula 15 · Ler o contexto no ClinVar

No ClinVar, `CLNSIG` trata da classificação germinativa, `ONC` da oncogenicidade e `SCI` do impacto clínico somático. Consulte a condição e o status de revisão do eixo em discussão.

~~~python
display(resumo[["SYMBOL", "ClinVar", "ClinVar_CLNSIG", "ClinVar_ONC",
                "ClinVar_SCI", "ClinVar_SCIDN", "ClinVar_SCIREVSTAT"]])
~~~

**Conferência.** CALR tem identificador **97006**. Compare os valores de `CLNSIG`, `ONC` e `SCI` para esse alelo. Um ponto indica campo ausente no recorte. [Classificações do ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/docs/clinsig/)

### Célula 16 · Ler a evidência no CIViC

Abra a tabela de evidências e olhe o perfil molecular, a doença e o tipo de evidência.

~~~python
civic = pd.read_csv(pasta / "referencias/civic.aula.tsv", sep="\t")
display(civic[["evidence_id", "molecular_profile", "disease",
               "evidence_type", "evidence_civic_url"]])
~~~

**Conferência.** Os itens CIViC **1387** e **1482** discutem a mesma classe de alterações de CALR em doenças e contextos diferentes. [CIViC 1387](https://civicdb.org/links/evidence_items/1387) · [CIViC 1482](https://civicdb.org/links/evidence_items/1482)

## Discussão em duplas

1. **CALR.** Qual é a consequência molecular? Qual item CIViC discute prognóstico em mielofibrose?
2. **TP53.** Há leituras do alelo alternativo no normal? Quais filtros motivam a revisão técnica?
3. **JAK2.** Se apenas o tumor estivesse disponível, quais informações do normal seriam perdidas para interpretar a variante?

Abra a aba **Arquivos** no Colab e baixe `/content/bsb2026-pratica/resultados/resumo_mane.tsv` para guardar sua tabela.

## Célula extra · Ocultar o normal em uma cópia

Compare as colunas de amostra nos dois VCFs. A cópia preserva o resultado da chamada pareada e oculta o normal. Para comparar as chamadas dos dois modos, o docente refaz o Mutect2 a partir do BAM.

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


