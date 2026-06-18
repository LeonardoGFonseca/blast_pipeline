# Pipeline de Alinhamento BLAST NCBI (Proteínas)

Este repositório contém um pipeline em Python projetado para automatizar o alinhamento de sequências de proteínas (em formato FASTA) contra as bases de dados do NCBI (por padrão, a **Swiss-Prot**) utilizando a API online do NCBI. 

O pipeline é ideal para caracterizar a função de proteínas de várias estirpes bacterianas ou virais de forma rápida e organizada.

## 🌟 Funcionalidades
* **Preservação de Ordem:** Os ficheiros CSV individuais mantêm a ordem exata em que as sequências aparecem no ficheiro FASTA original.
* **Processamento em Lote (Batching):** Agrupa os genes de cada estirpe num único pedido para a API do NCBI, reduzindo o tempo de execução de horas para minutos.
* **Cálculo de Métricas Importantes:** Extrai o ID do NCBI, a função da proteína, a percentagem de identidade (`Percent_Identity`) e o Query Cover total (`Query_Cover`).
* **Tratamento de Erros:** Caso uma sequência não encontre homólogos na base de dados, ela permanece marcada como "Sem correspondência" para não alterar a ordem das linhas.
* **Consolidação Automática:** No final da execução, o script **junta automaticamente todos os CSVs individuais num único CSV mestre** (`todos_resultados_blast.csv`) e adiciona a coluna **`Strain_ID`** para que saibas a que estirpe pertence cada linha.

---

## 📂 Estrutura do Repositório
```text
├── blast_pipeline.py      # O script principal em Python
├── requirements.txt       # Dependências do projeto (Biopython)
├── README.md              # Instruções de utilização (este ficheiro)
├── README.txt             # Cópia em formato texto simples
├── fastas/                # Pasta onde deves colocar os teus ficheiros .fasta
└── resultados/            # Pasta onde o pipeline irá gravar os CSVs individuais e o mestre
```

---

## 🛠️ Pré-requisitos e Instalação

### 1. Instalar o Python
Certifica-te de que tens o Python 3 instalado no teu sistema. Podes verificar correndo no terminal:
```bash
python --version
```

### 2. Instalar as Dependências
Navega até à pasta do projeto no teu terminal e instala os pacotes requeridos através do `requirements.txt`:
```bash
pip install -r requirements.txt
```

---

## ⚙️ Configuração (Antes de Correr)

Abre o ficheiro `blast_pipeline.py` com o teu editor de texto favorito. No topo do ficheiro, encontrarás a secção de **Configuração** onde podes ajustar as seguintes variáveis:

1. **`EMAIL`** *(Obrigatório)*: Altera para o teu endereço de e-mail. O NCBI exige um contacto para fins de controle de tráfego da API.
   ```python
   EMAIL = "o_teu_email@exemplo.com"
   ```
2. **`DATABASE`**: Define a base de dados do NCBI para fazer a pesquisa.
   * `"swissprot"` *(Padrão)*: Excelente para encontrar funções de proteínas revistas e curadas por humanos.
   * `"nr"`: Base de dados gigante ("non-redundant"). Útil se não encontrares nada na Swiss-Prot, mas os resultados podem conter termos vagos como "hypothetical protein".
   ```python
   DATABASE = "swissprot"
   ```
3. **`INPUT_DIR`**: Pasta onde estão os ficheiros `.fasta` a ler (padrão é `./fastas`).
4. **`OUTPUT_DIR`**: Pasta onde serão guardados os CSVs (padrão é `./resultados`).
5. **`CONSOLIDATED_FILENAME`**: Nome do ficheiro consolidado final que agrupa todas as estirpes (padrão é `todos_resultados_blast.csv`).

---

## 🚀 Como Executar o Pipeline

1. Cria a pasta `fastas` no mesmo diretório do script e coloca lá os teus ficheiros de estirpes (ex: `estirpe_1.fasta`, `estirpe_2.fa`).
2. Executa o pipeline pelo terminal:
   ```bash
   python blast_pipeline.py
   ```
3. O terminal mostrará o progresso do envio de cada estirpe. Há um intervalo de 10 segundos configurado entre estirpes para respeitar as políticas de uso da API do NCBI.
4. Quando terminar, encontrarás na pasta `resultados/`:
   * Os CSVs individuais de cada estirpe (ex: `estirpe_1_blast_results.csv`).
   * O ficheiro unificado de todas as estirpes: **`todos_resultados_blast.csv`**.

---

## 📊 Formato dos Resultados

### 1. Ficheiro Consolidado (`todos_resultados_blast.csv`)
Este ficheiro junta todas as estirpes e contém as seguintes colunas:

| Coluna | Descrição |
| :--- | :--- |
| **`Strain_ID`** | O nome da estirpe (extraído do nome do ficheiro FASTA original). |
| **`Query_ID`** | O identificador original da proteína presente no teu ficheiro FASTA. |
| **`NCBI_ID`** | O número de acesso (Accession ID) do melhor hit encontrado no NCBI. |
| **`Protein_Function`** | A descrição da função da proteína extraída da base de dados. |
| **`Percent_Identity`** | A percentagem de correspondência exata de aminoácidos no alinhamento. |
| **`Query_Cover`** | A percentagem da tua sequência que está coberta pelo alinhamento. |

### 2. Ficheiros Individuais (ex: `estirpe_1_blast_results.csv`)
Contêm as mesmas colunas descritas acima, com exceção da coluna `Strain_ID` (já que o próprio nome do ficheiro identifica a estirpe).

---

## ⚠️ Notas Importantes
* **Limite de Sequências:** Este script envia as sequências de cada ficheiro juntas para otimizar o tempo. É recomendado que cada ficheiro `.fasta` não tenha mais do que 50-100 sequências para evitar que o pedido exceda o tamanho limite do servidor web do NCBI.
