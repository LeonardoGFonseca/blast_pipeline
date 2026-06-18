import os
import glob
import time
import csv
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

# ==================== CONFIGURAÇÃO (Altera aqui) ====================

# Pasta de entrada onde tens os ficheiros .fasta das estirpes
# Podes indicar um caminho absoluto ou relativo à localização deste script
INPUT_DIR = "./fastas"

# Pasta de saída onde os ficheiros .csv serão criados
OUTPUT_DIR = "./resultados"

# Base de dados do NCBI (ex: "swissprot" ou "nr")
DATABASE = "swissprot"

# E-mail necessário para o NCBI identificar o utilizador da API
EMAIL = "o_teu_email@exemplo.com"

# Programa BLAST ("blastp" é o correto para sequências de proteínas)
BLAST_PROGRAM = "blastp"

# Tempo de espera (em segundos) entre cada estirpe para evitar bloqueios
DELAY_BETWEEN_STRAINS = 10

# Nome do ficheiro consolidado final (será guardado na OUTPUT_DIR)
CONSOLIDATED_FILENAME = "todos_resultados_blast.csv"

# ====================================================================

def run_blast_for_strain(fasta_path, output_csv_path):
    """Lê o FASTA, faz o BLAST das sequências e grava o CSV final mantendo a ordem."""
    
    # 1. Ler as sequências do FASTA original para garantir a ordem
    try:
        records = list(SeqIO.parse(fasta_path, "fasta"))
    except Exception as e:
        print(f"Erro ao ler o ficheiro FASTA {fasta_path}: {e}")
        return

    if not records:
        print(f"Aviso: Nenhuma sequência encontrada em {fasta_path}")
        return

    # Criar um único texto multi-FASTA para enviar todas de uma vez
    fasta_string = ""
    query_ids_in_order = []
    for r in records:
        fasta_string += f">{r.id}\n{str(r.seq)}\n"
        query_ids_in_order.append(r.id)

    print(f"A enviar {len(records)} proteínas da estirpe '{os.path.basename(fasta_path)}' para o NCBI...")
    
    NCBIWWW.email = EMAIL
    
    # 2. Fazer a chamada à API do NCBI
    try:
        result_handle = NCBIWWW.qblast(
            program=BLAST_PROGRAM,
            database=DATABASE,
            sequence=fasta_string
        )
    except Exception as e:
        print(f"Erro ao ligar ao NCBI para {fasta_path}: {e}")
        return

    # 3. Ler e parsear o XML gerado
    try:
        blast_records = list(NCBIXML.parse(result_handle))
    except Exception as e:
        print(f"Erro ao ler os resultados XML do NCBI para {fasta_path}: {e}")
        return
    finally:
        result_handle.close()

    # 4. Extrair os dados respeitando a ordem original
    csv_rows = []
    for i, query_id in enumerate(query_ids_in_order):
        # Garantir segurança caso o NCBI devolva menos registos que o esperado
        if i >= len(blast_records):
            csv_rows.append({
                "Query_ID": query_id,
                "NCBI_ID": "Erro: Sem resposta do BLAST",
                "Protein_Function": "Erro no alinhamento",
                "Percent_Identity": "N/A",
                "Query_Cover": "N/A"
            })
            continue

        record = blast_records[i]
        
        if record.alignments:
            # Pegar no melhor hit (primeiro alinhamento)
            best_hit = record.alignments[0]
            ncbi_id = best_hit.accession
            function_desc = best_hit.hit_def
            
            # Pegar no melhor HSP
            best_hsp = best_hit.hsps[0]
            percent_identity = (best_hsp.identities / best_hsp.align_length) * 100
            
            # Calcular o Query Cover combinando os HSPs
            query_len = record.query_length
            aligned_ranges = []
            for hsp in best_hit.hsps:
                start = min(hsp.query_start, hsp.query_end)
                end = max(hsp.query_start, hsp.query_end)
                aligned_ranges.append((start, end))
            
            # Fundir intervalos de alinhamento sobrepostos
            aligned_ranges.sort()
            merged_ranges = []
            for r in aligned_ranges:
                if not merged_ranges or merged_ranges[-1][1] < r[0]:
                    merged_ranges.append(r)
                else:
                    merged_ranges[-1] = (merged_ranges[-1][0], max(merged_ranges[-1][1], r[1]))
            
            total_aligned_len = sum(end - start + 1 for start, end in merged_ranges)
            query_cover = (total_aligned_len / query_len) * 100 if query_len > 0 else 0
            
            csv_rows.append({
                "Query_ID": query_id,
                "NCBI_ID": ncbi_id,
                "Protein_Function": function_desc,
                "Percent_Identity": f"{percent_identity:.2f}",
                "Query_Cover": f"{query_cover:.2f}"
            })
        else:
            # Se não encontrar correspondências
            csv_rows.append({
                "Query_ID": query_id,
                "NCBI_ID": "Sem correspondência",
                "Protein_Function": "Função desconhecida / Sem homólogos encontrados",
                "Percent_Identity": "0.00",
                "Query_Cover": "0.00"
            })

    # 5. Guardar os dados no CSV correspondente à estirpe
    os.makedirs(os.path.dirname(output_csv_path), exist_ok=True)
    try:
        with open(output_csv_path, mode="w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f, 
                fieldnames=["Query_ID", "NCBI_ID", "Protein_Function", "Percent_Identity", "Query_Cover"]
            )
            writer.writeheader()
            writer.writerows(csv_rows)
        print(f"Sucesso: Resultados guardados em {output_csv_path}")
    except Exception as e:
        print(f"Erro ao gravar o ficheiro CSV {output_csv_path}: {e}")

def consolidate_csvs(output_dir, consolidated_path):
    """Lê todos os CSVs individuais e junta-os num único CSV, adicionando a coluna Strain_ID."""
    print("A consolidar todos os resultados individuais num único ficheiro...")
    
    search_pattern = os.path.join(output_dir, "*_blast_results.csv")
    csv_files = glob.glob(search_pattern)
    
    # Excluir o próprio ficheiro consolidado da lista (caso ele já existisse)
    csv_files = [f for f in csv_files if os.path.abspath(f) != os.path.abspath(consolidated_path)]
    
    if not csv_files:
        print("Nenhum ficheiro CSV individual encontrado para consolidar.")
        return

    consolidated_rows = []
    # Definir colunas do CSV final (com o Strain_ID no início)
    fieldnames = ["Strain_ID", "Query_ID", "NCBI_ID", "Protein_Function", "Percent_Identity", "Query_Cover"]

    for csv_file in sorted(csv_files):
        # Determinar o ID da estirpe baseando-se no nome do ficheiro
        filename = os.path.basename(csv_file)
        strain_id = filename.replace("_blast_results.csv", "")
        
        try:
            with open(csv_file, mode="r", newline="", encoding="utf-8") as f:
                reader = csv.DictReader(f)
                for row in reader:
                    # Construir a nova linha com a estirpe
                    new_row = {"Strain_ID": strain_id}
                    new_row.update(row)
                    consolidated_rows.append(new_row)
        except Exception as e:
            print(f"Erro ao ler o ficheiro {csv_file} para consolidação: {e}")

    try:
        with open(consolidated_path, mode="w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(consolidated_rows)
        print(f"Sucesso: Todos os resultados foram consolidados em '{consolidated_path}'!")
    except Exception as e:
        print(f"Erro ao gravar o ficheiro consolidado: {e}")

def main():
    # Encontrar todos os ficheiros .fasta ou .fa na pasta de entrada
    search_pattern = os.path.join(INPUT_DIR, "*")
    fasta_files = [f for f in glob.glob(search_pattern) if f.lower().endswith(('.fasta', '.fa', '.fna', '.faa'))]
    
    if not fasta_files:
        print(f"Nenhum ficheiro FASTA encontrado na pasta: '{INPUT_DIR}'")
        print("Cria a pasta e coloca lá os teus ficheiros .fasta primeiro.")
        return

    print(f"Encontrados {len(fasta_files)} ficheiros FASTA para processar.\n")
    
    for fasta_file in fasta_files:
        # Definir o nome do CSV de saída baseado no nome do ficheiro FASTA
        filename = os.path.basename(fasta_file)
        name_without_ext = os.path.splitext(filename)[0]
        output_csv = os.path.join(OUTPUT_DIR, f"{name_without_ext}_blast_results.csv")
        
        print(f"--- Processando estirpe: {name_without_ext} ---")
        run_blast_for_strain(fasta_file, output_csv)
        
        # Esperar um pouco antes do próximo envio para respeitar a API do NCBI
        print(f"A aguardar {DELAY_BETWEEN_STRAINS} segundos...")
        time.sleep(DELAY_BETWEEN_STRAINS)
        print()

    # Consolidar todos os CSVs gerados
    consolidated_csv_path = os.path.join(OUTPUT_DIR, CONSOLIDATED_FILENAME)
    consolidate_csvs(OUTPUT_DIR, consolidated_csv_path)
    
    print("\nPipeline concluído com sucesso!")

if __name__ == "__main__":
    main()
