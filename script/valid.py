import json
import glob
import os
import pandas as pd
import sys
import re

# ==========================================
#               CONFIGURATION
# ==========================================
# Adjust these patterns to match your folder structure exactly
FASTP_PATTERN  = "results/qc/fastp/**/*.json" 
BOWTIE_PATTERN = "results/depleted_fastq/**/*.log.txt"  # Pattern for depletion logs
STAR_PATTERN   = "results/aligned/**/*Log.final.out"

# Validation Thresholds
THRESHOLDS = {
    # RNA-seq
    'rna_min_len': 50.0,
    'rna_max_depletion': 95.0, # If >95% reads are rRNA, your library failed
    
    # Ribo-seq
    'ribo_min_len': 26.0,
    'ribo_max_len': 40.0,
    'ribo_min_depletion': 5.0, # Expect SUBSTANTIAL rRNA removal
    
    # Alignment
    'min_unique_map_rna': 60.0,
    'min_unique_map_ribo': 30.0 
}

# ==========================================
#             HELPER FUNCTIONS
# ==========================================

def clean_sample_name(filename):
    """Normalizes names to a common ID (e.g. LC001_normal)"""
    base = filename.replace('.fastp.json', '').replace('_Log.final.out', '').replace('.bowtie2.log.txt', '')
    # Remove .rna, .ribo, _RNA, _Ribo (Case Insensitive)
    clean = re.sub(r'[._](rna|ribo)', '', base, flags=re.IGNORECASE)
    clean = re.sub(r'_Ribo', '', clean, flags=re.IGNORECASE)
    clean = re.sub(r'_RNA', '', clean, flags=re.IGNORECASE)
    return clean

def get_type_from_path(filepath):
    if "ribo" in filepath.lower(): return "RIBO"
    return "RNA"

# ==========================================
#             PARSERS
# ==========================================

def parse_fastp(file_path):
    try:
        with open(file_path, 'r') as f:
            data = json.load(f)
        summary = data.get('summary', {})
        filename = os.path.basename(file_path)
        s_type = get_type_from_path(file_path)
        
        return {
            'Merge_ID': f"{clean_sample_name(filename)}_{s_type}",
            'Original_Name': filename.replace('.fastp.json', ''),
            'Type': s_type,
            'Raw_Reads_M': round(summary.get('before_filtering', {}).get('total_reads', 0) / 1e6, 2),
            'Mean_Len': summary.get('after_filtering', {}).get('read1_mean_length', 0),
            'Adapter_Rate': round(data.get('adapter_cutting', {}).get('adapter_trimmed_reads', 0) / 
                                  summary.get('before_filtering', {}).get('total_reads', 1) * 100, 2)
        }
    except: return None

def parse_bowtie_depletion(file_path):
    """
    Parses Bowtie2 log to see how much rRNA/Mito was removed.
    'overall alignment rate' = % of reads that were rRNA (Depleted).
    """
    try:
        with open(file_path, 'r') as f:
            content = f.read()
            
        # Extract overall alignment rate
        match = re.search(r"([\d\.]+)% overall alignment rate", content)
        depletion_rate = float(match.group(1)) if match else 0.0
        
        filename = os.path.basename(file_path)
        s_type = get_type_from_path(file_path)
        
        return {
            'Merge_ID': f"{clean_sample_name(filename)}_{s_type}",
            'Depletion_Rate': depletion_rate # % of reads REMOVED (rRNA)
        }
    except: return None

def parse_star(file_path):
    metrics = {}
    try:
        with open(file_path, 'r') as f:
            for line in f:
                if "|" not in line: continue
                key, val = [x.strip() for x in line.split("|", 1)]
                if "Uniquely mapped reads %" in key:
                    metrics['Unique_Map_Rate'] = float(val.strip().replace("%",""))
                elif "% of reads mapped to multiple loci" in key:
                    metrics['Multi_Map_Rate'] = float(val.strip().replace("%",""))
        
        filename = os.path.basename(file_path)
        s_type = get_type_from_path(file_path)
        return {
            'Merge_ID': f"{clean_sample_name(filename)}_{s_type}",
            'Unique_Map_Rate': metrics.get('Unique_Map_Rate', 0),
            'Multi_Map_Rate': metrics.get('Multi_Map_Rate', 0)
        }
    except: return None

# ==========================================
#             VALIDATION LOGIC
# ==========================================

def get_status(row):
    warnings = []
    
    # 1. FASTP Check
    if row['Type'] == 'RNA' and row['Mean_Len'] < THRESHOLDS['rna_min_len']:
        warnings.append(f"Short Read ({row['Mean_Len']}bp)")
    if row['Type'] == 'RIBO' and row['Adapter_Rate'] < 1.0 and row['Mean_Len'] > 40:
        warnings.append("Undigested (>40bp)")

    # 2. Depletion Check
    if pd.notnull(row['Depletion_Rate']):
        if row['Depletion_Rate'] < 1.0:
            warnings.append("No rRNA Depletion")
        if row['Type'] == 'RNA' and row['Depletion_Rate'] > THRESHOLDS['rna_max_depletion']:
            warnings.append("Over-Depleted (>95% lost)")

    # 3. Alignment Check
    if pd.notnull(row['Unique_Map_Rate']):
        limit = THRESHOLDS['min_unique_map_rna'] if row['Type'] == 'RNA' else THRESHOLDS['min_unique_map_ribo']
        if row['Unique_Map_Rate'] < limit:
            warnings.append("Low Genomic Mapping")
    else:
        warnings.append("No Alignment Log")

    return ", ".join(warnings) if warnings else "PASS"

# ==========================================
#                 MAIN
# ==========================================

def main():
    # --- Step 1: Input Quality (FASTP) ---
    print("\n[Step 1] Checking Input Quality (FASTP)...")
    files_fastp = glob.glob(FASTP_PATTERN, recursive=True)
    df_fastp = pd.DataFrame([parse_fastp(f) for f in files_fastp if parse_fastp(f)])
    if df_fastp.empty: sys.exit("No FASTP logs found!")
    print(f"   Found {len(df_fastp)} logs.")

    # --- Step 2: rRNA Depletion (BOWTIE2) ---
    print("\n[Step 2] Checking rRNA/Mito Depletion (Bowtie2)...")
    files_bowtie = glob.glob(BOWTIE_PATTERN, recursive=True)
    df_bowtie = pd.DataFrame([parse_bowtie_depletion(f) for f in files_bowtie if parse_bowtie_depletion(f)])
    print(f"   Found {len(df_bowtie)} logs.")

    # --- Step 3: Genome Alignment (STAR) ---
    print("\n[Step 3] Checking Genome Alignment (STAR)...")
    files_star = glob.glob(STAR_PATTERN, recursive=True)
    df_star = pd.DataFrame([parse_star(f) for f in files_star if parse_star(f)])
    print(f"   Found {len(df_star)} logs.")

    # --- Step 4: Merge & Report ---
    print("\n[Step 4] Compiling Final Report...")
    
    # Merge Sequence: Fastp -> Bowtie -> STAR
    df_merged = pd.merge(df_fastp, df_bowtie, on='Merge_ID', how='left')
    df_merged = pd.merge(df_merged, df_star, on='Merge_ID', how='left')
    
    # Apply Logic
    df_merged['Status'] = df_merged.apply(get_status, axis=1)
    
    # Select Columns & Sort
    cols = ['Original_Name', 'Type', 'Mean_Len', 'Depletion_Rate', 'Unique_Map_Rate',  'Status']
    df_final = df_merged[cols].sort_values(by=['Original_Name'])
    
    # Rename for Clarity
    df_final = df_final.rename(columns={
        'Mean_Len': 'Len (bp)',
        'Depletion_Rate': 'rRNA % (Removed)',
        'Unique_Map_Rate': 'Genome % (Kept)'
    })

    print("\n" + "="*120)
    print(f"FULL PIPELINE VALIDATION REPORT")
    print("="*120)
    print(df_final.to_string(index=False, formatters={
        'rRNA % (Removed)': '{:.1f}%'.format,
        'Genome % (Kept)': '{:.1f}%'.format
    }))
    print("="*120)
    print("Key:")
    print("  - rRNA % (Removed): Reads aligned to rRNA/Mito. These are discard.")
    print("  - Genome % (Kept):  Clean reads that mapped uniquely to the Human Genome.")
    print("="*120)

if __name__ == "__main__":
    main()