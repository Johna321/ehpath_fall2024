#!/usr/bin/env python3
"""
Process EHPath results into a unified CSV format
"""

import os
import re
import csv
import ast
from pathlib import Path

def parse_pathway(pathway_str):
    """Parse pathway string and return as list and length"""
    # Remove quotes and convert to list
    pathway_str = pathway_str.strip('"')
    try:
        pathway = ast.literal_eval(pathway_str)
        return pathway, len(pathway) - 1  # -1 because length is number of hops
    except:
        return [], 0

def determine_experiment_details(filename):
    """Determine experiment type from filename"""
    if "control" in filename:
        return "Control", "None", "Mn"
    elif "all5HTP" in filename:
        return "5-HTP", "All", "Mn"
    elif "PHE_Mn" in filename:
        position = re.search(r'(\d{3,4})_PHE', filename)
        pos = position.group(1) if position else "96"  # Default for W96 experiments
        return "PHE", pos, "Mn" 
    elif "PHE" in filename:
        position = re.search(r'(\d{3,4}).*PHE', filename)
        pos = position.group(1) if position else "96"
        return "PHE", pos, "PHE"
    else:
        position = re.search(r'(\d{3,4})_acceptor', filename)
        pos = position.group(1) if position else "96"  # Default for W96 experiments
        return "5-HTP", pos, "5-HTP"

def process_result_file(filepath, experiment_id):
    """Process a single result file"""
    results = []
    filename = os.path.basename(filepath)
    sub_type, position, acceptor_type = determine_experiment_details(filename)
    
    with open(filepath, 'r') as f:
        lines = f.readlines()
    
    # Skip header lines and process data
    data_started = False
    rank = 1
    
    for line in lines:
        line = line.strip()
        if line.startswith('"[') and line.count(',') >= 2:
            # This is a data line - need to carefully parse CSV with pathway containing commas
            # Find the closing bracket and quote
            bracket_end = line.find(']"')
            if bracket_end != -1:
                pathway_str = line[:bracket_end+2]
                remaining = line[bracket_end+2:].lstrip(',')
                parts = remaining.split(',')
                
                if len(parts) >= 2:
                    try:
                        rate_constant = float(parts[0])
                        residence_time = float(parts[1])
                        
                        pathway, path_length = parse_pathway(pathway_str)
                        
                        results.append({
                            'Experiment_ID': experiment_id,
                            'Substitution_Type': sub_type,
                            'Position_Modified': position,
                            'Acceptor_Type': acceptor_type,
                            'Pathway': str(pathway),
                            'Rate_Constant_s-1': rate_constant,
                            'Residence_Time_s': residence_time,
                            'Pathway_Length': path_length,
                            'Rank': rank,
                            'Notes': f"Source: {filename}"
                        })
                        rank += 1
                    except ValueError:
                        continue
    
    return results

def main():
    base_dir = Path("/home/john/Professional/research_angerhofer/fall2024")
    
    # Define all result files to process
    result_files = [
        # Main results directory
        ("OxDC_5HTP/results/EHPath_274_acceptor_results.csv", "W274_5HTP"),
        ("OxDC_5HTP/results/EHPath_348_acceptor_results.csv", "W348_5HTP"), 
        ("OxDC_5HTP/results/EHPath_1096_acceptor_results.csv", "W1096_5HTP"),
        ("OxDC_5HTP/results/EHPath_1171_acceptor_results.csv", "W1171_5HTP"),
        ("OxDC_5HTP/results/EHPath_274_PHE_Mn_acceptor_results.csv", "W274_PHE_Mn"),
        ("OxDC_5HTP/results/EHPath_348_PHE_Mn_acceptor_results.csv", "W348_PHE_Mn"),
        ("OxDC_5HTP/results/EHPath_1096_PHE_Mn_acceptor_results.csv", "W1096_PHE_Mn"),
        ("OxDC_5HTP/results/EHPath_1171_PHE_Mn_acceptor_results.csv", "W1171_PHE_Mn"),
        ("OxDC_5HTP/results/EHPath_all5HTP_acceptor_Mn_results.csv", "All_5HTP_Mn"),
        ("OxDC_5HTP/results/EHPath_control_results.csv", "Control"),
        # Additional experiments
        ("5HTP96_acceptor_dimer/EHPath_mn_dimer_hole_410-1408_intersubunit.csv", "W96_5HTP_Dimer"),
        ("5HTP96_acceptor_trimer/W96_to_5HTP_acceptor_results.csv", "W96_5HTP_Trimer"),
    ]
    
    all_results = []
    
    for rel_path, exp_id in result_files:
        filepath = base_dir / rel_path
        if filepath.exists():
            print(f"Processing {filepath}...")
            results = process_result_file(filepath, exp_id)
            all_results.extend(results)
            print(f"  Added {len(results)} pathways")
        else:
            print(f"Warning: File not found: {filepath}")
    
    # Write to master CSV
    output_file = base_dir / "OxDC_EHPath_Master_Results.csv"
    
    if all_results:
        fieldnames = [
            'Experiment_ID', 'Substitution_Type', 'Position_Modified', 
            'Acceptor_Type', 'Pathway', 'Rate_Constant_s-1', 
            'Residence_Time_s', 'Pathway_Length', 'Rank', 'Notes'
        ]
        
        with open(output_file, 'w', newline='') as csvfile:
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(all_results)
        
        print(f"\nMaster CSV created: {output_file}")
        print(f"Total pathways processed: {len(all_results)}")
        print(f"Unique experiments: {len(set(r['Experiment_ID'] for r in all_results))}")
    else:
        print("No results found to process!")

if __name__ == "__main__":
    main()