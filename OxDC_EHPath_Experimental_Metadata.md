# Oxalate Decarboxylase Electron Hole Hopping Pathway Analysis
## Experimental Metadata and Documentation

## Experimental Design

### Protein Structure
- **PDB ID:** 5vg3 (Oxalate decarboxylase dimer structure)
- **Configuration:** A-B dimer with intersubunit pathway analysis
- **Chains:** A and B subunits analyzed for intersubunit electron transfer

### Redox Centers
- **Electron Donor:** Mn(II)/Mn(III) center at residue 410 (chain A)
  - Coordinates: (43.625, -19.427, 81.772)
  - Residue type: MND in calculations
  - Reorganization energy (λ): 0.36 eV
  - Oxidation potential (E°): 1.10 V

- **Electron Acceptors (Variable):**
  - **Mn center:** Residue 1408 (chain B) - coordinates: (62.998, -23.145, 90.345)
  - **Modified amino acids:** 5-HTP or TRP at positions 274, 348, 1096, 1171

### Amino Acid Substitutions Studied

#### Target Positions
1. **W274 (Tryptophan 274)**
   - Modified to: 5-HTP or PHE
   - Location: Chain A

2. **W348 (Tryptophan 348)**  
   - Modified to: 5-HTP or PHE
   - Location: Chain A

3. **W1096 (Tryptophan 1096)**
   - Modified to: 5-HTP or PHE
   - Location: Chain B

4. **W1171 (Tryptophan 1171)**
   - Modified to: 5-HTP or PHE
   - Location: Chain B

5. **W96 (Additional studies)**
   - Modified to: 5-HTP
   - Special dimer/trimer configurations

#### Substitution Types
- **5-HTP (5-Hydroxytryptophan):** Enhanced electron donor with lower oxidation potential (E° = 0.20 V)
- **PHE (Phenylalanine):** Control substitution with high oxidation potential (E° = 0.05 V), poor electron donor
- **Control:** Native tryptophan residues (E° = 1.00 V)

---

## Experimental Conditions

### Calculation Parameters
- **Transfer Type:** Hole transfer (type_da = "hole")
- **Temperature:** 298.15 K (25°C)
- **Pathways Analyzed:** Top 10 ranked by mean residence time
- **Reorganization Energy Scaling:** Variable α parameter, set to 0.05 for these experiments

### Marcus Theory Parameters
**Reorganization Energies (λ):**
- Mn centers: 0.36 eV
- Cysteine: 1.27 eV  
- Methionine: 1.08 eV
- Tyrosine: 1.02 eV
- Tryptophan: 0.95 eV
- 5-HTP: 0.95 eV
- Phenylalanine: 0.95 eV

**Oxidation Potentials (E°):**
- MND (donor): 1.10 V
- MNA (acceptor): 0.8 V  
- TRP: 1.00 V
- 5-HTP: 0.20 V
- PHE: 0.05 V
- TYR: 0.96 V
- CYS: 0.92 V
- MET: 1.66 V

---

## Results Summary

### Experiments Completed (12 total)

#### Individual 5-HTP Substitutions (4 experiments)
1. **W274_5HTP:** W274→5-HTP, 5-HTP as acceptor
2. **W348_5HTP:** W348→5-HTP, 5-HTP as acceptor  
3. **W1096_5HTP:** W1096→5-HTP, 5-HTP as acceptor
4. **W1171_5HTP:** W1171→5-HTP, 5-HTP as acceptor

#### PHE Control + Mn Acceptor (4 experiments)
5. **W274_PHE_Mn:** W274→PHE, Mn as acceptor
6. **W348_PHE_Mn:** W348→PHE, Mn as acceptor
7. **W1096_PHE_Mn:** W1096→PHE, Mn as acceptor  
8. **W1171_PHE_Mn:** W1171→PHE, Mn as acceptor

#### Multi-substitution Controls (2 experiments)
9. **All_5HTP_Mn:** All positions→5-HTP, Mn as acceptor
10. **Control:** Native enzyme, Mn as acceptor

#### Additional W96 Studies (2 experiments)  
11. **W96_5HTP_Dimer:** W96→5-HTP dimer configuration
12. **W96_5HTP_Trimer:** W96→5-HTP trimer configuration

---

### File Locations
- **Master Dataset:** `OxDC_EHPath_Master_Results.csv`
- **Processing Script:** `process_ehpath_results.py`
