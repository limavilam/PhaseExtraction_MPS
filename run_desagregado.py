"""Desagregado de variantes ClinVar por enzima -> salida/desagregado_MPS_<fecha>.xlsx

Uso:  python run_desagregado.py                       (IDUA IDS SGSH NAGLU GALNS GLB1)
      python run_desagregado.py IDUA IDS              (solo esos genes)
Variables opcionales: NCBI_API_KEY, NCBI_EMAIL. Caché: salida/cache_clinvar_vcv/ (~15-20 min la primera vez)."""
import sys
from mps_extractor.desagregado import run

if __name__ == "__main__":
    R, V, xlsx = run(sys.argv[1:] or None, salida="salida")
    print("Excel:", xlsx)
    print(R[["gen", "numero_total_variantes", "Deleción (n)", "Inserción (n)", "Corrimiento de marco (n)",
             "P/LP (n)", "% transiciones", "% transversiones"]].to_string(index=False))
