"""Desagregado de variantes ClinVar por enzima (todas las clases de variante, no solo missense).

Produce un Excel con:
  * Desagregado_por_enzima: una fila por enzima y una columna por campo solicitado
    (total, deleciones, inserciones, duplicaciones, SNV, afectación del marco de lectura,
    clasificación, % transiciones / transversiones, consecuencias fenotípicas, edad, clínica,
    características fenotípicas y evidencia de los dos alelos).
  * Variantes: una fila por variante con los mismos campos a nivel de variante.
  * Fenotipos, Signos_clinicos, Edad_ClinVar, Clinica_literatura, Excluidas, Diccionario,
    Registro_consultas.

Fuente: ClinVar VCV completo (NCBI E-utilities efetch rettype=vcv). Las respuestas se guardan
en <salida>/cache_clinvar_vcv/ (una por lote), así que una ejecución interrumpida se reanuda.
"""
import datetime as dt
import hashlib
import pathlib
import re
import shutil
import tempfile
import time
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd

from . import clients as K
from . import config as C

GENES_SELECCIONADOS = ["IDUA", "IDS", "SGSH", "NAGLU", "GALNS", "GLB1"]
ENFERMEDAD = {**C.PANEL, "GLB1": "MPS IVB / gangliosidosis GM1"}
# Transcrito MANE Select de cada gen (mps_identificadores_verificados.csv)
MANE_NM = {"IDUA": "NM_000203.5", "IDS": "NM_000202.8", "SGSH": "NM_000199.5", "NAGLU": "NM_000263.4",
           "HGSNAT": "NM_152419.3", "GNS": "NM_002076.4", "GALNS": "NM_000512.5", "GLB1": "NM_000404.4",
           "ARSB": "NM_000046.5", "GUSB": "NM_000181.4", "HYAL1": "NM_033159.4"}
LOTE = 25                      # VCV por solicitud efetch
MAX_LONGITUD_PB = 10_000       # variantes más largas se excluyen (eventos estructurales)
MAX_GENES_NO_LOC = 2           # registros que abarcan más genes se excluyen

# Edad y clínica según registros / cohortes publicados (verificados en la búsqueda de 2026-11)
# (gen, fenotipo, edad de inicio, edad de diagnóstico, clínica, fuente)
LITERATURA = [
    ("IDUA", "MPS I-H (Hurler, grave)", "0,5 años", "0,8 años (registro MPS I, n=891); 1,0 año (n=987)",
     "Hernias y facies tosca tempranas, hepatoesplenomegalia, disostosis múltiple, opacidad corneal, deterioro cognitivo progresivo",
     "D'Aco et al. 2012; Beck et al. 2014 (Genet Med, doi:10.1038/gim.2014.25)"),
    ("IDUA", "MPS I-H/S (Hurler-Scheie)", "1,5–1,8 años", "3,8–4,0 años",
     "Afectación somática moderada, cognición conservada o levemente afectada; hernias y facies tosca",
     "D'Aco et al. 2012; Beck et al. 2014"),
    ("IDUA", "MPS I-S (Scheie, atenuado)", "5,3 años", "9,3–9,4 años",
     "Opacidad corneal, túnel carpiano, rigidez articular, valvulopatía; inteligencia normal; diagnóstico tardío frecuente",
     "Beck et al. 2014; GeneReviews NBK1162"),
    ("IDS", "MPS II (Hunter), ligada al X", "1,5 años",
     "3,0–3,5 años (Hunter Outcome Survey); neuronopática 4,0 y no neuronopática 5,0 años en la cohorte adulta",
     "Facies tosca, macrocefalia, hepatoesplenomegalia, hernias, contracturas; afectación cognitiva en la forma neuronopática",
     "Wraith et al. 2008 (HOS); Hunter Outcome Survey (EE. UU.) 2026; Orphanet J Rare Dis 2024 (doi:10.1186/s13023-024-03464-8)"),
    ("SGSH", "MPS IIIA (Sanfilippo A)", "2–6 años (retraso del lenguaje / conducta)", "4,4 años (cohorte española, n=34)",
     "Retraso del lenguaje, hiperactividad, conductas autistas, trastorno del sueño, regresión, epilepsia; somático leve",
     "Delgadillo et al. 2013 (Orphanet J Rare Dis 8:189)"),
    ("NAGLU", "MPS IIIB (Sanfilippo B)", "similar a MPS IIIA", "3,1 años (cohorte española, n=11); 4,4 años (Taiwán, n=24)",
     "Como MPS IIIA, con gran variabilidad; NAGLU también causa CMT2V (neuropatía axonal del adulto)",
     "Delgadillo et al. 2013; cohorte de Taiwán, Am J Med Genet 2018"),
    ("GALNS", "MPS IVA (Morquio A)", "1–3 años (media 2,1)", "4,7 años (media, n=326); 3,6 años (mediana, MARS)",
     "Displasia esquelética progresiva, talla baja, pectus carinatum, platispondilia, inestabilidad atlantoaxial; cognición normal",
     "Montaño et al. 2007 (J Inherit Metab Dis); MARS 2022 (Mol Genet Metab)"),
    ("GLB1", "Gangliosidosis GM1 (infantil / juvenil / adulta)",
     "Mediana de 2,5 meses (infantil), 1,8 años (juvenil), 3 años (adulta), en una cohorte de 18 pacientes",
     "No se obtuvo una mediana de diagnóstico en esta búsqueda",
     "Neurodegeneración, hipotonía, convulsiones, mancha rojo cereza (infantil); distonía en la forma adulta",
     "Resumen de congreso, J Inborn Errors Metab Screen 2016 (doi:10.1177/2326409816653634)"),
    ("GLB1", "MPS IVB (Morquio B)", "Infancia (variable)", "No se obtuvo una cifra en esta búsqueda",
     "Displasia esquelética similar a Morquio A, más leve, con cognición conservada",
     "Sin cifra verificada en esta búsqueda; completar con GeneReviews GLB1"),
]
LIT_COLS = ["gen", "fenotipo", "edad_inicio_sintomas", "edad_diagnostico", "clinica", "fuente"]

REGLAS_FENOTIPO = {
    "IDUA": [("mps-i-h/s", "MPS I-H/S (Hurler-Scheie)"), ("hurler-scheie", "MPS I-H/S (Hurler-Scheie)"),
             ("mps-i-s", "MPS I-S (Scheie)"), ("scheie", "MPS I-S (Scheie)"), ("hurler", "MPS I-H (Hurler)"),
             ("mucopolysaccharidosis type 1", "MPS I (sin subtipo)"), ("idua-related", "MPS I (sin subtipo)")],
    "IDS": [("mps-ii", "MPS II (Hunter)"), ("hunter", "MPS II (Hunter)"), ("ids-related", "MPS II (Hunter)"),
            ("mps-iii", "Otra MPS asignada (probable error de remisión)")],
    "SGSH": [("mps-iii-a", "MPS IIIA (Sanfilippo A)"), ("sgsh-related", "MPS IIIA (Sanfilippo A)"), ("sanfilippo", "MPS IIIA (Sanfilippo A)")],
    "NAGLU": [("charcot", "CMT axonal tipo 2V"), ("mps-iii-b", "MPS IIIB (Sanfilippo B)"),
              ("naglu-related", "MPS IIIB (Sanfilippo B)"), ("mucopolysaccharidosis", "MPS IIIB (Sanfilippo B)"), ("sanfilippo", "MPS IIIB (Sanfilippo B)")],
    "GALNS": [("mps-iv-a", "MPS IVA (Morquio A)"), ("morquio", "MPS IVA (Morquio A)"), ("galns-related", "MPS IVA (Morquio A)")],
    "GLB1": [("mps-iv-b", "MPS IVB (Morquio B)"), ("infantile gm1", "GM1 tipo 1 (infantil)"),
             ("type 2", "GM1 tipo 2 (infantil tardía / juvenil)"), ("type 3", "GM1 tipo 3 (adulta)"),
             ("gm1", "GM1 (sin tipo)"), ("glb1-related", "Trastorno GLB1 (sin subtipo)")],
}
NO_FENOTIPO = {"not provided", "not specified", "see cases", "inborn genetic diseases", "multiple conditions", ""}

ESTRELLAS = {"practice guideline": 4, "reviewed by expert panel": 3,
             "criteria provided, multiple submitters, no conflicts": 2,
             "criteria provided, conflicting classifications": 1, "criteria provided, single submitter": 1}

EFECTOS = ["Missense", "Sin sentido (parada prematura)", "Corrimiento de marco", "Inserción/deleción en marco",
           "Pérdida del codón de inicio", "Splicing canónico (±1,2)", "Sinónima", "Intrónica (fuera de ±1,2)",
           "5'UTR", "3'UTR", "Otra / no determinada"]
TIPOS = ["SNV", "Deleción", "Inserción", "Duplicación", "Indel (deleción-inserción)", "Otra estructural"]
CLASES = ["P/LP", "VUS", "B/LB", "Conflictiva", "Otra/sin clasificación"]
ESTADOS_ALELO = ["Dos alelos (campo estructurado)", "Hemicigoto declarado", "Dos alelos (texto libre)",
                 "Hemicigoto (texto libre)", "Hemicigoto inferido (IDS, varón afectado)",
                 "Solo un alelo reportado", "Conteo de alelos sin cigosidad", "Sin información"]
GENOTIPO_COMPLETO = set(ESTADOS_ALELO[:5])

# 1. Descarga y lectura del XML VCV
def _efetch_vcv(ids, cache_dir):
    key = hashlib.sha1(",".join(ids).encode()).hexdigest()[:12]
    f = cache_dir / f"vcv_{key}.xml"
    if f.exists():
        return f.read_text()
    url = C.EUTILS + "efetch.fcgi"
    p = K._ncbi_params(db="clinvar", id=",".join(ids), rettype="vcv", is_variationid="true")
    txt = K._post(url, p).text
    time.sleep(C.NCBI_DELAY)
    K._log("NCBI ClinVar", "E-utilities efetch (VCV)", f"{len(ids)} VariationID ({ids[0]}…)",
           K._public_url(url, {**p, "id": f"{ids[0]},…({len(ids)})"}), len(ids))
    f.write_text(txt)
    return txt


def _txt(e, path):
    x = e.find(path) if e is not None else None
    return x.text.strip() if x is not None and x.text else ""


def _parse_va(va, gen):
    """Devuelve (fila de variante, lista de observaciones por SCV)."""
    v = dict(gen=gen, variation_id=va.get("VariationID"), VCV=va.get("Accession"),
             nombre=va.get("VariationName"), tipo_variacion_ClinVar=va.get("VariationType"),
             n_SCV=va.get("NumberOfSubmissions"))
    rec = va.find("ClassifiedRecord")
    if rec is None:
        return v, []
    sa = rec.find("SimpleAllele")
    if sa is not None:
        genes = sa.findall("GeneList/Gene")
        v["genes_registro"] = ";".join(sorted({g.get("Symbol") for g in genes}))
        v["n_genes_no_LOC"] = len({g.get("Symbol") for g in genes if not g.get("Symbol", "").startswith("LOC")})
        for sl in sa.findall("Location/SequenceLocation"):
            if sl.get("Assembly") == "GRCh38":
                v.update(chr=sl.get("Chr"), inicio_GRCh38=sl.get("start"), fin_GRCh38=sl.get("stop"),
                         REF=sl.get("referenceAlleleVCF") or "", ALT=sl.get("alternateAlleleVCF") or "")
        # Solo el transcrito MANE Select del gen consultado: en regiones donde dos genes se
        # superponen (p. ej. IDUA/SLC26A1) el registro trae también los HGVS del gen vecino.
        mcs, hc, hp = set(), "", ""
        acc_gen = MANE_NM.get(gen, "").split(".")[0]
        for h in sa.findall("HGVSlist/HGVS"):
            ne = h.find("NucleotideExpression")
            if h.get("Type") != "coding" or ne is None or ne.get("sequenceAccession") != acc_gen:
                continue
            for mc in h.findall("MolecularConsequence"):
                if mc.get("Type"): mcs.add(mc.get("Type"))
            if not hc or ne.get("MANESelect") == "true":
                hc = _txt(ne, "Expression")
                pe = h.find("ProteinExpression")
                hp = _txt(pe, "Expression") if pe is not None else ""
        v.update(consecuencia_ClinVar=";".join(sorted(mcs)), HGVS_c=hc, HGVS_p=hp)
    gc = rec.find("Classifications/GermlineClassification")
    v["clasificacion_ClinVar"] = _txt(gc, "Description")
    v["estado_revision"] = _txt(gc, "ReviewStatus")
    tm = {}
    for m in rec.findall("TraitMappingList/TraitMapping"):
        mg = m.find("MedGen")
        if mg is not None:
            tm.setdefault(m.get("ClinicalAssertionID"), set()).add(mg.get("Name"))
    obs = []
    for ca in rec.findall("ClinicalAssertionList/ClinicalAssertion"):
        acc = ca.find("ClinVarAccession")
        cl = ca.find("Classification")
        base = dict(gen=gen, variation_id=v["variation_id"], SCV=acc.get("Accession") if acc is not None else "",
                    remitente=acc.get("SubmitterName") if acc is not None else "",
                    clasificacion_SCV=_txt(cl, "GermlineClassification"), comentario_SCV=_txt(cl, "Comment")[:1500],
                    fenotipo_SCV=";".join(sorted(tm.get(ca.get("ID"), []))))
        ois = ca.findall("ObservedInList/ObservedIn") or [None]
        for oi in ois:
            o = dict(base)
            if oi is not None:
                s = oi.find("Sample")
                o.update(origen=_txt(s, "Origin"), afectado=_txt(s, "AffectedStatus"), sexo=_txt(s, "Sex"))
                for a in (s.findall("Age") if s is not None else []):
                    o[f"edad_{a.get('Type')}"] = a.text
                    o["edad_unidad"] = a.get("age_unit")
                d = []
                for at in oi.findall("ObservedData/Attribute"):
                    t = at.get("Type")
                    if t in ("Homozygote", "SingleHeterozygote", "CompoundHeterozygote", "Hemizygote", "VariantAlleles"):
                        o[t] = at.get("integerValue")
                    elif t == "Description" and at.text and at.text != "not provided":
                        d.append(at.text)
                o["descripcion_observacion"] = " | ".join(d)[:2000]
            obs.append(o)
    return v, obs


def descargar(genes, salida):
    cache = pathlib.Path(salida) / "cache_clinvar_vcv"
    cache.mkdir(parents=True, exist_ok=True)
    variantes, observaciones = [], []
    for g in genes:
        n, ids = K.esearch("clinvar", f"{g}[gene]", base="NCBI ClinVar")
        print(f"{g}: {n} registros ClinVar", flush=True)
        for i in range(0, len(ids), LOTE):
            root = ET.fromstring(_efetch_vcv(ids[i:i + LOTE], cache))
            for va in root.findall(".//VariationArchive"):
                v, o = _parse_va(va, g)
                variantes.append(v); observaciones.extend(o)
    V = pd.DataFrame(variantes).fillna("")
    O = pd.DataFrame(observaciones).fillna("")
    for c in ["edad_minimum", "edad_maximum", "edad_unidad", "afectado", "sexo", "descripcion_observacion",
              "Homozygote", "SingleHeterozygote", "CompoundHeterozygote", "Hemizygote", "VariantAlleles"]:
        if c not in O.columns: O[c] = ""
    return V, O

# 2. Clasificación de cada variante
def clase(c):
    c = c.lower()
    if "conflicting" in c: return "Conflictiva"
    if c.startswith(("pathogenic", "likely pathogenic")): return "P/LP"
    if c.startswith(("benign", "likely benign")): return "B/LB"
    if "uncertain" in c: return "VUS"
    return "Otra/sin clasificación"


def tipo_variante(r):
    m = {"single nucleotide variant": "SNV", "Deletion": "Deleción", "Duplication": "Duplicación",
         "Insertion": "Inserción", "Indel": "Indel (deleción-inserción)"}
    t = r.tipo_variacion_ClinVar
    if t in m: return m[t]
    if t == "Microsatellite":                      # repeticiones: se decide por la longitud REF/ALT
        lr, la = len(r.REF), len(r.ALT)
        if lr and la:
            return "Deleción" if la < lr else "Duplicación" if la > lr else "Indel (deleción-inserción)"
        h = r.HGVS_c or r.nombre
        return "Deleción" if "del" in h else "Duplicación" if "dup" in h else "Inserción" if "ins" in h else "Otra estructural"
    return "Otra estructural"


def efecto_marco(r):
    """Efecto sobre el marco abierto de lectura, a partir de HGVS c./p. del transcrito MANE."""
    p = r.HGVS_p.split(":")[-1] if r.HGVS_p else ""
    c = r.HGVS_c.split(":")[-1] if r.HGVS_c else ""
    if p:
        if "fs" in p: return "Corrimiento de marco"
        if re.search(r"Met1(\?|[A-Z][a-z]{2}$|del|_)", p): return "Pérdida del codón de inicio"
        if "ext" in p: return "Otra / no determinada"         # pérdida del codón de parada
        if re.search(r"^p\.\(?[A-Z][a-z]{2}\d+(Ter|\*)\)?$", p): return "Sin sentido (parada prematura)"
        if any(k in p for k in ("del", "ins", "dup")):
            if "Ter" in p:                                    # indel que crea un Ter: decide la longitud
                d = abs(len(r.ALT) - len(r.REF)) if r.REF and r.ALT else None
                return "Corrimiento de marco" if d is not None and d % 3 else "Sin sentido (parada prematura)"
            return "Inserción/deleción en marco"
        if p.endswith("="): return "Sinónima"
        if re.search(r"^p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}$", p): return "Missense"
    if c:
        if re.search(r"\d[+-][12](?!\d)", c): return "Splicing canónico (±1,2)"
        if c.startswith("c.-"): return "5'UTR"
        if c.startswith("c.*"): return "3'UTR"
        if re.search(r"\d[+-]\d", c): return "Intrónica (fuera de ±1,2)"
    cons = r.consecuencia_ClinVar
    for k, lab in [("frameshift", "Corrimiento de marco"), ("nonsense", "Sin sentido (parada prematura)"),
                   ("splice donor", "Splicing canónico (±1,2)"), ("splice acceptor", "Splicing canónico (±1,2)"),
                   ("inframe", "Inserción/deleción en marco"), ("missense", "Missense"), ("synonymous", "Sinónima"),
                   ("5 prime UTR", "5'UTR"), ("3 prime UTR", "3'UTR"), ("intron", "Intrónica (fuera de ±1,2)")]:
        if k in cons: return lab
    return "Otra / no determinada"


def afecta_marco(e):
    if e == "Corrimiento de marco": return "Sí (corrimiento)"
    if e in ("Sin sentido (parada prematura)", "Pérdida del codón de inicio"): return "No, pero trunca la proteína"
    if e in ("Missense", "Inserción/deleción en marco", "Sinónima"): return "No (se conserva el marco)"
    if e == "Splicing canónico (±1,2)": return "Posible (depende del exón afectado)"
    return "No aplica (no codificante)"


def ts_tv(r):
    a, b = r.REF.upper(), r.ALT.upper()
    if r.tipo_variante == "SNV" and len(a) == 1 and len(b) == 1 and a != b and {a, b} <= set("ACGT"):
        return "Transición" if {a, b} <= {"A", "G"} or {a, b} <= {"C", "T"} else "Transversión"
    return ""


def grupo_fenotipo(t, g):
    t0 = t.lower()
    if t0 in NO_FENOTIPO: return None
    for k, lab in REGLAS_FENOTIPO.get(g, []):
        if k in t0: return lab
    if re.search(r"syndrome|mucopolysaccharidosis|gangliosidosis|disease|disorder|deficiency", t0):
        return None                                    # nombre de enfermedad sin subtipo: no es un signo
    return "HPO"                                       # término de signo clínico


def _anios(x, u):
    try: x = float(x)
    except (TypeError, ValueError): return np.nan
    return {"months": x / 12, "weeks": x / 52, "days": x / 365}.get(u, x)


def rango_edad(lo, hi):
    if np.isnan(lo) and np.isnan(hi): return ""
    lo = hi if np.isnan(lo) else lo
    hi = lo if np.isnan(hi) else hi
    if hi < 10: return "0–9 años"
    if lo >= 10 and hi < 20: return "10–19 años"
    if lo >= 20 and hi < 40: return "20–39 años"
    if lo >= 40: return "≥40 años"
    if lo < 10 and hi <= 10: return "0–9 años"
    return "rango amplio"


# Minería de texto libre para el segundo alelo 
_PERSONA = re.compile(r"patient|proband|individual|affected|case|sibling|child|famil|boy|girl|male|female|subject|person")
_POBL = re.compile(r"gnomad|population|exac|control|database|1000 genomes|topmed|allele frequency")
_COMP = re.compile(r"compound[ -]?heterozyg|compound het\b|in trans|in-trans|biallelic|bi-allelic|"
                   r"second (?:pathogenic |likely pathogenic )?(?:variant|allele|mutation)|\bpm3\b")
_FASE = re.compile(r"parental testing|parents|maternal|paternal|segregat|phase|in trans")


def _texto_alelos(t):
    t = t.lower(); comp = homo = hemi = fase = False
    for s in re.split(r"(?<=[.;])\s+", t):
        if _POBL.search(s) or not (_PERSONA.search(s) or "pm3" in s): continue
        c = bool(_COMP.search(s))
        h = "homozyg" in s and not re.search(r"not (?:been )?(?:observed|reported|detected)|absent", s)
        comp |= c; homo |= h; hemi |= "hemizyg" in s; fase |= bool(_FASE.search(s)) and (c or h)
    return comp, homo, hemi, fase


def anotar(V, O):
    V = V.copy()
    V["longitud_pb"] = pd.to_numeric(V.fin_GRCh38, errors="coerce") - pd.to_numeric(V.inicio_GRCh38, errors="coerce") + 1
    V["n_genes_no_LOC"] = pd.to_numeric(V.n_genes_no_LOC, errors="coerce").fillna(1)
    vecino = (V.n_genes_no_LOC > 1) & (V.HGVS_c == "")       # registro de 2 genes sin HGVS en el MANE del gen
    excl = (V.tipo_variacion_ClinVar.isin(["copy number gain", "copy number loss"]) |
            (V.longitud_pb > MAX_LONGITUD_PB) | (V.n_genes_no_LOC > MAX_GENES_NO_LOC) | vecino)
    X = V[excl].copy()
    X["motivo_exclusion"] = np.select(
        [X.tipo_variacion_ClinVar.str.startswith("copy number"), X.longitud_pb > MAX_LONGITUD_PB,
         X.n_genes_no_LOC > MAX_GENES_NO_LOC],
        ["CNV", f"> {MAX_LONGITUD_PB} pb", f"> {MAX_GENES_NO_LOC} genes"],
        "Variante del gen vecino (sin HGVS en el transcrito MANE del gen consultado)")
    V = V[~excl].drop_duplicates("variation_id").copy()
    V["enfermedad"] = V.gen.map(ENFERMEDAD)
    V["clase"] = V.clasificacion_ClinVar.map(clase)
    V["estrellas"] = V.estado_revision.map(ESTRELLAS).fillna(0).astype(int)
    V["tipo_variante"] = V.apply(tipo_variante, axis=1)
    V["efecto_marco"] = V.apply(efecto_marco, axis=1)
    V["afecta_marco_lectura"] = V.efecto_marco.map(afecta_marco)
    V["transicion_transversion"] = V.apply(ts_tv, axis=1)
    V["sustitucion"] = np.where(V.transicion_transversion != "", V.REF.str.upper() + ">" + V.ALT.str.upper(), "")
    V["enlace_ClinVar"] = V.variation_id.map(lambda i: C.LINKS["clinvar"].format(i))

    O = O[O.variation_id.isin(V.variation_id)].copy()
    #fenotipos y signos por variante
    fen, hpo = {}, {}
    for (g, vid), s in O.groupby(["gen", "variation_id"]):
        gs, hs = set(), set()
        for f in s.fenotipo_SCV:
            for t in f.split(";"):
                k = grupo_fenotipo(t, g)
                if k == "HPO": hs.add(t)
                elif k: gs.add(k)
        fen[vid], hpo[vid] = sorted(gs), sorted(hs)
    V["consecuencias_fenotipicas_ClinVar"] = V.variation_id.map(lambda i: "; ".join(fen.get(i, [])))
    V["signos_clinicos_HPO"] = V.variation_id.map(lambda i: "; ".join(hpo.get(i, [])))
    # edad
    O["edad_min_anios"] = [_anios(a, u) for a, u in zip(O.edad_minimum, O.edad_unidad)]
    O["edad_max_anios"] = [_anios(a, u) for a, u in zip(O.edad_maximum, O.edad_unidad)]
    O["rango_edad"] = [rango_edad(a, b) for a, b in zip(O.edad_min_anios, O.edad_max_anios)]
    ed = O[O.rango_edad != ""].groupby("variation_id").rango_edad.apply(lambda s: "; ".join(f"{k} (n={v})" for k, v in s.value_counts().items()))
    V["edad_registrada_ClinVar"] = V.variation_id.map(ed).fillna("")
    # dos alelos
    for c in ["Homozygote", "SingleHeterozygote", "CompoundHeterozygote", "Hemizygote", "VariantAlleles"]:
        O[c + "_n"] = pd.to_numeric(O[c], errors="coerce")
    T = (O.descripcion_observacion + ". " + O.comentario_SCV).map(_texto_alelos)
    O[["t_comp", "t_homo", "t_hemi", "t_fase"]] = pd.DataFrame(T.tolist(), index=O.index)
    O["varon_afectado"] = (O.sexo.str.lower() == "male") & (O.afectado.str.lower() == "yes")
    zyg = ["Homozygote_n", "CompoundHeterozygote_n", "SingleHeterozygote_n", "Hemizygote_n"]
    A = O.groupby("variation_id").agg(
        homocigotos=("Homozygote_n", "sum"), het_compuestos=("CompoundHeterozygote_n", "sum"),
        het_simples=("SingleHeterozygote_n", "sum"), hemicigotos=("Hemizygote_n", "sum"),
        alelos=("VariantAlleles_n", "sum"), t_comp=("t_comp", "any"), t_homo=("t_homo", "any"),
        t_hemi=("t_hemi", "any"), fase_o_estudio_parental=("t_fase", "any"), varon_afectado=("varon_afectado", "any"))
    A["dato_cigosidad"] = O.groupby("variation_id")[zyg].apply(lambda d: d.notna().any().any())

    def estado(r, g):
        if r.homocigotos > 0 or r.het_compuestos > 0: return ESTADOS_ALELO[0]
        if r.hemicigotos > 0: return ESTADOS_ALELO[1]
        if r.t_comp or r.t_homo: return ESTADOS_ALELO[2]
        if r.t_hemi: return ESTADOS_ALELO[3]
        if g == "IDS" and r.varon_afectado: return ESTADOS_ALELO[4]
        if r.het_simples > 0: return ESTADOS_ALELO[5]
        if r.dato_cigosidad or r.alelos > 0: return ESTADOS_ALELO[6]
        return ESTADOS_ALELO[7]
    gmap = V.set_index("variation_id").gen
    A["evidencia_dos_alelos"] = [estado(r, gmap.get(i, "")) for i, r in A.iterrows()]
    V = V.merge(A[["homocigotos", "het_compuestos", "het_simples", "hemicigotos", "evidencia_dos_alelos",
                   "fase_o_estudio_parental"]], left_on="variation_id", right_index=True, how="left")
    V["evidencia_dos_alelos"] = V.evidencia_dos_alelos.fillna(ESTADOS_ALELO[7])
    V["fase_o_estudio_parental"] = V.fase_o_estudio_parental.map({True: "Sí"}).fillna("No")
    return V, O, X

# 3. Tabla por enzima: una columna por campo solicitado
def _n_pct(s, cond):
    n = int(cond.sum()); return n, round(100 * n / len(s), 1) if len(s) else np.nan


def por_enzima(V, O, genes):
    lit = pd.DataFrame(LITERATURA, columns=LIT_COLS)
    filas = []
    for g in genes + ["Total"]:
        d = V if g == "Total" else V[V.gen == g]
        o = O if g == "Total" else O[O.gen == g]
        f = {"gen": g, "enfermedad": f"{len(genes)} enzimas" if g == "Total" else ENFERMEDAD[g],
             "numero_total_variantes": len(d)}
        for t in TIPOS:
            f[f"{t} (n)"], f[f"{t} (%)"] = _n_pct(d, d.tipo_variante == t)
        for e in EFECTOS:
            f[f"{e} (n)"], f[f"{e} (%)"] = _n_pct(d, d.efecto_marco == e)
        f["afectan_marco_lectura_corrimiento (n)"] = int((d.efecto_marco == "Corrimiento de marco").sum())
        f["conservan_marco_lectura (n)"] = int(d.afecta_marco_lectura.eq("No (se conserva el marco)").sum())
        for c in CLASES:
            f[f"{c} (n)"], f[f"{c} (%)"] = _n_pct(d, d.clase == c)
        s = d[d.transicion_transversion != ""]
        ts, tv = int((s.transicion_transversion == "Transición").sum()), int((s.transicion_transversion == "Transversión").sum())
        f.update({"SNV_evaluables_TsTv": ts + tv, "transiciones (n)": ts, "transversiones (n)": tv,
                  "% transiciones": round(100 * ts / (ts + tv), 1) if ts + tv else np.nan,
                  "% transversiones": round(100 * tv / (ts + tv), 1) if ts + tv else np.nan,
                  "Ts/Tv": round(ts / tv, 2) if tv else np.nan})
        for c in ["P/LP", "B/LB"]:
            sc = s[s.clase == c]; n = len(sc)
            f[f"% transiciones {c}"] = round(100 * (sc.transicion_transversion == "Transición").mean(), 1) if n else np.nan
            f[f"% transversiones {c}"] = round(100 * (sc.transicion_transversion == "Transversión").mean(), 1) if n else np.nan
        plp = d[d.clase == "P/LP"]
        fen = plp.consecuencias_fenotipicas_ClinVar.str.split("; ").explode()
        fen = fen[fen.fillna("") != ""].value_counts()
        f["consecuencias_fenotipicas_ClinVar (P/LP)"] = "; ".join(
            f"{k}: {v} ({round(100 * v / len(plp), 1)} %)" for k, v in fen.items()) if g != "Total" else ""
        hp = plp.signos_clinicos_HPO.str.split("; ").explode()
        hp = hp[hp.fillna("") != ""].value_counts().head(8)
        f["caracteristicas_fenotipicas_HPO (P/LP, 8 más frecuentes)"] = "; ".join(f"{k} ({v})" for k, v in hp.items()) if g != "Total" else ""
        oe = o[o.rango_edad != ""]
        f["observaciones_con_edad_ClinVar"] = f"{len(oe)} de {len(o)} ({round(100 * len(oe) / len(o), 1) if len(o) else 0} %)"
        f["edad_registrada_ClinVar (rangos)"] = "; ".join(f"{k}: {v}" for k, v in oe.rango_edad.value_counts().items())
        L = lit[lit.gen == g]
        for col, src in [("edad_inicio_sintomas (literatura)", "edad_inicio_sintomas"),
                         ("edad_diagnostico (literatura)", "edad_diagnostico"),
                         ("clinica (literatura)", "clinica"), ("fuente_literatura", "fuente")]:
            f[col] = " | ".join(f"{a}: {b}" for a, b in zip(L.fenotipo, L[src])) if len(L) else ""
        n_plp = len(plp)
        k = int(plp.evidencia_dos_alelos.isin(GENOTIPO_COMPLETO).sum())
        f["P/LP con genotipo completo documentado (n)"] = k
        f["P/LP con genotipo completo documentado (%)"] = round(100 * k / n_plp, 1) if n_plp else np.nan
        f["P/LP sin información de cigosidad (%)"] = round(100 * (plp.evidencia_dos_alelos == ESTADOS_ALELO[7]).mean(), 1) if n_plp else np.nan
        filas.append(f)
    return pd.DataFrame(filas)


def tablas_largas(V, O, genes):
    plp = V[V.clase == "P/LP"]
    F = plp.assign(fenotipo=plp.consecuencias_fenotipicas_ClinVar.str.split("; ")).explode("fenotipo")
    F = F[F.fenotipo.fillna("") != ""].groupby(["gen", "fenotipo"]).size().rename("variantes_P/LP").reset_index()
    F["% de las P/LP del gen"] = (100 * F["variantes_P/LP"] / F.gen.map(plp.gen.value_counts())).round(1)
    H = plp.assign(signo=plp.signos_clinicos_HPO.str.split("; ")).explode("signo")
    H = H[H.signo.fillna("") != ""].groupby(["gen", "signo"]).size().rename("variantes_P/LP").reset_index()
    E = pd.crosstab(O[O.rango_edad != ""].gen, O[O.rango_edad != ""].rango_edad).reindex(genes).fillna(0).astype(int)
    E["observaciones_con_edad"] = E.sum(axis=1)
    E["observaciones_totales"] = O.groupby("gen").size().reindex(genes)
    orden = {g: i for i, g in enumerate(genes)}
    for T in (F, H):
        T.sort_values(["gen", "variantes_P/LP"], key=lambda s: s.map(orden) if s.name == "gen" else -s, inplace=True)
    return F, H.groupby("gen").head(15), E.reset_index()

# 4. Excel
COLUMNAS_VARIANTE = ["gen", "enfermedad", "VCV", "enlace_ClinVar", "nombre", "HGVS_c", "HGVS_p",
                     "tipo_variante", "longitud_pb", "efecto_marco", "afecta_marco_lectura", "consecuencia_ClinVar",
                     "clasificacion_ClinVar", "clase", "estado_revision", "estrellas", "REF", "ALT",
                     "transicion_transversion", "sustitucion", "consecuencias_fenotipicas_ClinVar",
                     "signos_clinicos_HPO", "edad_registrada_ClinVar", "n_SCV", "homocigotos", "het_compuestos",
                     "het_simples", "hemicigotos", "evidencia_dos_alelos", "fase_o_estudio_parental", "genes_registro"]

DICCIONARIO = {
    "numero_total_variantes": "Variantes ClinVar del gen tras excluir CNV, eventos > 10 kb, registros de > 2 genes no-LOC y variantes del gen vecino sin HGVS en el MANE del gen",
    "SNV / Deleción / Inserción / Duplicación / Indel": "Tipo de variante (VariationType de ClinVar; 'Microsatellite' se reasigna según longitud REF/ALT). 'Variación' de un nucleótido = SNV",
    "efecto_marco": "Efecto sobre el marco abierto de lectura según HGVS c./p. en el transcrito MANE Select DEL GEN CONSULTADO (MANE_NM); respaldo: consecuencia molecular de ClinVar en ese transcrito. Variantes sin HGVS en ese transcrito = Otra / no determinada",
    "afecta_marco_lectura": "Sí (corrimiento) / No pero trunca / No (se conserva el marco) / Posible (splicing) / No aplica (no codificante)",
    "P/LP, VUS, B/LB, Conflictiva": "Clasificación agregada de ClinVar. P/LP = Pathogenic, Likely pathogenic, Pathogenic/Likely pathogenic",
    "% transiciones / % transversiones": "Sobre SNV con REF/ALT en GRCh38. Transición = A↔G o C↔T; transversión = purina↔pirimidina. Ts/Tv = cociente",
    "consecuencias_fenotipicas_ClinVar": "Condiciones (MedGen) de los SCV agrupadas en fenotipos. Una variante puede tener varias; los % por gen suman > 100",
    "caracteristicas_fenotipicas_HPO": "Signos clínicos (términos HPO, en inglés) declarados por los remitentes en variantes P/LP",
    "edad_registrada_ClinVar": "Campo Age de la muestra en cada SCV (en general rango por década); no es necesariamente la edad de diagnóstico",
    "edad_inicio / edad_diagnostico / clinica (literatura)": "Registros y cohortes publicados (hoja Clinica_literatura con la fuente)",
    "evidencia_dos_alelos": "Dos alelos documentados (homocigoto o heterocigoto compuesto, en campo estructurado o texto libre); hemicigoto en IDS (declarado o inferido de varón afectado); solo un alelo; sin información. El texto libre se analiza con reglas: revisar una muestra",
    "fase_o_estudio_parental": "El texto del remitente menciona in trans, estudio de padres o segregación junto con el genotipo",
}


def _formatear(path):
    from openpyxl import load_workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    wb = load_workbook(path)
    for ws in wb.worksheets:
        ws.freeze_panes = "B2" if ws.title in ("Desagregado_por_enzima", "Variantes") else "A2"
        for c in ws[1]:
            c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="1F4E79")
            c.alignment = Alignment(wrap_text=True, vertical="top")
        for col in ws.columns:
            n = max(len(str(c.value)) if c.value is not None else 0 for c in list(col)[:200])
            ws.column_dimensions[col[0].column_letter].width = min(max(10, n * 0.9), 60)
        if ws.title in ("Desagregado_por_enzima", "Clinica_literatura"):
            for row in ws.iter_rows(min_row=2):
                for c in row: c.alignment = Alignment(wrap_text=True, vertical="top")
    wb.save(path)


def run(genes=None, salida="salida"):
    genes = [g.upper() for g in (genes or GENES_SELECCIONADOS)]
    salida = pathlib.Path(salida); salida.mkdir(parents=True, exist_ok=True)
    V, O = descargar(genes, salida)
    V, O, X = anotar(V, O)
    R = por_enzima(V, O, genes)
    F, H, E = tablas_largas(V, O, genes)
    hoy = dt.date.today().isoformat()
    leeme = pd.DataFrame([
        ("Contenido", "Desagregado de variantes ClinVar (todas las clases) por enzima"),
        ("Genes", ", ".join(genes)),
        ("ClinVar consultado", hoy),
        ("Consulta", "<GEN>[gene] en ClinVar; registros VCV completos por efetch (rettype=vcv)"),
        ("Exclusiones", f"CNV, variantes > {MAX_LONGITUD_PB} pb, registros que abarcan > {MAX_GENES_NO_LOC} genes no-LOC y "
                        "registros de dos genes sin HGVS en el transcrito MANE del gen consultado (variantes del gen vecino, "
                        "p. ej. CARD14 junto a SGSH). Detalle en la hoja Excluidas"),
        ("Transcrito", "Todos los HGVS y efectos se calculan en el MANE Select del gen consultado (diccionario MANE_NM)"),
        ("Variantes analizadas", len(V)), ("Variantes excluidas", len(X)),
        ("Hoja principal", "Desagregado_por_enzima: una fila por enzima y una columna por campo; fila Total = todas las enzimas consultadas"),
        ("Código", "mps_extractor/desagregado.py; ejecutar: python run_desagregado.py [GENES]"),
    ], columns=["campo", "valor"])
    dic = pd.DataFrame(list(DICCIONARIO.items()), columns=["columna", "descripcion"])
    out = salida / f"desagregado_MPS_{hoy}.xlsx"
    # Se arma en una carpeta temporal local y se copia al final: escribir directo en una carpeta
    # sincronizada (OneDrive) puede dar TimeoutError [Errno 60] mientras openpyxl reescribe el zip.
    tmpdir = tempfile.mkdtemp(prefix="desagregado_")
    tmp = pathlib.Path(tmpdir) / out.name
    with pd.ExcelWriter(tmp, engine="openpyxl") as w:
        leeme.to_excel(w, sheet_name="LEEME", index=False)
        R.to_excel(w, sheet_name="Desagregado_por_enzima", index=False)
        V[COLUMNAS_VARIANTE].to_excel(w, sheet_name="Variantes", index=False)
        F.to_excel(w, sheet_name="Fenotipos_PLP", index=False)
        H.to_excel(w, sheet_name="Signos_clinicos_PLP", index=False)
        E.to_excel(w, sheet_name="Edad_ClinVar", index=False)
        pd.DataFrame(LITERATURA, columns=LIT_COLS).to_excel(w, sheet_name="Clinica_literatura", index=False)
        X[["gen", "VCV", "nombre", "tipo_variacion_ClinVar", "longitud_pb", "genes_registro", "motivo_exclusion"]].to_excel(
            w, sheet_name="Excluidas", index=False)
        dic.to_excel(w, sheet_name="Diccionario", index=False)
        pd.DataFrame(K.QUERY_LOG).to_excel(w, sheet_name="Registro_consultas", index=False)
    _formatear(tmp)
    shutil.copyfile(tmp, out)
    shutil.rmtree(tmpdir, ignore_errors=True)
    return R, V, out
