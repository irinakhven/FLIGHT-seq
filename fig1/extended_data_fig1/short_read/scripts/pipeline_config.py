"""Read config.sh (the one place where paths are set) and the library list, for the Python scripts."""
import os
import subprocess

PKG = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _load():
    out = subprocess.run(["bash", "-c", f'set -a; source "{PKG}/config.sh"; env -0'], capture_output=True, text=True, check=True).stdout
    return dict(kv.split("=", 1) for kv in out.split("\0") if "=" in kv)


CFG = _load()

# library, method, kind (3p: barcode in R1, cDNA in R2; flash: one FASTQ pair per well), barcode chemistry
LIBRARIES = [
    ("flight_174a", "flight", "3p", "bd"),
    ("flight_174b", "flight", "3p", "bd"),
    ("flight_174c", "flight", "3p", "bd"),
    ("tenx_v4_w20", "tenx_v4", "3p", "10x_v4"),
    ("tenx_v3_w18", "tenx_v3", "3p", "10x_v3"),
    ("flash_w18", "flash", "flash", None),
]
# methods in the order and colours of Suppl. Fig. 1C
METHODS = [
    dict(id="flight", label="FLIGHT-seq", sample="W20", colour="#d5511e", libs=["flight_174a", "flight_174b", "flight_174c"]),
    dict(id="tenx_v4", label="10x v4", sample="W20", colour="#32a36f", libs=["tenx_v4_w20"]),
    dict(id="tenx_v3", label="10x v3.1", sample="W18", colour="#cd5fac", libs=["tenx_v3_w18"]),
    dict(id="flash", label="FLASH-seq", sample="W18", colour="#326fb9", libs=["flash_w18"]),
]

# what each library is (for tables and the report)
LIBINFO = {
    "flight_174a": dict(name="FLIGHT-seq 174a", organoids="week 20 (2026)", sequencer="Element AVITI", layout="51 + 90", run="Pool256", note="earlier FLIGHT-seq protocol: PCR primers present during reverse transcription"),
    "flight_174b": dict(name="FLIGHT-seq 174b", organoids="week 20 (2026)", sequencer="Element AVITI", layout="51 + 90", run="Pool256", note="earlier FLIGHT-seq protocol: PCR primers present during reverse transcription"),
    "flight_174c": dict(name="FLIGHT-seq 174c", organoids="week 20 (2026)", sequencer="Element AVITI", layout="51 + 90", run="Pool256", note="earlier FLIGHT-seq protocol: PCR primers present during reverse transcription"),
    "tenx_v4_w20": dict(name="10x v4, sample 1450", organoids="week 20 (2026)", sequencer="Element AVITI", layout="28 + 90", run="Pool275", note="contains Lexogen SIRV Set 4 spike-ins"),
    "tenx_v3_w18": dict(name="10x v3.1, one lane of cells", organoids="week 18 (Hahaut et al. 2022)", sequencer="Illumina NextSeq and NovaSeq", layout="28 + 91", run="211105_NB551561_0068, BSSE_QGF_187185"),
    "flash_w18": dict(name="FLASH-seq-UMI, four 384-well plates", organoids="week 18 (Hahaut et al. 2022)", sequencer="Illumina NextSeq", layout="100 + 50", run="211022, 211029, 211112 (NB551561)"),
}
