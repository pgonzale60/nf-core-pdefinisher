"""Generate a small synthetic assembly and coordinate-sorted HiFi-like BAM."""

import itertools
import random
import subprocess
import tempfile
from pathlib import Path


def main():
    directory = Path(__file__).resolve().parent
    rng = random.Random(131)
    sequences = {
        name: "GCCTAA" * 20 + "".join(rng.choices("ACGT", k=32000)) + "TTAGGC" * 20
        for name in ("I", "II", "III")
    }
    sequences["scaffold_MT"] = "".join(rng.choices("ACGT", k=12000))
    with (directory / "synthetic.fasta").open("w") as fasta:
        for name, seq in sequences.items():
            fasta.write(f">{name}\n")
            for offset in range(0, len(seq), 80):
                fasta.write(seq[offset : offset + 80] + "\n")

    ids = itertools.count(1)
    with tempfile.TemporaryDirectory() as temp:
        sam = Path(temp) / "synthetic.sam"
        with sam.open("w") as stream:
            stream.write("@HD\tVN:1.6\tSO:coordinate\n")
            for name, seq in sequences.items():
                stream.write(f"@SQ\tSN:{name}\tLN:{len(seq)}\n")
            stream.write("@RG\tID:synthetic\tSM:synthetic\tPL:PACBIO\n")
            for name, seq in sequences.items():
                last = len(seq) - 6000
                for start in sorted({*range(0, last, 240), last}):
                    read = seq[start : start + 6000]
                    fields = (f"synthetic/{next(ids)}/ccs", "0", name, str(start + 1), "60", "6000M",
                              "*", "0", "0", read, "*", "RG:Z:synthetic", "NM:i:0")
                    stream.write("\t".join(fields) + "\n")
        bam = directory / "synthetic.bam"
        subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", bam, sam], check=True)
        subprocess.run(["samtools", "index", bam], check=True)


if __name__ == "__main__":
    main()
