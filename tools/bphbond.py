"""
  Version 2.00 2026-11-27

  Creates base pair hydrogen bond restraintsbased on the output of DSSR.

  Written by Robbie Joosten, Ida de Vries and Tim Kwakman
  E-mail:    r.joosten@nki.nl

  If you publish results (directly or indirectly) obtained by using
  bphbond: Please, refer to this reference:
  - De Vries I, Kwakman T, Lu X-J, Hekkelman ML, Deshpande M, Velankar S, 
    Perrakis A, Joosten RP. New restraints and validation approaches for 
    nucleic acid structures in PDB-REDO. Acta Cryst. 2021; D77:1127-1141. 

  Change log
  Version 2.00
  - Big Pickle rewrite to improve performance.
  - Bug fixes in residue type and base pair type detction.
  - Alternate-atom filtering moved from pdb_redo.csh.
  Version 1.00
  - Production version.
  Version 0.00:
  - A first attempt
"""

"""Generate base-pair hydrogen-bond distance restraints from DSSR output."""

import json
import os
import re
import subprocess
import sys
import tempfile

import gemmi


DNA = frozenset("""
DA DC DG DT DU
""".split())

DNAnc = frozenset("""
08Q 0AD 0DC 0DG 0DT 1AP 1CC 1W5 1WA 2AR 2AT 2BD 2BT 2BU 2DA 2EG
2GT 2NT 2OT 2PR 2ST 3DR 47C 4PC 4PD 4PE 5CM 5FC 5HC 5HU 5IU 5NC
5PC 5PY 5SE 64T 6HA 6HC 6HG 6HT 6MA 6OG 7DA 7GU 85Y 8FG 8MG 8OG
A5L ABR ABS AF2 AFG ASU B7C BGM BOE BRU C34 C6G C7R C7S CAR CB2 CBR
CDW CFZ CTG D3 D33 DA DC DDG DDN DFT DG DI DN DNR DOC DRZ DT DU DUZ
DXD DZM E E1X EDA EDC EIT FDG FMG G35 G36 GF2 GMU GN7 GNE GSR GSS
HEU HOL IGU IMC LCG LGP M1G MA7 MBZ MG1 MRG MTR NCU NCX NDU NMS NMT
NTT P P2T P2U PDU PGN PPW PRN R S2M S6G SOS T2T T49 T4S T5O T5S TA3
TAF TC1 TDY TFE TLC TLN TTM U2N UFT UMS US3 USM X X4A XAE XAL XCL XCR
XCS XCY XGA XGL XGR XTL XTR XTY XUA XUG Y YRR Z ZDU
""".split())

RNA = frozenset("""
A C G T U
""".split())

RNAnc = frozenset("""
0A 0C 0G 0U 0U1 125 126 127 12A 1MA 1MG 23G 2AU 2MA 2MG 2MU 2OM
4AC 4OC 4SU 5BU 5CF 5IC 5MC 5MU 6IA 6NW 6OP 70U 7MG A A23 A2L A2M
A44 A5M A5O A6A A6C A6G A6U AET AP7 AVC BMP C C2L C43 CCC CH F2T FHU
G G25 G2L G48 G7M GAO H2U I IC IG IU KAG LCC M2G M5M MA6 MGV MIA
MNU N N5M N6G NF2 O2G OMC OMG OMU ONE P5P PGP PQ1 PSU PYO QUO RSQ S4C
SMT SSU SUR T T6A U U2L U36 U8U UAR UOB UR3 YG YYG
""".split())

_NUMBER = re.compile(r"-?\d+")

# Ordered as in the original script: an h-bond description is assigned to
# the first pair of atom names that both occur in it.
_HBONDS = (("O6", "N4"), ("N1", "N3"), ("O2", "N2"),
           ("O4", "N6"), ("O2", "N1"), ("O6", "N3"))

# The tables below are written in one canonical direction, but the h-bond
# description lists the atoms in the order they occur in the pair.
_PARAM_KEY = {
    "N4-O6": "O6-N4", "N3-N1": "N1-N3", "N2-O2": "O2-N2", "N6-O4": "O4-N6",
    "N1-O2": "O2-N1", "N3-O6": "O6-N3",
}

# mean, standard deviation; keyed by bond, base pair and nucleotide types.
# "mixed" covers DNA/RNA hybrids and every "other" nucleotide type.
_PARAMS = {
    "O6-N4": {"cg": {"DD": (2.901, 0.095), "RR": (2.916, 0.088),
                     "mixed": (2.889, 0.051)}},
    "N1-N3": {"at": {"DD": (2.825, 0.053), "mixed": (2.800, 0.029)},
              "au": {"RR": (2.829, 0.051), "mixed": (2.799, 0.025)},
              "cg": {"DD": (2.907, 0.055), "RR": (2.901, 0.049),
                     "mixed": (2.875, 0.053)}},
    "O2-N2": {"cg": {"DD": (2.830, 0.078), "RR": (2.819, 0.070),
                     "mixed": (2.779, 0.098)}},
    "O4-N6": {"at": {"DD": (2.999, 0.099), "mixed": (2.939, 0.058)},
              "au": {"RR": (2.974, 0.094), "mixed": (2.963, 0.039)}},
}


def run_dssr(pdb_file, dssr):
    """Return the parsed DSSR JSON for *pdb_file*.

    --pair-only skips the helical/stem/stacking analysis that is not used
    here.  --more is needed for the hbonds_desc field.  DSSR also writes
    auxiliary PDB files next to its output, so keep everything in a
    temporary directory that is removed on exit.
    """
    with tempfile.TemporaryDirectory(prefix="bphbond_") as output_dir:
        out_file = os.path.join(output_dir, "dssr.json")
        command = [dssr, "-i=" + pdb_file, "-o=" + out_file,
                   "--json", "--more", "--pair-only"]
        subprocess.run(command, cwd=output_dir,
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                       check=False)
        with open(out_file) as file:
            return json.load(file)


def _alternate_atoms(cif_file):
    """Return (chain, seqnum, atom) keys for atoms with an alternate id."""
    block = gemmi.cif.read_file(cif_file).sole_block()
    table = block.find("_atom_site.",
                       ["label_alt_id", "auth_seq_id", "auth_asym_id",
                        "auth_atom_id"])
    return frozenset(
        (gemmi.cif.as_string(row[2]), gemmi.cif.as_string(row[1]),
         gemmi.cif.as_string(row[3]))
        for row in table if row[0] not in (".", "?")
    )


def _nucleotide_type(residue):
    if residue in DNA:
        return "DNA"
    if residue in RNA:
        return "RNA"
    if residue in DNAnc:
        return "DNA"
    if residue in RNAnc:
        return "RNA"
    return "other"


def _parse_nt(nt):
    dot = nt.index(".")
    chain = nt[:dot]
    after_dot = nt[dot + 1:]
    seqnum = _NUMBER.findall(after_dot)[-1]
    match = _NUMBER.search(after_dot)
    residue = after_dot[:match.start()]
    return chain, seqnum, residue, _insertion(nt)


def _insertion(nt):
    pos = nt.find("^")
    return nt[pos + 1:pos + 2] if pos != -1 else "."


def _bond_type(description):
    for first, second in _HBONDS:
        if first in description and second in description:
            direction = first if description[:2] == first else second
            return direction + "-" + (second if direction == first else first)
    return "other"


def _pair_kind(bond, bases):
    if bond == "O6-N4" or bond == "O2-N2":
        return "cg" if "c" in bases and "g" in bases else None
    if bond == "N1-N3":
        for bases_present in ("at", "au", "cg"):
            if all(base in bases for base in bases_present):
                return bases_present
        return None
    if bond == "O4-N6":
        if "a" in bases and "t" in bases:
            return "at"
        if "a" in bases and "u" in bases:
            return "au"
    return None


def dssr_data(data, alternates=frozenset()):
    """Return the list of restraint lines for parsed DSSR *data*.

    Restraints involving an atom with an alternate location are dropped:
    DSSR only reports one conformer, so the restraint would be ambiguous.
    """
    lines = []
    bond_mean = bond_std = None
    have_params = False

    try:
        for pair in data.get("pairs", ()):
            if pair.get("name") != "WC":
                continue

            nt1, nt2 = pair["nt1"], pair["nt2"]
            chain1, seqnum1, res1, ins1 = _parse_nt(nt1)
            chain2, seqnum2, res2, ins2 = _parse_nt(nt2)
            typ1 = _nucleotide_type(res1)
            typ2 = _nucleotide_type(res2)
            if typ1 == typ2 == "DNA":
                typ = "DD"
            elif typ1 == typ2 == "RNA":
                typ = "RR"
            else:
                typ = "mixed"
            bases = pair["bp"].lower()

            for description in pair["hbonds_desc"].split(","):
                bond = _bond_type(description)
                key = _PARAM_KEY.get(bond, bond)
                if key not in _PARAMS:
                    continue

                params = _PARAMS[key].get(_pair_kind(key, bases), {})
                new_params = params.get(typ)
                if new_params is not None:
                    bond_mean, bond_std = new_params
                    have_params = True
                # An unmatched h-bond keeps the parameters from the previous
                # one, as in the original script.
                if not have_params:
                    continue
                if ((chain1, seqnum1, bond[:2]) in alternates or
                        (chain2, seqnum2, bond[3:5]) in alternates):
                    continue

                lines.append(
                    "exte dist first chain " + chain1 + " resi " + seqnum1 +
                    " ins " + ins1 + " atom " + bond[:2] +
                    " second chain " + chain2 + " resi " + seqnum2 +
                    " ins " + ins2 + " atom " + bond[3:5] +
                    " value " + str(bond_mean) + " sigma " + str(bond_std) +
                    " type 1"
                )
    except Exception:
        # The original script stopped processing on malformed pairs.
        pass

    return lines


def main(argv):
    if len(argv) != 3:
        print("usage: bphbond.py <model.cif> <x3dna-dssr>", file=sys.stderr)
        return 1

    pdb_file = os.path.abspath(argv[1])
    dssr = os.path.abspath(argv[2])
    data = run_dssr(pdb_file, dssr)
    lines = dssr_data(data, _alternate_atoms(pdb_file))
    if lines:
        sys.stdout.write("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
