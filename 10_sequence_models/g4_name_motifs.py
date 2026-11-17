#!/usr/bin/env python3
"""Figure 5 step 4: give each matched motif a name, and say which ones the catalogue cannot name. Part of the SCARLET analysis code (10_sequence_models). Paths are placeholders; see the repository README."""
import os
import re

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{ROOT}/outputs"
QMAX = 0.05
SYMBOL_SHARE = 0.60     # one symbol must hold this much of its family's vote to be used as the name
TIE = 0.80              # runner-up at this share of the winner means the cluster is genuinely two
MIN_SIG = 2             # two corroborating matches carry a name outright
MIN_SHARE = 0.5         # or one match, if it is at least half the cluster

# The three naming schemes TOMTOM's matched databases use, in the order they must be tried.
#   HOCOMOCO   SYMBOL_HUMAN.H11MO.0.A   SYMBOL_MOUSE.H11MO.0.A
#   JASPAR     SYMBOL_MA0139.1          NFIC+TLX1_MA0119.1   (dimers keep the +)
#   archetype  SYMBOL_FAMILY_N          ETV6_ETS_1, FOXC2_forkhead_2, TN5_3
_SCHEMES = (r"^(.+?)_(?:HUMAN|MOUSE)\.H11MO\..*$", r"^(.+?)_MA\d+\.\d+$", r"^(.+?)_[A-Za-z0-9]+_\d+$")

# Families. A 20 bp matrix cannot separate paralogues that share a recognition core, so these are
# grouped by what the MOTIF distinguishes, not by protein structure: SNAI1 and ZEB1 are zinc
# fingers but they read an E box, and ATF3 sits with AP-1 rather than with CREB because it reads
# the TRE. Anything absent from this table votes as its own symbol.
FAMILY = {
    "ETS": "ETS1 ETS2 ETV1 ETV2 ETV3 ETV4 ETV5 ETV6 ELK1 ELK3 ELK4 ELF1 ELF3 ELF5 EHF ERG FLI1 "
           "GABPA SPI1 SPIB SPDEF EWSR1-FLI1",
    "AP-1": "JUN JUNB JUND FOS FOSB FOSL1 FOSL2 BATF BATF3 JDP2 BACH1 BACH2 NFE2 ATF3",
    "CREB/ATF": "ATF1 ATF2 ATF4 ATF6 CREB1 CREM CREB3 DDIT3 HLF XBP1",
    "MAF": "MAF MAFA MAFB MAFF MAFK NRL",
    "CEBP": "CEBPA CEBPB CEBPD CEBPE CEBPG",
    "KLF/SP": "KLF1 KLF2 KLF3 KLF4 KLF5 KLF6 KLF9 KLF12 KLF15 KLF16 SP1 SP2 SP3 SP4 SP8 PATZ1 "
              "ZNF263",
    "EGR": "EGR1 EGR2 EGR3 EGR4",
    "NFI": "NFIA NFIB NFIC NFIX",
    "IRF": "IRF1 IRF2 IRF3 IRF4 IRF5 IRF6 IRF7 IRF8 IRF9",
    "RFX": "RFX1 RFX2 RFX3 RFX4 RFX5 RFX6",
    "SOX": "SOX2 SOX3 SOX4 SOX9 SOX10 SOX17 SOX21 SRY",
    "forkhead": "FOXA1 FOXA2 FOXA3 FOXB1 FOXC1 FOXC2 FOXD1 FOXD2 FOXD3 FOXF1 FOXG1 FOXJ2 FOXK1 "
                "FOXL1 FOXM1 FOXO1 FOXO3 FOXO4 FOXO6 FOXP1 FOXP2 FOXP3 FOXQ1",
    "TEAD": "TEAD1 TEAD2 TEAD3 TEAD4",
    "RUNX": "RUNX1 RUNX2 RUNX3 PEBB CBFB",
    "GATA": "GATA1 GATA2 GATA3 GATA4 GATA5 GATA6",
    "NFY": "NFYA NFYB NFYC",
    "STAT": "STAT1 STAT2 STAT3 STAT4 STAT6 STA5A STA5B STAT5A STAT5B",
    "NF-kB": "NFKB1 NFKB2 RELA RELB REL TF65",
    "MEF2": "MEF2A MEF2B MEF2C MEF2D",
    "AP-2": "AP2A AP2B AP2C AP2D TFAP2A TFAP2B TFAP2C TCFAP2A",
    "ZBTB": "ZBT17 ZBT18 ZBT7A ZBT7B ZBTB33 KAISO THAP1 THA11",
    "E-box": "MITF TFEB TFE3 USF1 USF2 MXI1 MLX MAX MYC MYCN ASCL1 ASCL2 PTF1A MESP1 ARNT TWST1 "
             "SNAI1 SNAI2 ZEB1 ZEB2 HEY1 HES1",
    "nuclear receptor": "ANDR AR ESR1 ESR2 PRGR PGR PPARG PPARA NR2F1 NR2F2 NR2F6 RARA RXRA THRB "
                        "ESRRA NR4A1 GCR NR1H2",
    "POU": "POU5F1 POU2F1 POU2F2 POU2F3 POU3F1 POU6F1",
    "homeodomain": "ARX HOXD9 HOXA9 HOXB13 NKX21 NKX25 NKX31 DPRX PITX1 PITX2 PRRX1 LHX3 LHX2 "
                   "DLX1 DLX2 MSX1 OTX1 OTX2 CRX",
    "CTCF": "CTCF CTCFL",
    "GRHL": "GRHL1 GRHL2 GRHL3 CP2 TFCP2",
    "p53": "P53 P63 P73 TP53 TP63 TP73",
    "ZIC": "ZIC1 ZIC2 ZIC3 ZIC4",
    "ZNF76/143": "ZNF76 ZN143 ZNF143",
    "Tn5/DNase": "TN5 DNASE",
}
_SYM2FAM = {s: fam for fam, ss in FAMILY.items() for s in ss.split()}


def symbol(match):
    """The TF symbol, normalised across the three database naming schemes.

    Case is normalised (Atf1 and ATF1 are one factor), the `.mouse` suffix is dropped, and a
    heterodimer name keeps both halves so it can vote for each. TN5_3 and DNASE_5 are the bias
    model leaking into the patterns and are normalised to TN5 and DNASE so they group.
    """
    if not isinstance(match, str) or not match:
        return None
    s = match
    for pat in _SCHEMES:
        m = re.match(pat, s)
        if m:
            s = m.group(1)
            break
    s = re.sub(r"\.mouse$", "", s, flags=re.I).upper().strip("_")
    s = re.sub(r"^(TN5|DNASE)_?\d*$", r"\1", s)
    return s or None


def family(sym):
    """the family, resolving a heterodimer to its family when both halves agree.

    JASPAR carries dimers as FOS+JUN, BATF+JUN, STAT1+STAT2, NFIC+TLX1. Left whole they vote as
    their own family and split the count of the family they belong to, which is how the AP-1
    cluster lost four of its votes. A dimer whose halves map to one family votes for it; a dimer
    that spans two families keeps its own name, which is the honest answer for NFIC+TLX1.
    """
    if sym in _SYM2FAM:
        return _SYM2FAM[sym]
    if "+" in sym:
        fams = {_SYM2FAM.get(h, h) for h in sym.split("+")}
        if len(fams) == 1:
            return fams.pop()
    return sym


def main():
    p = pd.read_csv(f"{OUT}/g2_pattern_to_motif.csv")
    t = pd.read_csv(f"{OUT}/g3_tomtom.csv")[["key", "match0", "qval0", "match1", "qval1"]]
    m = p.merge(t, on="key", how="left")
    if m.motif.isna().any():
        raise SystemExit("a pattern has no motif assignment")

    m["tf"] = m.match0.map(symbol)
    m["significant"] = m.qval0.notna() & (m.qval0 <= QMAX)
    m.loc[~m.significant, "tf"] = None
    m["family"] = m.tf.map(lambda s: family(s) if s else None)

    names, rows = {}, []
    for mo, g in m.groupby("motif"):
        sig = g[g.significant]
        # One significant match inside a nine-pattern cluster is one pattern's match standing for
        # eight that failed. Before this rule the widest such cluster was named EWSR1-FLI1, the
        # Ewing sarcoma fusion, on a single match in nine patterns across nine breast cell types.
        # A flat "two matches" rule was too blunt at the other end: it left a two-pattern cluster
        # whose single match was GRHL2 at q 9.4e-05 unnamed. One match names a cluster when it is
        # at least half of it.
        if len(g) > 1 and len(sig) < MIN_SIG and len(sig) / len(g) < MIN_SHARE:
            sig = sig.iloc[:0]
        if not len(sig):
            names[mo] = "unmatched"
            rows.append(dict(motif=mo, motif_name="unmatched", n_patterns=len(g),
                             n_cell_types=g.cell_type.nunique(),
                             n_seqlets=int(g.n_seqlets.sum()), n_significant=0,
                             frac_significant=0.0, family=None, family_vote_share=None,
                             top_symbol=None, symbol_share=None, best_qval=None))
            continue
        fv = (sig.groupby("family").agg(n=("key", "size"), s=("n_seqlets", "sum"))
                 .sort_values(["n", "s"], ascending=False))
        fam, fshare = fv.index[0], fv.n.iloc[0] / len(sig)
        # A de novo 20 bp matrix cannot always separate two families that share a core: SOX reads
        # AACAAT and forkhead reads TGTTT, and one cluster here splits 10 against 10 between them.
        # Breaking that tie by seqlet mass would put a single arbitrary family name on the panel,
        # so a near-tie is labelled as the ambiguity it is.
        if len(fv) > 1 and fv.n.iloc[1] >= TIE * fv.n.iloc[0]:
            names[mo] = nm = f"{fam} or {fv.index[1]}"
            rows.append(dict(motif=mo, motif_name=nm, n_patterns=len(g),
                             n_cell_types=g.cell_type.nunique(),
                             n_seqlets=int(g.n_seqlets.sum()), n_significant=int(len(sig)),
                             frac_significant=round(len(sig) / len(g), 3), family=fam,
                             family_vote_share=round(fshare, 3), top_symbol=None,
                             symbol_share=None, best_qval=float(sig.qval0.min())))
            continue
        inside = sig[sig.family == fam]
        sv = (inside.groupby("tf").agg(n=("key", "size"), s=("n_seqlets", "sum"))
                    .sort_values(["n", "s"], ascending=False))
        top, sshare = sv.index[0], sv.n.iloc[0] / len(inside)
        nm = top if sshare >= SYMBOL_SHARE else f"{fam} family"
        names[mo] = nm
        rows.append(dict(motif=mo, motif_name=nm, n_patterns=len(g),
                         n_cell_types=g.cell_type.nunique(), n_seqlets=int(g.n_seqlets.sum()),
                         n_significant=int(len(sig)),
                         frac_significant=round(len(sig) / len(g), 3), family=fam,
                         family_vote_share=round(fshare, 3), top_symbol=top,
                         symbol_share=round(sshare, 3),
                         best_qval=float(sig.qval0.min())))
    s = pd.DataFrame(rows).sort_values(["n_cell_types", "n_seqlets"], ascending=False)
    m["motif_name"] = m.motif.map(names)

    m.to_csv(f"{OUT}/g4_motif_named.csv", index=False)
    s.to_csv(f"{OUT}/g4_motifs_named.csv", index=False)

    un = s[s.motif_name == "unmatched"]
    print(f"{len(m)} patterns in {len(s)} motifs")
    print(f"  patterns with qval0 <= {QMAX}: {int(m.significant.sum())} of {len(m)}"
          f" ({100 * m.significant.mean():.0f}%)")
    print(f"  motifs the catalogue cannot name: {len(un)} of {len(s)},"
          f" {int(un.n_patterns.sum())} patterns, {int(un.n_seqlets.sum()):,} seqlets")
    if len(un):
        print(un[["motif", "n_patterns", "n_cell_types", "n_seqlets"]].to_string(index=False))
    ok = s[s.motif_name != "unmatched"]
    print(f"  named at family level: {int(ok.motif_name.str.endswith(' family').sum())},"
          f" at symbol level: {int((~ok.motif_name.str.endswith(' family')).sum())}")
    amb = ok[ok.motif_name.str.contains(" or ")]
    print(f"  clusters two families share and neither wins: {len(amb)}"
          + (" -> " + ", ".join(amb.motif_name) if len(amb) else ""))
    thin = ok[(ok.family_vote_share < 0.5) & (~ok.motif_name.str.contains(" or "))]
    print(f"  motifs whose family itself wins on a minority vote: {len(thin)}")
    if len(thin):
        print(thin[["motif", "motif_name", "n_cell_types", "family_vote_share"]].to_string(index=False))
    print(f"wrote g4_motif_named.csv and g4_motifs_named.csv")


if __name__ == "__main__":
    main()
