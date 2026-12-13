"""Settings that differ between mitochondrial and plastid genomes."""
from __future__ import annotations

MITO_CORE = ["atp1", "atp4", "atp6", "atp8", "atp9", "ccmB", "ccmC", "ccmFc", "ccmFn", "cob",
             "cox1", "cox2", "cox3", "matR", "mttB", "nad1", "nad2", "nad3", "nad4", "nad4L",
             "nad5", "nad6", "nad7", "nad9"]

MITO_ORDER = ["atp1", "atp4", "atp6", "atp8", "atp9", "cob", "cox1", "cox2", "cox3",
              "nad1", "nad2", "nad3", "nad4", "nad4L", "nad5", "nad6", "nad7", "nad9",
              "ccmB", "ccmC", "ccmFc", "ccmFn", "matR", "mttB", "sdh3", "sdh4",
              "rpl2", "rpl5", "rpl6", "rpl10", "rpl16", "rps1", "rps2", "rps3", "rps4", "rps7", "rps8",
              "rps10", "rps11", "rps12", "rps13", "rps14", "rps19", "rtl"]

# working in at least 98% of 13,780 autotrophic plastomes of the verified plastid atlas
PLASTID_CORE = ["atpA", "atpB", "atpE", "atpF", "atpH", "atpI", "ccsA", "cemA", "clpP", "matK",
                "petA", "petB", "petD", "petG", "petL", "petN", "psaA", "psaB", "psaC", "psaI", "psaJ",
                "psbA", "psbB", "psbC", "psbD", "psbE", "psbF", "psbH", "psbI", "psbJ", "psbK", "psbL",
                "psbM", "psbN", "psbT", "psbZ", "rbcL", "rpl14", "rpl16", "rpl2", "rpl20", "rpl33", "rpl36",
                "rpoA", "rpoB", "rpoC1", "rpoC2", "rps11", "rps12", "rps14", "rps15", "rps18", "rps19",
                "rps2", "rps3", "rps4", "rps7", "rps8", "ycf3", "ycf4"]

PLASTID_ORDER = ["psaA", "psaB", "psaC", "psaI", "psaJ", "psaM",
                 "psbA", "psbB", "psbC", "psbD", "psbE", "psbF", "psbH", "psbI", "psbJ", "psbK", "psbL",
                 "psbM", "psbN", "psbT", "psbZ", "petA", "petB", "petD", "petG", "petL", "petN",
                 "atpA", "atpB", "atpE", "atpF", "atpH", "atpI", "rbcL",
                 "ndhA", "ndhB", "ndhC", "ndhD", "ndhE", "ndhF", "ndhG", "ndhH", "ndhI", "ndhJ", "ndhK",
                 "chlB", "chlL", "chlN", "rpoA", "rpoB", "rpoC1", "rpoC2",
                 "rpl2", "rpl14", "rpl16", "rpl20", "rpl21", "rpl22", "rpl23", "rpl32", "rpl33", "rpl36",
                 "rps2", "rps3", "rps4", "rps7", "rps8", "rps11", "rps12", "rps14", "rps15", "rps16",
                 "rps18", "rps19", "infA", "matK", "clpP", "accD", "ccsA", "cemA",
                 "ycf1", "ycf2", "ycf3", "ycf4", "ycf12"]

PROFILES = {
    "mitochondrion": {
        "adjective": "mitochondrial",
        "refs": "reference_proteins.faa",
        "aliases": "gene_aliases.tsv",
        "product_map": None,
        "expectations": "expectations.tsv",
        "core": MITO_CORE,
        "order": MITO_ORDER,
        "fs_tolerated": ["nad5", "rps10"],  # learned on the mitochondrial atlas
        "gene_min_cov": "",
        "min_core": 14, "min_core_small": 18, "small_genome_bp": 300000,
        "verify_absent_genes": MITO_CORE,  # rechecking every absence is slow in large mitogenomes
        "ref_text": "1,069 mitochondrial reference proteins and 425 plastid decoys",
        "atlas_text": "the verified atlas of 1,699 land-plant mitogenomes",
    },
    "plastid": {
        "adjective": "plastid",
        "refs": "plastid_reference_proteins.faa",
        "aliases": "plastid_gene_aliases.tsv",
        "product_map": "plastid_product_map.tsv",
        "expectations": "plastid_expectations.tsv",
        "core": PLASTID_CORE,
        "order": PLASTID_ORDER,
        "fs_tolerated": [],  # no plastid gene shows a frameshift in half of its annotated copies
        "gene_min_cov": "rps12:0.55",  # trans-spliced: exon 1 is often aligned separately
        "min_core": 42, "min_core_small": 42, "small_genome_bp": 0,
        "verify_absent_genes": None,  # plastomes are small: recheck every absence
        "ref_text": "850 plastid reference proteins",
        "atlas_text": "the verified atlas of 14,048 land-plant plastomes",
    },
}
