"""The pairing step where every candidate allele is in one chunk.

Candidate alleles are chunked by weight within a sub type, and the chunks of
different sub types are joined place by place. One chunk can therefore hold
alleles of different weights. A sample reaches the pairing step with a single
chunk of several alleles when one allele present once outranks others whose
variants are all homozygous.

The alleles and the variant pool are those of HG03577 (GRCh38): RHD exons 4 to
7 replaced by those of RHCE on one chromosome, beside variants of RHD called
homozygous. HG01107, HG02971 and HG03198 reach the step in the same state.
"""

import unittest

from rbceq2.core_logic.alleles import Allele, BloodGroup, Pair
from rbceq2.core_logic.constants import AlleleState
from rbceq2.core_logic.data_procesing import (
    MultipleVariantDispatcher,
    SomeHomMultiVariantStrategy,
)
from rbceq2.core_logic.utils import Zygosity, chunk_geno_list_by_rank

REPLACED, GIVEN = "1:25300945_DEL_5784", "1:25385710_INS_6431"


def allele(name, sub_type, variants, weight=1000):
    return Allele(
        genotype=name,
        phenotype=".",
        genotype_alt=".",
        phenotype_alt=".",
        defining_variants=frozenset(variants),
        null=False,
        weight_geno=weight,
        reference=False,
        sub_type=sub_type,
    )


RHD_01N_07 = allele("RHD*01N.07", "RHD*01", [GIVEN, REPLACED, "1:25317062_T_C"], 46)
RHD_03_04 = allele(
    "RHD*03.04", "RHD*03",
    ["1:25284610_G_T", "1:25290715_C_T", "1:25290760_A_C", "1:25317062_T_C"],
)
RHD_03_08 = allele(
    "RHD*03.08", "RHD*03", ["1:25290715_C_T", "1:25290760_A_C", "1:25317062_T_C"]
)
RHD_38 = allele("RHD*38", "RHD*38", ["1:25290760_A_C", "1:25317062_T_C"])
HG03577 = [RHD_01N_07, RHD_03_04, RHD_03_08, RHD_38]
HG03577_POOL = {
    "1:25317062_T_C": Zygosity.HOM,
    GIVEN: Zygosity.HET,
    REPLACED: Zygosity.HET,
    "1:25290760_A_C": Zygosity.HOM,
    "1:25284610_G_T": Zygosity.HOM,
    "1:25290715_C_T": Zygosity.HOM,
}
REFERENCE = {"RHD": allele("RHD*01", "RHD*01", ["1:25317062_ref"])}


def blood_group():
    return BloodGroup(
        type="RHD",
        alleles={AlleleState.FILT: list(HG03577)},
        sample="HG03577",
        variant_pool=dict(HG03577_POOL),
    )


class TestOneChunkOfSeveralAlleles(unittest.TestCase):
    def test_hg03577_its_candidates_are_one_chunk_of_two_weights(self):
        (chunk,) = chunk_geno_list_by_rank(HG03577)
        self.assertEqual(
            [(a.genotype, a.weight_geno) for a in chunk],
            [("RHD*01N.07", 46), ("RHD*03.04", 1000), ("RHD*03.08", 1000),
             ("RHD*38", 1000)],
        )

    def test_hg03577_the_one_chunk_is_combined(self):
        pairs = SomeHomMultiVariantStrategy(
            ranked_chunks=chunk_geno_list_by_rank(HG03577)
        ).process(blood_group(), REFERENCE)
        self.assertIn(Pair(RHD_01N_07, RHD_03_04), pairs)
        self.assertEqual(len(pairs), 6)  # every two of the four can exist together

    def test_hg03577_the_pairing_step_gives_pairs(self):
        pairs = MultipleVariantDispatcher().process(blood_group(), REFERENCE)
        self.assertIn(Pair(RHD_01N_07, RHD_03_04), pairs)

    def test_with_two_chunks_the_first_two_are_combined_as_before(self):
        # Made up: the allele present once and the homozygous ones in one sub type,
        # so that they fall in two chunks.
        first = allele("RHD*01N.07", "RHD", [GIVEN, REPLACED, "1:25317062_T_C"], 46)
        others = [
            allele(a.genotype, "RHD", a.defining_variants) for a in HG03577[1:]
        ]
        chunks = chunk_geno_list_by_rank([first, *others])
        self.assertEqual([len(chunk) for chunk in chunks], [1, 3])
        pairs = SomeHomMultiVariantStrategy(ranked_chunks=chunks).process(
            blood_group(), REFERENCE
        )
        self.assertEqual(len(pairs), 6)
        self.assertIn(Pair(first, others[0]), pairs)


if __name__ == "__main__":
    unittest.main()
