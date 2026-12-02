/**
 * @file genome_fragment.cpp
 * @author Alberto Casagrande (alberto.casagrande@uniud.it)
 * @brief Testing genome fragments
 * @version 1.2
 * @date 2026-12-02
 *
 * @copyright Copyright (c) 2023-2026
 *
 * MIT License
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE genome_fragment

#include <string>
#include <vector>
#include <list>
#include <memory>
#include <random>
#include <sstream>
#include <cstdint>

#include <boost/test/unit_test.hpp>

#include "genome_fragment.hpp"
#include "utils.hpp"

using MutationMap = CLONES::map<CLONES::Mutations::GenomicPosition,
                                std::shared_ptr<CLONES::Mutations::SID>>;

//                                    positions: 12345678901234567890
static const std::string reference_sequence("AACCGGTTACGTTGCAATGC");

/**
 * @brief Add an SID to a position-mutation map
 *
 * @param mutations is the position-mutation map
 * @param position is the SID position in chromosome 1
 * @param ref is the SID reference sequence
 * @param alt is the SID altered sequence
 */
void add_SID(MutationMap& mutations, const CLONES::Mutations::ChrPosition position,
             const std::string& ref, const std::string& alt)
{
    using namespace CLONES::Mutations;

    auto sid = std::make_shared<SID>(1, position, ref, alt, Mutation::PASSENGER);

    mutations.emplace(GenomicPosition(1, position), sid);
}

/**
 * @brief Build a genome fragment of chromosome 1 of `reference_sequence`
 *
 * @param germline is the position-mutation map for germline mutations
 * @param somatic is the position-mutation map for somatic mutations
 * @param begin is the aimed position of the first reference base
 * @param size is the aimed fragment size
 * @return the genome fragment
 */
CLONES::Mutations::GenomeFragment
build_fragment(const MutationMap& germline, const MutationMap& somatic,
               const CLONES::Mutations::ChrPosition begin, const size_t size)
{
    using namespace CLONES::Mutations;

    return GenomeFragment(reference_sequence, germline, somatic,
                          GenomicPosition(1, begin), size);
}

/**
 * @brief Build a genome fragment of chromosome 1 of `reference_sequence` with somatic SIDs
 *
 * @param somatic is the position-mutation map for somatic mutations
 * @param begin is the aimed position of the first reference base
 * @param size is the aimed fragment size
 * @return the genome fragment
 */
CLONES::Mutations::GenomeFragment
build_fragment(const MutationMap& somatic, const CLONES::Mutations::ChrPosition begin,
               const size_t size)
{
    return build_fragment(MutationMap(), somatic, begin, size);
}

/**
 * @brief Check the reference regions of a genome fragment
 *
 * @param fragment is the genome fragment
 * @param covered is the expected covered region as a pair begin-end
 * @param contained is the expected list of contained regions as pairs begin-end
 */
void check_regions(const CLONES::Mutations::GenomeFragment& fragment,
                   const std::pair<size_t, size_t>& covered,
                   const std::vector<std::pair<size_t, size_t>>& contained)
{
    const auto covered_region = fragment.get_covered_reference_region();
    BOOST_CHECK_EQUAL(covered_region.get_chromosome_id(), 1);
    BOOST_CHECK_EQUAL(covered_region.begin(), covered.first);
    BOOST_CHECK_EQUAL(covered_region.end(), covered.second);

    const auto contained_regions = fragment.get_contained_reference_regions();
    BOOST_REQUIRE_EQUAL(contained_regions.size(), contained.size());

    auto expected_it = contained.begin();
    for (const auto& region : contained_regions) {
        BOOST_CHECK_EQUAL(region.get_chromosome_id(), 1);
        BOOST_CHECK_EQUAL(region.begin(), expected_it->first);
        BOOST_CHECK_EQUAL(region.end(), expected_it->second);
        ++expected_it;
    }
}

BOOST_AUTO_TEST_SUITE(construction)

BOOST_AUTO_TEST_CASE(no_mutations)
{
    const auto fragment = build_fragment({}, 3, 10);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "CCGGTTACGT");
    BOOST_CHECK_EQUAL(fragment.size(), 10);
    BOOST_CHECK_EQUAL(fragment[0], 'C');
    BOOST_CHECK_EQUAL(fragment[9], 'T');
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "10M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 0);
    BOOST_CHECK(fragment.get_mutations().empty());
    BOOST_CHECK_EQUAL(fragment.get_genomic_position().position, 3);

    check_regions(fragment, {3, 12}, {{3, 12}});
}

BOOST_AUTO_TEST_CASE(truncated_at_chromosome_end)
{
    const auto fragment = build_fragment({}, 15, 10);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "CAATGC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "6M");

    check_regions(fragment, {15, 20}, {{15, 20}});
}

BOOST_AUTO_TEST_CASE(SNV)
{
    MutationMap somatic;
    add_SID(somatic, 5, "G", "T");

    const auto fragment = build_fragment(somatic, 1, 10);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCTGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "4M1X5M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 1);
    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 1);
    BOOST_CHECK_EQUAL(fragment.get_mutations()[0].position, 5);

    check_regions(fragment, {1, 10}, {{1, 10}});
}

BOOST_AUTO_TEST_CASE(multi_nucleotide_substitution)
{
    // the first base of the SID matches the reference
    MutationMap somatic;
    add_SID(somatic, 3, "CCG", "CTT");

    const auto fragment = build_fragment(somatic, 1, 8);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACTTGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M2X3M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 2);

    check_regions(fragment, {1, 8}, {{1, 8}});
}

BOOST_AUTO_TEST_CASE(substitution_with_reference_bases)
{
    // the last base of the SID equals the reference base
    MutationMap somatic;
    add_SID(somatic, 3, "CCG", "CTG");

    const auto fragment = build_fragment(somatic, 1, 8);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACTGGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M1X4M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 1);

    // the first base of the SID differs from the reference base,
    // while the following one is equal to it
    MutationMap complex;
    add_SID(complex, 3, "CCG", "TCA");

    const auto complex_fragment = build_fragment(complex, 1, 8);

    BOOST_CHECK_EQUAL(complex_fragment.get_sequence(), "AATCAGTT");
    BOOST_CHECK_EQUAL(complex_fragment.get_CIGAR(), "2M1X1M1X3M");
    BOOST_CHECK_EQUAL(complex_fragment.Hamming_distance(), 2);
}

BOOST_AUTO_TEST_CASE(insertion)
{
    MutationMap somatic;
    add_SID(somatic, 3, "C", "CTTT");

    const auto fragment = build_fragment(somatic, 1, 10);

    // the insertion consumes fragment bases, but no reference base
    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACTTTCGGT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3I4M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 3);

    check_regions(fragment, {1, 7}, {{1, 7}});
}

BOOST_AUTO_TEST_CASE(insertion_with_mismatched_anchor)
{
    MutationMap somatic;
    add_SID(somatic, 3, "C", "GTT");

    const auto fragment = build_fragment(somatic, 1, 10);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AAGTTCGGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "2M1X2I5M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 3);

    check_regions(fragment, {1, 8}, {{1, 8}});
}

BOOST_AUTO_TEST_CASE(insertion_truncated_at_fragment_end)
{
    MutationMap somatic;
    add_SID(somatic, 5, "G", "GAAAAA");

    const auto fragment = build_fragment(somatic, 1, 7);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCGAA");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "5M2I");

    check_regions(fragment, {1, 5}, {{1, 5}});
}

BOOST_AUTO_TEST_CASE(deletion)
{
    MutationMap somatic;
    add_SID(somatic, 3, "CCGG", "C");

    const auto fragment = build_fragment(somatic, 1, 10);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACTTACGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3D7M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 3);

    check_regions(fragment, {1, 13}, {{1, 3}, {7, 13}});
}

BOOST_AUTO_TEST_CASE(deletion_at_fragment_end)
{
    // the altered sequence fills the fragment: the deleted bases are
    // not part of the alignment
    MutationMap somatic;
    add_SID(somatic, 3, "CCGG", "C");

    const auto fragment = build_fragment(somatic, 1, 3);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 0);

    check_regions(fragment, {1, 3}, {{1, 3}});
}

BOOST_AUTO_TEST_CASE(complex_deletion_at_fragment_end)
{
    MutationMap somatic;
    add_SID(somatic, 3, "CCGG", "CA");

    // the altered sequence ends exactly at the fragment end
    const auto exact = build_fragment(somatic, 1, 4);

    BOOST_CHECK_EQUAL(exact.get_sequence(), "AACA");
    BOOST_CHECK_EQUAL(exact.get_CIGAR(), "3M1X");

    check_regions(exact, {1, 4}, {{1, 4}});

    // the altered sequence is truncated by the fragment end
    const auto truncated = build_fragment(somatic, 1, 3);

    BOOST_CHECK_EQUAL(truncated.get_sequence(), "AAC");
    BOOST_CHECK_EQUAL(truncated.get_CIGAR(), "3M");

    check_regions(truncated, {1, 3}, {{1, 3}});

    // the altered sequence is followed by reference bases
    const auto inside = build_fragment(somatic, 1, 6);

    BOOST_CHECK_EQUAL(inside.get_sequence(), "AACATT");
    BOOST_CHECK_EQUAL(inside.get_CIGAR(), "3M1X2D2M");

    check_regions(inside, {1, 8}, {{1, 4}, {7, 8}});
}

BOOST_AUTO_TEST_CASE(begin_inside_a_deletion)
{
    MutationMap somatic;
    add_SID(somatic, 3, "CCGG", "C");

    // the fragment begins after the region of the preceding SID
    for (const auto begin : {4, 5, 6}) {
        BOOST_TEST_CONTEXT("begin " << begin) {
            const auto fragment = build_fragment(somatic, begin, 5);

            BOOST_CHECK_EQUAL(fragment.get_genomic_position().position, 7);
            BOOST_CHECK_EQUAL(fragment.get_sequence(), "TTACG");
            BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "5M");
            BOOST_CHECK(fragment.get_mutations().empty());

            check_regions(fragment, {7, 11}, {{7, 11}});
        }
    }

    // a fragment beginning on the SID position contains the SID
    const auto fragment = build_fragment(somatic, 3, 5);

    BOOST_CHECK_EQUAL(fragment.get_genomic_position().position, 3);
    BOOST_CHECK_EQUAL(fragment.get_sequence(), "CTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "1M3D4M");
    BOOST_CHECK_EQUAL(fragment.get_mutations().size(), 1);
}

BOOST_AUTO_TEST_CASE(germline_and_somatic)
{
    MutationMap germline, somatic;
    add_SID(germline, 2, "A", "G");
    add_SID(somatic, 8, "T", "A");
    add_SID(germline, 13, "T", "TGG");

    const auto fragment = build_fragment(germline, somatic, 1, 15);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AGCCGGTAACGTTGG");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "1M1X5M1X5M2I");

    const auto& mutations = fragment.get_mutations();
    BOOST_REQUIRE_EQUAL(mutations.size(), 3);
    BOOST_CHECK_EQUAL(mutations[0].position, 2);
    BOOST_CHECK_EQUAL(mutations[1].position, 8);
    BOOST_CHECK_EQUAL(mutations[2].position, 13);
}

BOOST_AUTO_TEST_CASE(beyond_chromosome_end)
{
    const auto fragment = build_fragment({}, 25, 5);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "");
    BOOST_CHECK_EQUAL(fragment.size(), 0);
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 0);
    BOOST_CHECK(fragment.get_contained_reference_regions().empty());

    // genomic regions cannot be empty
    BOOST_CHECK_THROW(fragment.get_covered_reference_region(), std::domain_error);
}

BOOST_AUTO_TEST_CASE(reference_fragment_with_offset)
{
    using namespace CLONES::Mutations;

    MutationMap somatic;
    add_SID(somatic, 8, "T", "A");
    add_SID(somatic, 11, "GTT", "G");

    const auto whole = build_fragment(somatic, 6, 8);

    for (const size_t offset : {0, 1, 3, 5}) {
        BOOST_TEST_CONTEXT("offset " << offset) {
            const GenomeFragment fragment(reference_sequence.substr(offset), offset,
                                          MutationMap(), somatic, GenomicPosition(1, 6), 8);

            BOOST_CHECK_EQUAL(fragment.get_sequence(), whole.get_sequence());
            BOOST_CHECK_EQUAL(fragment.get_CIGAR(), whole.get_CIGAR());
            BOOST_CHECK(fragment.get_covered_reference_region()
                            == whole.get_covered_reference_region());
            BOOST_CHECK(fragment.get_contained_reference_regions()
                            == whole.get_contained_reference_regions());
        }
    }

    BOOST_CHECK_EQUAL(whole.get_sequence(), "GTAACGGC");
    BOOST_CHECK_EQUAL(whole.get_CIGAR(), "2M1X3M2D2M");
}

/*
 * When the reference fragment has a non-null offset, the reference bases
 * following an insertion truncated at the fragment end are appended to the
 * fragment, which becomes longer than the aimed size. The constructor
 * without offset is not affected.
 */
BOOST_AUTO_TEST_CASE(offset_and_insertion_truncated_at_fragment_end)
{
    using namespace CLONES::Mutations;

    MutationMap somatic;
    add_SID(somatic, 5, "G", "GAAAAA");

    const GenomeFragment fragment(reference_sequence.substr(2), 2, MutationMap(),
                                  somatic, GenomicPosition(1, 3), 5);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "CCGAA");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M2I");
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(alter_base)

BOOST_AUTO_TEST_CASE(reference_base)
{
    auto fragment = build_fragment({}, 1, 10);

    // replacing a base by itself changes nothing
    fragment.alter_base(2, 'C');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCGGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "10M");

    fragment.alter_base(2, 'T');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AATCGGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "2M1X7M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 1);
    BOOST_CHECK(fragment.get_mutations().empty());

    // a mismatch replaced by another non-reference base remains a mismatch
    fragment.alter_base(2, 'G');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AAGCGGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "2M1X7M");

    // restoring the reference base turns the mismatch into a match
    fragment.alter_base(2, 'C');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCGGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "10M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 0);
}

BOOST_AUTO_TEST_CASE(base_after_deletion)
{
    MutationMap somatic;
    add_SID(somatic, 3, "CCGG", "C");

    // fragment base 3 is aligned to reference position 7
    auto fragment = build_fragment(somatic, 1, 10);

    fragment.alter_base(3, 'G');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACGTACGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3D1X6M");

    fragment.alter_base(3, 'T');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACTTACGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3D7M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 3);
}

BOOST_AUTO_TEST_CASE(base_after_insertion)
{
    MutationMap somatic;
    add_SID(somatic, 3, "C", "CTTT");

    // fragment base 6 is aligned to reference position 4
    auto fragment = build_fragment(somatic, 1, 10);

    fragment.alter_base(6, 'A');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACTTTAGGT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3I1X3M");

    fragment.alter_base(6, 'C');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACTTTCGGT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3I4M");
}

BOOST_AUTO_TEST_CASE(base_of_multi_nucleotide_substitution)
{
    MutationMap somatic;
    add_SID(somatic, 3, "CCG", "CTT");

    auto fragment = build_fragment(somatic, 1, 8);

    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M2X3M");

    // restoring a reference base of the SID turns it into a match
    fragment.alter_base(3, 'C');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCTGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "4M1X3M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 1);

    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 1);
    BOOST_CHECK_EQUAL(fragment.get_mutations()[0].alt, "CCT");

    // altering the matching first base of the SID makes it a mismatch
    fragment.alter_base(2, 'A');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AAACTGTT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "2M1X1M1X3M");
}

BOOST_AUTO_TEST_CASE(base_with_reference_offset)
{
    using namespace CLONES::Mutations;

    MutationMap somatic;
    add_SID(somatic, 8, "T", "A");

    GenomeFragment fragment(reference_sequence.substr(4), 4, MutationMap(),
                            somatic, GenomicPosition(1, 6), 6);

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "GTAACG");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "2M1X3M");

    fragment.alter_base(4, 'T');

    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "2M1X1M1X1M");

    fragment.alter_base(4, 'C');

    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "2M1X3M");

    // restoring the SID reference base removes the SID
    fragment.alter_base(2, 'T');

    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "6M");
    BOOST_CHECK(fragment.get_mutations().empty());
}

BOOST_AUTO_TEST_CASE(SNV_base)
{
    MutationMap somatic;
    add_SID(somatic, 5, "G", "T");

    auto fragment = build_fragment(somatic, 1, 10);

    fragment.alter_base(4, 'C');
    fragment.alter_base(4, 'A');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCAGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "4M1X5M");

    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 1);
    const auto& mutation = fragment.get_mutations()[0];
    BOOST_CHECK_EQUAL(mutation.alt, "A");
    BOOST_CHECK(mutation.cause.ends_with(" + errors"));
}

BOOST_AUTO_TEST_CASE(SNV_restored)
{
    MutationMap somatic;
    add_SID(somatic, 2, "A", "G");
    add_SID(somatic, 5, "G", "T");
    add_SID(somatic, 8, "T", "A");

    auto fragment = build_fragment(somatic, 1, 10);

    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "1M1X2M1X2M1X2M");

    // restoring the reference base removes the SID
    fragment.alter_base(1, 'A');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCTGTAAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "4M1X2M1X2M");
    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 2);

    // the last SID has been moved in place of the removed one
    fragment.alter_base(7, 'T');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACCTGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "4M1X5M");
    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 1);
    BOOST_CHECK_EQUAL(fragment.get_mutations()[0].position, 5);
    BOOST_CHECK_EQUAL(fragment.get_mutations()[0].alt, "T");
}

BOOST_AUTO_TEST_CASE(removed_SNV_base)
{
    MutationMap somatic;
    add_SID(somatic, 2, "A", "G");
    add_SID(somatic, 5, "G", "T");

    auto fragment = build_fragment(somatic, 1, 10);

    // removing the SID in position 2 moves the one in position 5
    fragment.alter_base(1, 'A');

    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 1);

    // the base in position 2 no longer belongs to any SID
    fragment.alter_base(1, 'C');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "ACCCTGTTAC");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "1M1X2M1X5M");
    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 1);
    BOOST_CHECK_EQUAL(fragment.get_mutations()[0].position, 5);
    BOOST_CHECK_EQUAL(fragment.get_mutations()[0].alt, "T");

    fragment.alter_base(1, 'A');

    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "4M1X5M");
    BOOST_CHECK_EQUAL(fragment.get_mutations().size(), 1);
}

BOOST_AUTO_TEST_CASE(copies)
{
    MutationMap somatic;
    add_SID(somatic, 3, "CCGG", "C");

    auto fragment = build_fragment(somatic, 1, 10);

    // the copies are altered independently
    auto copy = fragment;
    copy.alter_base(3, 'G');

    auto copy_of_copy = copy;
    copy_of_copy.alter_base(3, 'T');

    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3D7M");
    BOOST_CHECK_EQUAL(copy.get_sequence(), "AACGTACGTT");
    BOOST_CHECK_EQUAL(copy.get_CIGAR(), "3M3D1X6M");
    BOOST_CHECK_EQUAL(copy_of_copy.get_sequence(), "AACTTACGTT");
    BOOST_CHECK_EQUAL(copy_of_copy.get_CIGAR(), "3M3D7M");

    // the copies outlive the original fragment
    fragment = CLONES::Mutations::GenomeFragment();
    copy.alter_base(3, 'T');

    BOOST_CHECK_EQUAL(copy.get_CIGAR(), "3M3D7M");
}

BOOST_AUTO_TEST_CASE(inserted_base)
{
    MutationMap somatic;
    add_SID(somatic, 3, "C", "CTTT");

    auto fragment = build_fragment(somatic, 1, 10);

    fragment.alter_base(3, 'G');

    BOOST_CHECK_EQUAL(fragment.get_sequence(), "AACGTTCGGT");
    BOOST_CHECK_EQUAL(fragment.get_CIGAR(), "3M3I4M");
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), 3);

    BOOST_REQUIRE_EQUAL(fragment.get_mutations().size(), 1);
    BOOST_CHECK_EQUAL(fragment.get_mutations()[0].alt, "CGTT");
}

BOOST_AUTO_TEST_SUITE_END()

/**
 * @brief A random generator whose outputs do not depend on the standard library
 */
struct PortableRandom
{
    std::mt19937_64 generator;      //!< The standard-defined random generator

    /**
     * @brief A constructor
     *
     * @param seed is the random seed
     */
    explicit PortableRandom(const uint64_t seed):
        generator{seed}
    {}

    /**
     * @brief Sample a value in [min, max]
     *
     * @param min is the minimum value
     * @param max is the maximum value
     * @return a value in [min, max]
     */
    size_t operator()(const size_t min, const size_t max)
    {
        return min + generator() % (max - min + 1);
    }

    /**
     * @brief Sample a random base
     *
     * @return a random base
     */
    char base()
    {
        return "ACGT"[operator()(0, 3)];
    }
};

/**
 * @brief A FNV-1a digest
 */
struct Digest
{
    uint64_t value{14695981039346656037ULL};    //!< The digest value

    /**
     * @brief Add a string to the digest
     *
     * @param text is the string to be added
     * @return a reference to the updated digest
     */
    Digest& operator<<(const std::string& text)
    {
        for (const unsigned char c : text) {
            value ^= c;
            value *= 1099511628211ULL;
        }
        value ^= 0xff;
        value *= 1099511628211ULL;

        return *this;
    }

    /**
     * @brief Add a number to the digest
     *
     * @param number is the number to be added
     * @return a reference to the updated digest
     */
    Digest& operator<<(const size_t number)
    {
        return *this << std::to_string(number);
    }
};

/**
 * @brief Check the consistency between the CIGAR string and the fragment
 *
 * @param fragment is the genome fragment
 * @param reference is the reference sequence
 */
void check_CIGAR_consistency(const CLONES::Mutations::GenomeFragment& fragment,
                             const std::string& reference)
{
    const auto& sequence = fragment.get_sequence();
    std::istringstream CIGAR_stream(fragment.get_CIGAR());

    size_t seq_pos{0}, ref_pos{fragment.get_genomic_position().position};
    size_t matched{0}, deleted{0}, num_of_edits{0};
    size_t length;
    char operation;
    while (CIGAR_stream >> length >> operation) {
        switch (operation) {
            case 'M':
                for (size_t i=0; i<length; ++i, ++seq_pos, ++ref_pos) {
                    BOOST_REQUIRE_LT(seq_pos, sequence.size());
                    BOOST_REQUIRE_LE(ref_pos, reference.size());
                    BOOST_CHECK_EQUAL(sequence[seq_pos], reference[ref_pos-1]);
                }
                matched += length;
                break;
            case 'X':
                for (size_t i=0; i<length; ++i, ++seq_pos, ++ref_pos) {
                    BOOST_REQUIRE_LT(seq_pos, sequence.size());
                    BOOST_REQUIRE_LE(ref_pos, reference.size());
                    BOOST_CHECK(sequence[seq_pos] != reference[ref_pos-1]
                                || sequence[seq_pos] == 'N');
                }
                matched += length;
                num_of_edits += length;
                break;
            case 'I':
                seq_pos += length;
                num_of_edits += length;
                break;
            case 'D':
                ref_pos += length;
                deleted += length;
                num_of_edits += length;
                break;
            default:
                BOOST_FAIL("unknown CIGAR operation " << operation);
        }
    }

    BOOST_CHECK_EQUAL(seq_pos, sequence.size());
    BOOST_CHECK_EQUAL(fragment.Hamming_distance(), num_of_edits);
    BOOST_CHECK_EQUAL(fragment.get_covered_reference_region().size(), matched + deleted);

    size_t contained_size{0};
    for (const auto& region : fragment.get_contained_reference_regions()) {
        contained_size += region.size();
    }
    BOOST_CHECK_EQUAL(contained_size, matched);
}

BOOST_AUTO_TEST_CASE(random_fragments)
{
    using namespace CLONES::Mutations;

    PortableRandom random(0);

    const size_t reference_size = 300;
    std::string reference;
    for (size_t i=0; i<reference_size; ++i) {
        reference.push_back(random.base());
    }

    // place non-overlapping SIDs of different kinds
    MutationMap germline, somatic;
    for (size_t position = random(1, 5); position + 10 < reference_size;
            position += random(1, 6)) {
        std::string ref(1, reference[position-1]), alt;
        switch (random(0, 3)) {
            case 0: // SNV
                do {
                    alt = std::string(1, random.base());
                } while (alt == ref);
                break;
            case 1: // insertion
                alt = ref;
                for (size_t i=random(1, 8); i>0; --i) {
                    alt.push_back(random.base());
                }
                break;
            case 2: // deletion
                ref = reference.substr(position-1, random(2, 9));
                alt = ref.substr(0, 1);
                break;
            default: // complex
                ref = reference.substr(position-1, random(1, 4));
                do {
                    alt.clear();
                    for (size_t i=random(1, 4); i>0; --i) {
                        alt.push_back(random.base());
                    }
                } while (alt == ref);
        }

        auto& mutations = (random(0, 1) == 0 ? germline : somatic);
        mutations.emplace(GenomicPosition(1, position),
                          std::make_shared<SID>(1, position, ref, alt, Mutation::PASSENGER));

        position += ref.size();
    }

    Digest digest;
    for (size_t i=0; i<2000; ++i) {
        const ChrPosition begin = random(1, reference_size + 10);
        const size_t size = random(1, 40);

        BOOST_TEST_CONTEXT("begin " << begin << " size " << size) {
            const GenomeFragment fragment(reference, germline, somatic,
                                          GenomicPosition(1, begin), size);

            BOOST_CHECK_LE(fragment.size(), size);

            digest << fragment.get_sequence() << fragment.get_CIGAR()
                   << fragment.get_genomic_position().position
                   << fragment.Hamming_distance();

            // fragments beyond the chromosome end are empty
            if (fragment.size() == 0) {
                BOOST_CHECK_GT(begin, reference_size);
                continue;
            }

            check_CIGAR_consistency(fragment, reference);

            const auto covered = fragment.get_covered_reference_region();
            digest << covered.begin() << covered.size();
            for (const auto& region : fragment.get_contained_reference_regions()) {
                digest << region.begin() << region.end();
            }
            for (const auto& mutation : fragment.get_mutations()) {
                digest << mutation.position << mutation.ref << mutation.alt;
            }
        }
    }

    // the alignment remains consistent after altering the fragment bases
    for (size_t i=0; i<500; ++i) {
        const ChrPosition begin = random(1, reference_size - 40);
        const size_t size = random(1, 40);

        BOOST_TEST_CONTEXT("altered fragment: begin " << begin << " size " << size) {
            GenomeFragment fragment(reference, germline, somatic,
                                    GenomicPosition(1, begin), size);

            const auto original = fragment;
            for (size_t j=random(1, 10); j>0; --j) {
                // draw the position before the base: the evaluation order of
                // function arguments is unspecified
                const size_t pos = random(0, fragment.size()-1);
                fragment.alter_base(pos, random.base());
            }
            check_CIGAR_consistency(fragment, reference);

            // restore the original bases
            for (size_t pos=0; pos<fragment.size(); ++pos) {
                fragment.alter_base(pos, original[pos]);
            }
            BOOST_CHECK_EQUAL(fragment.get_sequence(), original.get_sequence());
            check_CIGAR_consistency(fragment, reference);
            BOOST_CHECK_LE(fragment.Hamming_distance(), original.Hamming_distance());
        }
    }

    // the digest of the fragments computed by the reference implementation:
    // any change in the produced fragments changes it
    BOOST_CHECK_EQUAL(digest.value, 14332262550238382414ULL);
}
