/**
 * @file genome_fragment.cpp
 * @author Alberto Casagrande (alberto.casagrande@uniud.it)
 * @brief Defines genome DNA fragments
 * @version 1.5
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

#ifndef __CLONES_GENOME_FRAGMENTS__
#define __CLONES_GENOME_FRAGMENTS__

#include <string>
#include <vector>
#include <memory>
#include <limits>

#include "sid.hpp"
#include "genomic_position.hpp"

namespace CLONES
{

namespace Mutations
{

/**
 * @brief Matching type
 *
 * This enum class represents the possible match/mismatch
 * types when aligning two sequences
 */
enum class MatchingType
{
    MATCH,      //!< A match
    MISMATCH,   //!< A mismatch
    INSERTION,  //!< An insertion
    DELETION    //!< A deletion
};

/**
 * @brief A class for representing genome DNA fragments
 */
class GenomeFragment
{
    /**
     * @brief Fragment direction
     */
    enum class Direction
    {
        FORWARD,    //!< Forward direction
        BACKWARD    //!< Backward direction
    };

    /**
     * @brief A class for indices of bases in mutations
     *
     * Any valid object of this class refers to a base in the
     * altered sequence of a mutation laying of a genome
     * fragment. The objects of this class may also be not
     * valid if it does not refer to any base.
     */
    struct MutationBaseIndex
    {
        size_t index;       //!< The mutation index
        size_t base_pos;    //!< The base position

        /**
         * @brief The empty constructor
         */
        inline MutationBaseIndex():
            index(std::numeric_limits<size_t>::max())
        {}

        /**
         * @brief A constructor
         *
         * @param index is the index of the mutation
         * @param base_pos
         */
        inline MutationBaseIndex(const size_t& index,
                                 const size_t& base_pos):
            index(index), base_pos(base_pos)
        {}

        /**
         * @brief Check if this mutation base index is valid
         *
         * @return `true` if and only if this object is referring
         *      to a base in the altered sequence of the
         *      `index`-th mutation
         */
        inline bool is_valid() const
        {
            return (index != std::numeric_limits<size_t>::max());
        }
    };

    GenomicPosition genomic_position;   //!< The genome fragment position

    std::vector<SID> mutations;         //!< The mutations in the fragment

    std::string nucleotides;            //!< The nucleotide sequence

    /**
     * @brief The alignment data that do not change after construction
     *
     * The data in this structure are set by the fragment constructor and
     * never change afterwards. Thus, the fragment copies share them.
     */
    struct ReferenceAlignment
    {
        std::string reference;              //!< The reference sequence mapped over the fragment
        std::vector<size_t> ref_position;   //!< The `reference` position of each sequence base
        std::vector<size_t> alignment_index;    //!< The alignment index of each sequence base
    };

    //! The `ref_position` value of the inserted bases
    static constexpr size_t no_ref_position = std::numeric_limits<size_t>::max();

    std::shared_ptr<const ReferenceAlignment> ref_alignment;  //!< The shared alignment data

    std::vector<MatchingType> alignment;    //!< The alignment to the reference
    std::vector<MutationBaseIndex> mutation_index;     //!< The mutation index of each sequence base

    /**
     * @brief Copy a fragment of the reference
     *
     * This method copies a reference fragment in the genome fragment.
     * It also update the positions of both the genome fragment and
     * the reference to the end so they correspond to the end of the
     * genome fragment and the corresponding position in the reference,
     * respectively.
     *
     * @param reference_seq is the reference sequence
     * @param new_ref_alignment is the alignment data under construction,
     *   which are extended by the copied bases
     * @param up_to_pos is reference position up to which the reference
     *   must be copied
     * @param genome_pos is the first position of the genome fragment
     *   to be filled
     * @param reference_pos is the first position of the reference to be
     *   copied
     */
    void copy_reference(const std::string& reference_seq, ReferenceAlignment& new_ref_alignment,
                        const size_t length, size_t& genome_pos, size_t& reference_pos);

    /**
     * @brief Align the altered sequence of a mutation to the reference
     *
     * This method extends the alignment by the altered sequence of a
     * mutation that has been copied in the genome fragment.
     *
     * @param new_ref_alignment is the alignment data under construction,
     *   which are extended by the mutation bases
     * @param mutation is the mutation
     * @param frag_pos is the genome fragment position of the first base
     *   of the mutation altered sequence
     * @param to_be_copied is the number of bases of the mutation altered
     *   sequence that have been copied in the genome fragment
     * @param last_base is the reference position of the last base
     *   covered by the genome fragment, which is increased by the number
     *   of deleted bases
     * @param is_the_last is a Boolean flag that is `true` if and only if
     *   the mutation altered sequence reaches the genome fragment end
     */
    void update_alignment(ReferenceAlignment& new_ref_alignment,
                          const SID& mutation, const size_t& frag_pos,
                          const size_t& to_be_copied, size_t& last_base,
                          const bool is_the_last);

    /**
     * @brief Remove the mutation in a genome fragment position
     *
     * @param pos is the genome fragment position in which the
     *    to-be-removed mutation lays
     */
    void remove_mutation(const size_t& pos);
public:
    /**
     * @brief The empty constructor
     */
    GenomeFragment();

    /**
     * @brief A genome fragment constructor
     *
     * @param reference is the reference sequence
     * @param germline is the position-mutation map for germline mutations
     * @param somatic is the position-mutation map for somatic mutations
     * @param begin_pos is the aimed position of the first reference base
     *   of the genome fragment
     * @param size is the aimed genome fragment size
     */
    GenomeFragment(const std::string& reference,
                   const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& germline,
                   const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& somatic,
                   const GenomicPosition& begin_pos,
                   const size_t& size);

    /**
     * @brief A genome fragment constructor
     *
     * @param reference_fragment is a fragment of the reference sequence
     * @param fragment_offset is the offset of the reference fragment with
     *   respect to the whole reference sequence
     * @param germline is the position-mutation map for germline mutations
     * @param somatic is the position-mutation map for somatic mutations
     * @param begin_pos is the aimed position of the first reference base
     *   of the genome fragment
     * @param size is the aimed genome fragment size
     */
    GenomeFragment(const std::string& reference_fragment,
                   const size_t& fragment_offset,
                   const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& germline,
                   const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& somatic,
                   const GenomicPosition& begin_pos,
                   const size_t& size);

    /**
     * @brief Count the number of mismatched
     *
     * @return the number of mismatches in the genome
     *   fragment
     */
    size_t Hamming_distance() const;

    /**
     * @brief Get the genome fragment sequence
     *
     * @return a constant reference to the genome
     *   fragment sequence
     */
    inline const std::string& get_sequence() const
    {
        return nucleotides;
    }

    /**
     * @brief Get the n-th nucleotide in the genome fragment
     *
     * @param pos is the position of the aimed nucleotide
     * @return a constant reference to the aimed nucleotide
     */
    inline const char& operator[](const size_t& pos) const
    {
        return nucleotides[pos];
    }

    /**
     * @brief Get the covered reference region
     *
     * This method returns the region in the reference genome that the
     * genome fragment would cover if the latter contained no deletions.
     *
     * @see get_covered_reference_region()
     * @return The reference region covered by this genome fragment
     */
    GenomicRegion get_covered_reference_region() const;

    /**
     * @brief Get the reference regions in the genome fragment
     *
     * This method returns the list of regions in the reference genome with
     * bases in the current genome fragment. The returned regions are
     * contained in the region returned by the method
     * `get_covered_reference_region()`. However, there may be bases that
     * belong to the latter, but not to the output of this method, because
     * they are missing from the genome fragment due to deletions.
     *
     * @see get_covered_reference_region()
     * @return The list of the reference regions that are present
     *    in this this genome fragment
     */
    std::list<GenomicRegion> get_contained_reference_regions() const;

    /**
     * @brief Compute the CIGAR string
     *
     * The CIGAR string a code that represents the alignment of a sequence
     * over a reference in SAM files (see [1]). This method considers a set
     * of SIDs, a genomic position, and a size, and it produces the CIGAR
     * code corresponding to a genome fragment whose sequence correspond
     * to that of the reference genome from the specified position with the
     * exception of positions in which the given SIDs were applied.
     *
     * [1] "Sequence Alignment/Map Format Specification", The SAM/BAM Format
     *     Specification Working Group, 22 August 2022,
     *     http://samtools.github.io/hts-specs/SAMv1.pdf
     *
     * @return the CIGAR code corresponding to the mismatch vector
     */
    std::string get_CIGAR() const;

    /**
     * @brief Alter one of the bases
     *
     * The alignment of the altered base is updated according to the
     * new base: a matched or mismatched base becomes a match if and only
     * if the new base equals the corresponding reference base, while an
     * inserted base remains an insertion.
     *
     * @param pos is the position of the base
     * @param base is the new base
     */
    void alter_base(const size_t pos, const char base);

    /**
     * @brief Get the mutation on this genome fragment
     *
     * @return a constant reference to the mutation laying on this genome
     *   fragment
     */
    inline const std::vector<SID>& get_mutations() const
    {
        return mutations;
    }

    /**
     * @brief Get the genomic position of this genome fragment
     *
     * @return a constant reference to the genomic position of the first
     *   base of this genome fragment
     */
    inline const GenomicPosition& get_genomic_position() const
    {
        return genomic_position;
    }

    /**
     * @brief Get the genome fragment size
     *
     * @return the genome fragment size
     */
    inline size_t size() const {
        return nucleotides.size();
    }
};

}   // Mutations

}   // CLONES


#endif // __CLONES_GENOME_FRAGMENTS__
