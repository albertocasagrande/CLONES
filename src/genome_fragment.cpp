/**
 * @file genome_fragment.cpp
 * @author Alberto Casagrande (alberto.casagrande@uniud.it)
 * @brief Implements genome DNA fragments
 * @version 1.8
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

#include <map>
#include <string_view>

#include "genome_fragment.hpp"
#include "union_map_proxy.hpp"

#include "error.hpp"

namespace CLONES
{

namespace Mutations
{

GenomeFragment::GenomeFragment()
{}

size_t GenomeFragment::Hamming_distance() const
{
    size_t total_mismatches{0};
    for (const auto& mismatch: alignment) {
        if (mismatch != MatchingType::MATCH) {
            ++total_mismatches;
        }
    }

    return total_mismatches;
}

GenomicRegion GenomeFragment::get_covered_reference_region() const
{
    // the reference mapped over the fragment contains the matched,
    // mismatched, and deleted bases, i.e., the covered ones
    const size_t covered_size = (ref_alignment ? ref_alignment->reference.size() : 0);

    return {this->genomic_position,
            static_cast<GenomicRegion::Length>(covered_size)};
}

std::list<GenomicRegion> GenomeFragment::get_contained_reference_regions() const
{
    std::list<GenomicRegion> covered_list;

    if (alignment.size()==0) {
        return covered_list;
    }

    MatchingType last_seq_type = MatchingType::DELETION;
    GenomicPosition seq_begin(this->genomic_position);
    size_t seq_size{0};
    for (const auto& matching : alignment) {
        // if part of the sequence have been deleted
        if (matching == MatchingType::DELETION) {
            if (last_seq_type == MatchingType::MATCH) {
                covered_list.emplace_back(seq_begin, seq_size);
                seq_begin.position += seq_size;
            }
            ++seq_begin.position;
            seq_size = 0;
            last_seq_type = MatchingType::DELETION;
        } else if (matching != MatchingType::INSERTION) { // i.e., MATCH || MISMATCH
            ++seq_size;
            last_seq_type = MatchingType::MATCH;
        }
    }

    if (last_seq_type == MatchingType::MATCH) {
        covered_list.emplace_back(seq_begin, seq_size);
    }

    return covered_list;
}

std::string GenomeFragment::get_CIGAR() const
{
    std::ostringstream oss;

    std::map<MatchingType, std::string> matching_str{
        {MatchingType::MATCH, "M"},
        {MatchingType::MISMATCH, "X"},
        {MatchingType::INSERTION, "I"},
        {MatchingType::DELETION, "D"},
    };

    MatchingType last_seq_type = MatchingType::MATCH;
    size_t last_seq=0;
    for (const auto& matching : alignment) {
        if (last_seq_type != matching) {
            if (last_seq>0) {
                oss << last_seq
                    << matching_str.at(last_seq_type);
                last_seq = 0;
            }
            last_seq_type = matching;
        }
        ++last_seq;
    }

    if (last_seq>0) {
        oss << last_seq << matching_str.at(last_seq_type);
    }

    return oss.str();
}

/**
 * @brief Check that the reference sequence of a mutation matches the reference
 *
 * @param reference_fragment is a fragment of the reference sequence
 * @param fragment_offset is the offset of the reference fragment with
 *   respect to the whole reference sequence
 * @param mutation is the mutation to be validated
 * @throw std::runtime_error the reference sequence of `mutation` does not
 *   match the reference
 */
inline
void validate_mutation(const std::string& reference_fragment,
                       const size_t& fragment_offset, const SID& mutation)
{
    // the index in `reference_fragment` of the first mutation base
    const size_t first_index = mutation.position-1-fragment_offset;

    std::string_view ref_substr;
    if (first_index < reference_fragment.size()) {
        ref_substr = std::string_view(reference_fragment).substr(first_index,
                                                                 mutation.ref.size());
    }

    if (ref_substr != mutation.ref) {
        std::ostringstream oss;

        oss << "Wrong mutation ref sequence: expecting \""
            << mutation.ref << "\" got \"" << ref_substr << "\".";
        throw Error<std::runtime_error>(oss.str());
    }
}

void GenomeFragment::copy_reference(const std::string& reference_seq,
                                     ReferenceAlignment& new_ref_alignment,
                                     const size_t up_to_index,
                                     size_t& mutated_pos, size_t& reference_pos)
{
    // stop at the reference end: deletions may make a fragment require
    // reference bases beyond the end of the chromosome
    for (; reference_pos <= up_to_index && reference_pos <= reference_seq.size()
            && mutated_pos < nucleotides.size(); ++reference_pos,++mutated_pos) {
        new_ref_alignment.ref_position[mutated_pos] = new_ref_alignment.reference.size();
        new_ref_alignment.reference.push_back(reference_seq[reference_pos-1]);
        nucleotides[mutated_pos] = reference_seq[reference_pos-1];
        new_ref_alignment.alignment_index.push_back(alignment.size());
        if (nucleotides[mutated_pos]=='N') {
            alignment.push_back(MatchingType::MISMATCH);
        } else {
            alignment.push_back(MatchingType::MATCH);
        }
    }
}

size_t get_common_prefix_size(const std::string& a, const std::string& b)
{
    const size_t max_size = std::min(a.size(), b.size());

    auto a_it = a.begin();
    auto b_it = b.begin();

    for (size_t i=0; i < max_size; ++i, ++a_it, ++b_it) {
        if (*a_it != *b_it) {
            return i;
        }
    }

    return max_size;
}

void GenomeFragment::update_alignment(ReferenceAlignment& new_ref_alignment,
                                      const SID& mutation, const size_t& frag_pos,
                                      const size_t& to_be_copied, size_t& last_base,
                                      const bool is_the_last)
{
    auto& reference = new_ref_alignment.reference;
    auto& ref_position = new_ref_alignment.ref_position;
    auto& alignment_index = new_ref_alignment.alignment_index;

    size_t common_size = get_common_prefix_size(mutation.ref,
                                                mutation.alt);

    common_size = std::min(common_size, to_be_copied);

    auto num_of_matches = std::min(mutation.ref.size(),
                                   to_be_copied);
    size_t i=0;
    for (; i<common_size; ++i) {
        alignment_index.push_back(alignment.size());
        alignment.push_back(MatchingType::MATCH);
        ref_position[frag_pos+i] = reference.size();
        reference.push_back(mutation.ref[i]);
    }
    for (; i<num_of_matches; ++i) {
        alignment_index.push_back(alignment.size());
        alignment.push_back(MatchingType::MISMATCH);
        ref_position[frag_pos+i] = reference.size();
        reference.push_back(mutation.ref[i]);
    }
    for (size_t i=num_of_matches; i<mutation.ref.size()
            && !is_the_last; ++i) {
        ++last_base;
        alignment.push_back(MatchingType::DELETION);
        reference.push_back(mutation.ref[i]);
    }
    if (i==mutation.ref.size()) {
        for (size_t i=num_of_matches; i<to_be_copied; ++i) {
            alignment_index.push_back(alignment.size());
            alignment.push_back(MatchingType::INSERTION);
        }
    }
}

GenomeFragment::GenomeFragment(const std::string& reference,
                               const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& germline,
                               const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& somatic,
                               const GenomicPosition& begin_pos,
                               const size_t& size):
    GenomeFragment{reference, 0, germline, somatic, begin_pos, size}
{}

GenomeFragment::GenomeFragment(const std::string& reference_fragment,
                               const size_t& fragment_offset,
                               const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& germline,
                               const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& somatic,
                               const GenomicPosition& begin_pos,
                               const size_t& size):
    genomic_position{begin_pos}
{
    const auto mutation_union = union_map_proxy<GenomicPosition, std::shared_ptr<SID>>(germline, somatic);
    auto it = mutation_union.lower_bound(begin_pos);

    // remove initial deletions from the mutated fragment
    if (it != mutation_union.begin()) {
        auto prev = it;

        --prev;

        auto begin_ref = (prev->second)->get_region().end()+1;
        if (begin_ref>this->genomic_position.position) {
            this->genomic_position.position = begin_ref;
        }
    }

    mutations = std::vector<SID>();
    nucleotides = std::string(size,'N');
    alignment.reserve(2*size);
    mutation_index = std::vector<MutationBaseIndex>(size);

    auto new_ref_alignment = std::make_shared<ReferenceAlignment>();
    new_ref_alignment->reference.reserve(size);
    new_ref_alignment->ref_position = std::vector<size_t>(size, no_ref_position);
    new_ref_alignment->alignment_index.reserve(size);

    size_t frag_end=0, ref_end=this->genomic_position.position-fragment_offset;
    size_t last_base = std::min(this->genomic_position.position+size,
                                reference_fragment.size()+fragment_offset)-1;

    while (it != mutation_union.end() && frag_end < size
            && ref_end <= reference_fragment.size()) {

        // copy from the reference up to the mutation begin
        const auto ref_up_to = std::min(static_cast<size_t>(it->first.position-1),
                                        last_base)-fragment_offset;
        copy_reference(reference_fragment, *new_ref_alignment, ref_up_to,
                       frag_end, ref_end);

        if (frag_end < size) {
            const SID& mutation = *(it->second);

#ifdef __DEBUG__
            validate_mutation(reference_fragment, fragment_offset, mutation);
#endif // __DEBUG__

            // remove the reference from the mutated fragment
            ref_end += mutation.ref.size();

            // add the altered sequence to the mutated fragment
            auto to_be_copied = std::min(mutation.alt.size(),
                                         size-frag_end);
            const size_t mutation_begin = frag_end;
            nucleotides.replace(frag_end, to_be_copied, mutation.alt,
                                0, to_be_copied);
            for (size_t i=0; i<to_be_copied; ++i) {
                mutation_index[frag_end] = {mutations.size(), i};
                ++frag_end;
            }
            update_alignment(*new_ref_alignment, mutation, mutation_begin,
                             to_be_copied, last_base, size<=frag_end);

            mutations.push_back(mutation);
        }

        ++it;
    }

    // copy from the reference until the last base
    if (frag_end < size) {
        last_base = ref_end + (size - frag_end) - 1;
        copy_reference(reference_fragment, *new_ref_alignment, last_base,
                       frag_end, ref_end);
    }

    nucleotides.resize(frag_end);
    mutation_index.resize(frag_end);
    new_ref_alignment->ref_position.resize(frag_end);

    ref_alignment = std::move(new_ref_alignment);
}

void GenomeFragment::remove_mutation(const size_t& pos)
{
    const size_t removed_index = mutation_index[pos].index;
    const size_t last_index = mutations.size()-1;

    for (auto& mb_index : mutation_index) {
        if (mb_index.is_valid()) {
            if (mb_index.index == removed_index) {
                // the bases of the removed mutation belong to no mutation
                mb_index = MutationBaseIndex();
            } else if (mb_index.index == last_index) {
                // the last mutation replaces the removed one
                mb_index.index = removed_index;
            }
        }
    }

    std::swap(mutations[removed_index], mutations[last_index]);

    mutations.pop_back();
}

void GenomeFragment::alter_base(const size_t pos, const char base)
{
    if (nucleotides[pos] != base) {
        nucleotides[pos] = base;

        // inserted bases remain insertions, while matched and mismatched
        // bases are compared to the corresponding reference base
        auto& match_type = alignment[ref_alignment->alignment_index[pos]];
        if (match_type != MatchingType::INSERTION) {
            const char ref_base = ref_alignment->reference[ref_alignment->ref_position[pos]];
            if (base == ref_base && base != 'N') {
                match_type = MatchingType::MATCH;
            } else {
                match_type = MatchingType::MISMATCH;
            }
        }

        MutationBaseIndex mb_index = mutation_index[pos];
        if (mb_index.is_valid()) {
            auto& mutation = mutations[mb_index.index];

            mutation.alt[mb_index.base_pos] = base;
            if (!is_suffix_of(" + errors", mutation.cause)) {
                mutation.cause = mutation.cause + " + errors";
            }

            if (mb_index.base_pos == 0 && base == mutation.ref[0]
                    && mutation.alt.size()==1) {
                remove_mutation(pos);
            }
        }
    }
}

}   // Mutations

}   // CLONES
