/**
 * @file read_simulator.cpp
 * @author Alberto Casagrande (alberto.casagrande@uniud.it)
 * @brief Testing read simulator
 * @version 1.6
 * @date 2026-12-04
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
#define BOOST_TEST_MODULE read_simulator

#include <vector>
#include <string>
#include <memory>
#include <map>
#include <fstream>
#include <sstream>
#include <filesystem>
#include <random>
#include <algorithm>
#include <set>
#include <tuple>
#include <cmath>

#include <boost/test/unit_test.hpp>

#include "read_simulator.hpp"
#include "genome_fragment.hpp"
#include "tissue_simulation.hpp"
#include "ending_conditions.hpp"
#include "descendant_forest.hpp"
#include "mutation_engine.hpp"
#include "sequencer.hpp"
#include "utils.hpp"

#include "error.hpp"

CLONES::Mutations::SID build_SNV(const CLONES::Mutations::ChrPosition position)
{
    using namespace CLONES::Mutations;

    return SID(1, position, 'A', 'T', Mutation::PASSENGER);
}

void add_SNVs(CLONES::Mutations::SequencingSimulations::ChrSampleStatistics& stats,
              const std::vector<CLONES::Mutations::ChrPosition>& positions)
{
    using namespace CLONES::Mutations::SequencingSimulations;

    for (const auto& position : positions) {
        const auto snv = build_SNV(position);

        stats.get_data().insert({snv, SIDData(snv, 1)});
    }
}

BOOST_AUTO_TEST_CASE(chr_statistics_merge)
{
    using namespace CLONES::Mutations;
    using namespace CLONES::Mutations::SequencingSimulations;

    // the SIDs of the two statistics interleave: some SIDs of the second
    // statistics precede, follow, or lay between those of the first one
    ChrSampleStatistics stats_a, stats_b;
    add_SNVs(stats_a, {100, 300});
    add_SNVs(stats_b, {50, 100, 200, 400});

    stats_a += stats_b;

    const auto& data = stats_a.get_data();
    BOOST_REQUIRE_EQUAL(data.size(), 5);

    std::vector<ChrPosition> positions;
    for (const auto& [mutation, SID_data] : data) {
        positions.push_back(mutation.position);
    }
    BOOST_CHECK(positions == std::vector<ChrPosition>({50, 100, 200, 300, 400}));

    // the occurrences of the common SID are summed
    BOOST_CHECK_EQUAL(data.at(build_SNV(100)).num_of_occurrences, 2);
    BOOST_CHECK_EQUAL(data.at(build_SNV(50)).num_of_occurrences, 1);
}

BOOST_AUTO_TEST_CASE(genome_fragment_at_chromosome_end)
{
    using namespace CLONES;
    using namespace CLONES::Mutations;

    // positions:                1234567890
    const std::string reference("ACGTACGTAC");

    // a deletion of the positions 6-8 anchored on position 5
    CLONES::map<GenomicPosition, std::shared_ptr<SID>> germline, somatic;
    somatic.emplace(GenomicPosition(1, 5),
                    std::make_shared<SID>(1, 5, "ACGT", "A", Mutation::PASSENGER));

    // a 6-base fragment beginning in position 3 would require the
    // reference base in position 11, which does not exist
    const GenomeFragment fragment(reference, germline, somatic, GenomicPosition(1, 3), 6);

    // the fragment is truncated at the reference end
    BOOST_CHECK_EQUAL(fragment.get_sequence(), "GTAAC");

    const auto covered = fragment.get_covered_reference_region();
    BOOST_CHECK_EQUAL(covered.begin(), 3);
    BOOST_CHECK_EQUAL(covered.end(), 10);
}

/**
 * @brief A fixture providing a phylogenetic forest and a read simulator
 *
 * The forest is built on a reference genome with two chromosomes of 300 and
 * 400 bases. Its mutant has no passenger mutations and a single driver
 * deletion of the positions 150-249 of chromosome 2 on allele 0. Hence,
 * every sampled cell has two alleles per chromosome and allele 0 of
 * chromosome 2 consists of two fragments, i.e., [1,149] and [250,400].
 * The number of sampled cells depends on the random number distributions
 * of the standard library. Thus, the tests derive the coverages from
 * the maximum coverage that the sample supports without PCR amplification.
 */
struct ReadSimulatorFixture
{
    TemporaryDirectory tmp_dir;     //!< The directory of the simulation data
    std::filesystem::path reference;    //!< The reference genome FASTA file
    CLONES::Mutations::PhylogeneticForest forest;   //!< The phylogenetic forest

    //! The reference chromosome sequences
    std::map<CLONES::Mutations::ChromosomeId, std::string> reference_sequences;
    size_t num_of_cells;            //!< The number of sampled cells

    //! The chromosome sizes
    static constexpr CLONES::Mutations::ChrPosition chr_sizes[] = {300, 400};

    //! The deletion in chromosome 2
    static constexpr CLONES::Mutations::ChrPosition deletion_begin = 150,
                                                    deletion_length = 100;

    //! The read size
    static constexpr size_t read_size = 10;

    /**
     * @brief Write a random reference genome
     *
     * The indexed FASTA reader requires all the lines of a sequence, but
     * the last one, to have the same length.
     *
     * @param path is the path of the FASTA file
     * @param chr_sizes is the map associating chromosome names and sizes
     * @return the map associating chromosome identifiers and sequences
     */
    static std::map<CLONES::Mutations::ChromosomeId, std::string>
    write_reference(const std::filesystem::path& path,
                    const std::map<std::string, size_t>& chr_sizes)
    {
        std::map<CLONES::Mutations::ChromosomeId, std::string> sequences;

        const size_t line_size = 60;

        // the output of `std::mt19937_64` is defined by the standard, while
        // that of `std::uniform_int_distribution` depends on the library
        std::mt19937_64 generator(0);

        std::ofstream FASTA_stream(path);
        for (const auto& [name, size] : chr_sizes) {
            auto& sequence = sequences[CLONES::Mutations::GenomicPosition::stochr(name)];

            FASTA_stream << ">" << name << " dna:chromosome chromosome:GRCh38:"
                         << name << ":1:" << size << ":1 REF";
            for (size_t i=0; i<size; ++i) {
                if (i % line_size == 0) {
                    FASTA_stream << std::endl;
                }
                sequence.push_back("ACGT"[generator() % 4]);
                FASTA_stream << sequence.back();
            }
            FASTA_stream << std::endl;
        }

        return sequences;
    }

    ReadSimulatorFixture():
        reference{tmp_dir.path() / "reference.fasta"}
    {
        using namespace CLONES;
        using namespace CLONES::Mutants;
        using namespace CLONES::Mutants::Evolutions;
        using namespace CLONES::Mutations;

        reference_sequences = write_reference(reference, {{"1", chr_sizes[0]},
                                                          {"2", chr_sizes[1]}});

        TissueSimulation simulation(tmp_dir.path() / "tissue", 0);

        simulation.set_tissue("Liver", {100, 100})
                  .add_mutant("A");

        auto& species = simulation.tissue().get_species("A");
        species.set_rate(CellEventType::DEATH, 0.01)
               .set_rate(CellEventType::DUPLICATION, 0.2);

        simulation.place_cell(species, {50, 50});
        simulation.death_activation_level = 100;

        TimeTest done(40);
        simulation.run(done);

        simulation.sample_tissue(SampleSpecification("S", RectangleSet({40, 40}, {60, 60})));

        const DescendantForest descendant_forest(simulation);

        auto context_index = ContextIndex<>::build_index(reference);
        auto rs_index = RSIndex::build_index(reference, 50, 1000000, 0);

        const GenomeMutations germline(context_index.get_chromosome_regions(), 2);

        MutationalProperties mutational_properties;
        mutational_properties.add_mutant("A", PassengerRates(0, 0, 0), {},
                                         {CNA(GenomicPosition(2, deletion_begin), deletion_length,
                                              CNA::Type::DELETION, 0)});

        // no SID is placed, but the engine requires the pre-neoplastic signatures
        const std::map<std::string, SBSSignature> SBS_signatures{{"SBS1", SBSSignature()}};
        const std::map<std::string, IDSignature> ID_signatures{{"ID1", IDSignature()}};

        MutationEngine<> engine(context_index, rs_index, SBS_signatures, ID_signatures,
                                mutational_properties, germline, DriverStorage());

        forest = engine.place_mutations(descendant_forest, 0, 0);

        num_of_cells = forest.num_of_leaves();

        // the tests require high coverages
        BOOST_REQUIRE_GE(num_of_cells, 50);
    }

    /**
     * @brief Trim target regions to the chromosomes
     *
     * @param target_regions are the target regions
     * @return the target regions trimmed to the chromosome ends. The
     *   regions beyond the chromosome ends are dropped.
     */
    static std::vector<std::pair<CLONES::Mutations::ChromosomeId,
                                 std::pair<size_t, size_t>>>
    trim(const std::vector<CLONES::Mutations::GenomicRegion>& target_regions)
    {
        std::vector<std::pair<CLONES::Mutations::ChromosomeId,
                              std::pair<size_t, size_t>>> trimmed;
        for (const auto& region : target_regions) {
            const auto chr_id = region.get_chromosome_id();
            const size_t chr_size = chr_sizes[chr_id-1];
            if (region.begin() <= chr_size) {
                trimmed.push_back({chr_id, {region.begin(),
                                            std::min(static_cast<size_t>(region.end()), chr_size)}});
            }
        }

        return trimmed;
    }

    /**
     * @brief Get the sample DNA quantity in target regions
     *
     * Every sampled cell has two alleles per chromosome, but allele 0 of
     * chromosome 2 lacks the deleted region.
     *
     * @param target_regions are the target regions
     * @return the number of bases in the target regions of all the sampled cells
     */
    size_t get_sample_DNA(const std::vector<CLONES::Mutations::GenomicRegion>& target_regions) const
    {
        const size_t deletion_end = deletion_begin + deletion_length - 1;

        size_t cell_DNA{0};
        for (const auto& [chr_id, region] : trim(target_regions)) {
            const auto& [begin, end] = region;

            cell_DNA += 2*(end - begin + 1);
            if (chr_id == 2 && begin <= deletion_end && deletion_begin <= end) {
                cell_DNA -= std::min(end, deletion_end) - std::max(begin, static_cast<size_t>(deletion_begin)) + 1;
            }
        }

        return num_of_cells * cell_DNA;
    }

    /**
     * @brief Get the total size of target regions
     *
     * @param target_regions are the target regions
     * @return the number of reference bases in the target regions
     */
    static size_t get_target_size(const std::vector<CLONES::Mutations::GenomicRegion>& target_regions)
    {
        size_t target_size{0};
        for (const auto& [chr_id, region] : trim(target_regions)) {
            target_size += region.second - region.first + 1;
        }

        return target_size;
    }

    /**
     * @brief Get the maximum coverage reachable without PCR amplification
     *
     * @param target_regions are the target regions
     * @return the maximum coverage that the sample supports over `target_regions`
     */
    double get_max_coverage(const std::vector<CLONES::Mutations::GenomicRegion>& target_regions) const
    {
        return static_cast<double>(get_sample_DNA(target_regions))
                    / get_target_size(target_regions);
    }

    /**
     * @brief Get a read simulator that writes SAM files
     *
     * @param name is the name of the output subdirectory
     * @return a single-read simulator writing its SAM files in `name`
     */
    CLONES::Mutations::SequencingSimulations::ReadSimulator<>
    get_simulator(const std::string& name) const
    {
        using namespace CLONES::Mutations::SequencingSimulations;

        ReadSimulator<> simulator(tmp_dir.path() / name, reference, read_size);

        simulator.enable_SAM_writing(true);

        return simulator;
    }

    /**
     * @brief Get a read simulator that amplifies the library by PCR and writes SAM files
     *
     * @param name is the name of the output subdirectory
     * @param num_of_PCR_cycles is the number of PCR cycles
     * @param PCR_efficiency is the probability that a fragment is duplicated
     *    during a PCR cycle
     * @param PCR_error_rate is the PCR error rate
     * @return a single-read simulator writing its SAM files in `name`
     */
    CLONES::Mutations::SequencingSimulations::ReadSimulator<>
    get_simulator(const std::string& name, const size_t num_of_PCR_cycles,
                  const double PCR_efficiency, const double PCR_error_rate) const
    {
        using namespace CLONES::Mutations::SequencingSimulations;

        ReadSimulator<> simulator(tmp_dir.path() / name, reference, read_size,
                                  num_of_PCR_cycles, PCR_efficiency, PCR_error_rate);

        simulator.enable_SAM_writing(true);

        return simulator;
    }

    /**
     * @brief A read in a SAM file
     */
    struct SAMRead
    {
        std::string template_name;                  //!< The template name, i.e., QNAME
        CLONES::Mutations::ChromosomeId chr_id;     //!< The chromosome identifier
        CLONES::Mutations::ChrPosition begin;       //!< The first aligned position
        CLONES::Mutations::ChrPosition end;         //!< The last aligned position
        std::string CIGAR;                          //!< The CIGAR string
        std::string sequence;                       //!< The read sequence
        size_t Hamming_distance;                    //!< The value of the NM tag
        std::string cell;                           //!< The value of the CB tag

        /**
         * @brief Compare two reads
         *
         * @param other is the read to be compared with this one
         * @return `true` if and only if this read precedes `other` in the
         *    lexicographic order of chromosome, position, and sequence
         */
        bool operator<(const SAMRead& other) const
        {
            return std::tie(chr_id, begin, sequence)
                        < std::tie(other.chr_id, other.begin, other.sequence);
        }
    };

    /**
     * @brief Read all the reads in the SAM files of a directory
     *
     * @param name is the name of the output subdirectory
     * @param match_reference is a flag requiring the reads to match the
     *    reference
     * @return the reads in the SAM files of `name`
     */
    std::vector<SAMRead> get_reads(const std::string& name,
                                   const bool match_reference=true) const
    {
        using namespace CLONES::Mutations;

        std::vector<SAMRead> reads;
        for (const auto& entry : std::filesystem::directory_iterator(tmp_dir.path() / name)) {
            if (entry.path().extension() != ".sam") {
                continue;
            }

            std::ifstream SAM_stream(entry.path());
            std::string line;
            while (std::getline(SAM_stream, line)) {
                if (line.empty() || line[0] == '@') {
                    continue;
                }

                // QNAME FLAG RNAME POS MAPQ CIGAR RNEXT PNEXT TLEN SEQ ...
                std::istringstream line_stream(line);
                std::string qname, flag, rname, mapq, cigar, rnext, pnext, tlen, seq;
                ChrPosition pos;
                line_stream >> qname >> flag >> rname >> pos >> mapq >> cigar
                            >> rnext >> pnext >> tlen >> seq;

                // the tags follow the quality string
                std::string qual, tag;
                size_t NM{0};
                std::string cell;
                line_stream >> qual;
                while (line_stream >> tag) {
                    if (tag.starts_with("NM:i:")) {
                        NM = std::stoul(tag.substr(5));
                    } else if (tag.starts_with("CB:Z:")) {
                        cell = tag.substr(5);
                    }
                }

                // the forest has no SIDs: without sequencing and PCR errors,
                // the reads match the reference
                if (match_reference) {
                    BOOST_REQUIRE_EQUAL(cigar, std::to_string(seq.size()) + "M");
                }

                reads.push_back({qname, GenomicPosition::stochr(rname), pos,
                                 static_cast<ChrPosition>(pos + seq.size() - 1),
                                 cigar, seq, NM, cell});
            }
        }

        return reads;
    }
};

/**
 * @brief Get an error-less sequencer
 *
 * @return a reference to an error-less sequencer
 */
CLONES::Sequencers::Illumina::ErrorLessSequencer<>& sequencer()
{
    static CLONES::Sequencers::Illumina::ErrorLessSequencer<> errorless_sequencer;

    return errorless_sequencer;
}

BOOST_FIXTURE_TEST_SUITE(target_regions, ReadSimulatorFixture)

BOOST_AUTO_TEST_CASE(default_target_regions)
{
    using namespace CLONES::Mutations::SequencingSimulations;

    std::ostringstream progress_stream;

    // by default, the whole chromosomes are targeted
    auto simulator = get_simulator("default");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, {1, 2}, 5, false, 1.0,
                                     true, true, "chr_", false, false,
                                     progress_stream, true));

    std::set<CLONES::Mutations::ChromosomeId> chr_ids;
    for (const auto& read : get_reads("default")) {
        chr_ids.insert(read.chr_id);
    }

    BOOST_CHECK(chr_ids.count(1) > 0);
    BOOST_CHECK(chr_ids.count(2) > 0);
}

BOOST_AUTO_TEST_CASE(reads_in_target_regions)
{
    using namespace CLONES::Mutations;

    // target regions partially beyond the chromosome end, or completely
    // beyond it, are trimmed or dropped
    const std::vector<GenomicRegion> target_regions{{1, 50, 120}, {1, 250, 400},
                                                    {2, 80, 200}, {2, 500, 600}};

    std::ostringstream progress_stream;

    const double coverage = get_max_coverage(target_regions) / 5;

    auto simulator = get_simulator("targets");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, {1, 2}, coverage,
                                     false, 1.0, true, true, "chr_", false, false,
                                     progress_stream, true));

    const auto reads = get_reads("targets");

    BOOST_REQUIRE_GT(reads.size(), 0);

    for (const auto& read : reads) {
        const bool in_a_target = std::any_of(target_regions.begin(), target_regions.end(),
                                             [&read](const GenomicRegion& region) {
                                                 return region.get_chromosome_id() == read.chr_id
                                                        && region.begin() <= read.begin
                                                        && read.end <= region.end();
                                             });

        BOOST_TEST_CONTEXT("read on chr " << static_cast<int>(read.chr_id) << " ["
                                          << read.begin << "," << read.end << "]") {
            BOOST_CHECK(in_a_target);
        }
    }
}

BOOST_AUTO_TEST_CASE(target_regions_spanning_fragments)
{
    using namespace CLONES::Mutations;

    // the target region of chromosome 2 spans both the fragments of allele 0
    // and the deleted region between them
    const GenomicRegion chr2_target{2, 50, 350};

    std::ostringstream progress_stream;

    const double coverage = 0.8 * get_max_coverage({chr2_target});

    auto simulator = get_simulator("spanning");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, {chr2_target}, {2}, coverage,
                                     false, 1.0, true, true, "chr_", false, false,
                                     progress_stream, true));

    std::map<ChrPosition, size_t> depth;
    for (const auto& read : get_reads("spanning")) {
        for (auto pos = read.begin; pos <= read.end; ++pos) {
            ++depth[pos];
        }
    }

    auto mean_depth = [&depth](const ChrPosition begin, const ChrPosition end) {
        double sum{0};
        for (auto pos = begin; pos <= end; ++pos) {
            sum += depth[pos];
        }
        return sum / (end - begin + 1);
    };

    // avoid the positions closer than a read to the fragment ends
    const auto deletion_end = deletion_begin + deletion_length - 1;
    const double flanking_depth = (mean_depth(chr2_target.begin() + read_size, deletion_begin - read_size)
                                   + mean_depth(deletion_end + read_size, chr2_target.end() - read_size)) / 2;
    const double deleted_depth = mean_depth(deletion_begin + read_size, deletion_end - read_size);

    // allele 1 is the only one covering the deleted region, while both the
    // alleles cover the flanking regions, so the depth ratio is about 1/2
    // (slightly less, because reads cannot begin in the last positions of
    // the shorter fragments of allele 0). Reads of allele 0 in the deleted
    // region would make the two depths equal.
    BOOST_REQUIRE_GT(flanking_depth, 0);
    BOOST_CHECK_GT(deleted_depth / flanking_depth, 0.4);
    BOOST_CHECK_LT(deleted_depth / flanking_depth, 0.6);
}

BOOST_AUTO_TEST_CASE(not_enough_DNA)
{
    using namespace CLONES::Mutations;
    using namespace CLONES::Mutations::SequencingSimulations;

    const GenomicRegion chr2_target{2, 50, 350};

    std::ostringstream progress_stream;

    // the sample does not contain enough DNA to slightly exceed the maximum
    // coverage without PCR amplification
    auto simulator = get_simulator("not_enough");
    BOOST_CHECK_THROW(simulator(sequencer(), forest, {chr2_target}, {2},
                                1.01 * get_max_coverage({chr2_target}),
                                false, 1.0, true, true, "chr_", false, false,
                                progress_stream, true),
                      NotEnoughDNA);

    // the default target regions, i.e., the whole chromosomes, behave in the same way
    const std::vector<GenomicRegion> whole_genome{{1, 1, chr_sizes[0]}, {2, 1, chr_sizes[1]}};

    auto default_simulator = get_simulator("not_enough_default");
    BOOST_CHECK_THROW(default_simulator(sequencer(), forest, {1, 2},
                                        1.01 * get_max_coverage(whole_genome), false, 1.0,
                                        true, true, "chr_", false, false,
                                        progress_stream, true),
                      NotEnoughDNA);
}

BOOST_AUTO_TEST_CASE(templates_bounded_by_sample_DNA)
{
    using namespace CLONES::Mutations;

    const GenomicRegion chr2_target{2, 50, 350};

    std::ostringstream progress_stream;

    // a coverage close to the maximum one is reachable and the number of
    // templates never exceeds those available in the sample
    auto simulator = get_simulator("bounded");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, {chr2_target}, {2},
                                     0.99 * get_max_coverage({chr2_target}),
                                     false, 1.0, true, true, "chr_", false, false,
                                     progress_stream, true));

    // each base in the target can be sequenced at most once per allele, so the
    // total size of the reads cannot exceed the sample DNA in the target
    size_t total_read_size{0};
    for (const auto& read : get_reads("bounded")) {
        BOOST_CHECK_EQUAL(read.chr_id, 2);
        total_read_size += read.end - read.begin + 1;
    }

    BOOST_CHECK_GT(total_read_size, 0);
    BOOST_CHECK_LE(total_read_size, get_sample_DNA({chr2_target}));
}

BOOST_AUTO_TEST_SUITE_END()

/**
 * @brief Check whether reads lay in expanded target regions
 *
 * Every read must lay in one of the target regions expanded by
 * `begin_offset` and `end_offset`, i.e., in
 * [`begin`+`begin_offset`, `end`+`end_offset`], and in its chromosome.
 *
 * @param reads are the reads to be checked
 * @param target_regions are the original target regions
 * @param begin_offset is the offset of the target region begins
 * @param end_offset is the offset of the target region ends
 */
void check_reads_in_expanded_targets(const std::vector<ReadSimulatorFixture::SAMRead>& reads,
                                     const std::vector<CLONES::Mutations::GenomicRegion>& target_regions,
                                     const int begin_offset, const int end_offset)
{
    using namespace CLONES::Mutations;

    for (const auto& read : reads) {
        const bool in_a_target = std::any_of(target_regions.begin(), target_regions.end(),
                                             [&](const GenomicRegion& region) {
                                                 const long long begin = region.begin();
                                                 const long long end = region.end();

                                                 return region.get_chromosome_id() == read.chr_id
                                                        && begin + begin_offset <= read.begin
                                                        && read.end <= end + end_offset;
                                             });

        BOOST_TEST_CONTEXT("read on chr " << static_cast<int>(read.chr_id) << " ["
                                          << read.begin << "," << read.end << "]") {
            BOOST_CHECK(in_a_target);
            BOOST_CHECK_GE(read.begin, 1);
            BOOST_CHECK_LE(read.end, ReadSimulatorFixture::chr_sizes[read.chr_id-1]);
        }
    }
}

BOOST_FIXTURE_TEST_SUITE(target_border_fluctuation, ReadSimulatorFixture)

BOOST_AUTO_TEST_CASE(null_fluctuation)
{
    using namespace CLONES::Mutations;

    // a fluctuation distribution that always returns 0 must behave as
    // the version of the method that does not take it
    const std::vector<GenomicRegion> target_regions{{1, 50, 120}, {1, 250, 400},
                                                    {2, 80, 200}, {2, 500, 600}};

    std::ostringstream progress_stream;

    const double coverage = get_max_coverage(target_regions) / 5;

    std::uniform_int_distribution<int> fluct_dist(0, 0);

    auto simulator = get_simulator("null_fluct");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, fluct_dist,
                                     {1, 2}, coverage, false, 1.0, true, true, "chr_",
                                     false, false, progress_stream, true));

    const auto reads = get_reads("null_fluct");

    BOOST_REQUIRE_GT(reads.size(), 0);

    check_reads_in_expanded_targets(reads, target_regions, 0, 0);
}

BOOST_AUTO_TEST_CASE(reads_within_fluctuated_borders)
{
    using namespace CLONES::Mutations;

    // the target regions are far enough from the chromosome ends and from
    // one another for their expansion to be neither trimmed nor merged
    const std::vector<GenomicRegion> target_regions{{1, 100, 150}, {1, 220, 260},
                                                    {2, 280, 330}};
    const int max_fluct = 20;

    std::ostringstream progress_stream;

    const double coverage = get_max_coverage(target_regions) / 5;

    std::uniform_int_distribution<int> fluct_dist(0, max_fluct);

    auto simulator = get_simulator("fluct");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, fluct_dist,
                                     {1, 2}, coverage, false, 1.0, true, true, "chr_",
                                     false, false, progress_stream, true));

    const auto reads = get_reads("fluct");

    BOOST_REQUIRE_GT(reads.size(), 0);

    // no read lays beyond the maximum fluctuation of the borders
    check_reads_in_expanded_targets(reads, target_regions, -max_fluct, max_fluct);

    // the borders actually fluctuate: some reads cross the original
    // begins and some reads cross the original ends
    size_t crossing_begin{0}, crossing_end{0};
    for (const auto& read : reads) {
        for (const auto& region : target_regions) {
            if (region.get_chromosome_id() != read.chr_id) {
                continue;
            }
            if (read.begin < region.begin() && region.begin() <= read.begin + max_fluct) {
                ++crossing_begin;
            }
            if (region.end() < read.end && read.end <= region.end() + max_fluct) {
                ++crossing_end;
            }
        }
    }

    BOOST_CHECK_GT(crossing_begin, 0);
    BOOST_CHECK_GT(crossing_end, 0);
}

BOOST_AUTO_TEST_CASE(negative_fluctuation)
{
    using namespace CLONES::Mutations;

    // a negative fluctuation shrinks the target regions
    const std::vector<GenomicRegion> target_regions{{1, 100, 200}, {2, 280, 380}};
    const int fluct = -10;

    std::ostringstream progress_stream;

    const double coverage = get_max_coverage(target_regions) / 5;

    std::uniform_int_distribution<int> fluct_dist(fluct, fluct);

    auto simulator = get_simulator("negative_fluct");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, fluct_dist,
                                     {1, 2}, coverage, false, 1.0, true, true, "chr_",
                                     false, false, progress_stream, true));

    const auto reads = get_reads("negative_fluct");

    BOOST_REQUIRE_GT(reads.size(), 0);

    check_reads_in_expanded_targets(reads, target_regions, -fluct, fluct);
}

BOOST_AUTO_TEST_CASE(fluctuation_at_chromosome_ends)
{
    using namespace CLONES::Mutations;

    // the expanded target regions exceed the chromosome ends
    const std::vector<GenomicRegion> target_regions{{1, 1, 40}, {1, 270, 300},
                                                    {2, 10, 40}, {2, 370, 400}};
    const int max_fluct = 50;

    std::ostringstream progress_stream;

    const double coverage = get_max_coverage(target_regions) / 5;

    std::uniform_int_distribution<int> fluct_dist(0, max_fluct);

    auto simulator = get_simulator("fluct_ends");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, fluct_dist,
                                     {1, 2}, coverage, false, 1.0, true, true, "chr_",
                                     false, false, progress_stream, true));

    const auto reads = get_reads("fluct_ends");

    BOOST_REQUIRE_GT(reads.size(), 0);

    // the reads stay in the chromosomes
    check_reads_in_expanded_targets(reads, target_regions, -max_fluct, max_fluct);

    std::set<ChromosomeId> chr_ids;
    size_t total_read_size{0};
    for (const auto& read : reads) {
        chr_ids.insert(read.chr_id);
        total_read_size += read.end - read.begin + 1;
    }

    BOOST_CHECK(chr_ids.count(1) > 0);
    BOOST_CHECK(chr_ids.count(2) > 0);

    // the expansions trimmed by the chromosome ends must not reduce the
    // number of reads, which only depends on the aimed coverage
    const double expected_read_size = coverage * get_target_size(target_regions);

    BOOST_CHECK_GT(total_read_size, 0.9 * expected_read_size);
    BOOST_CHECK_LT(total_read_size, 1.1 * expected_read_size);
}

BOOST_AUTO_TEST_CASE(fluctuation_preserves_chromosome_balance)
{
    using namespace CLONES::Mutations;

    // two equally sized target regions whose expansions are fully contained
    // in both the alleles of their chromosomes, i.e., chromosome 1 and the
    // fragment [250,400] of allele 0 in chromosome 2
    const std::vector<GenomicRegion> target_regions{{1, 130, 170}, {2, 300, 340}};
    const int max_fluct = 50;

    std::ostringstream progress_stream;

    const double coverage = get_max_coverage(target_regions) / 5;

    std::uniform_int_distribution<int> fluct_dist(0, max_fluct);

    auto simulator = get_simulator("fluct_balance");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, fluct_dist,
                                     {1, 2}, coverage, false, 1.0, true, true, "chr_",
                                     false, false, progress_stream, true));

    const auto reads = get_reads("fluct_balance");

    check_reads_in_expanded_targets(reads, target_regions, -max_fluct, max_fluct);

    std::map<ChromosomeId, size_t> num_of_reads;
    for (const auto& read : reads) {
        ++num_of_reads[read.chr_id];
    }

    // the targets contain the same sample DNA, so the reads must be evenly
    // split between the chromosomes, independently of the order in which
    // the chromosomes are processed
    BOOST_REQUIRE_GT(num_of_reads[1], 0);
    BOOST_REQUIRE_GT(num_of_reads[2], 0);

    const double ratio = static_cast<double>(num_of_reads[2]) / num_of_reads[1];

    BOOST_CHECK_GT(ratio, 2.0/3);
    BOOST_CHECK_LT(ratio, 1.5);
}

BOOST_AUTO_TEST_CASE(overlapping_expanded_targets)
{
    using namespace CLONES::Mutations;

    // the target regions are disjoint, but their expansions always overlap
    const std::vector<GenomicRegion> target_regions{{1, 100, 140}, {1, 145, 185}};
    const int min_fluct = 10, max_fluct = 30;

    std::ostringstream progress_stream;

    // a high coverage makes the reads densely tile the alleles
    const double coverage = 0.9 * get_max_coverage(target_regions);

    std::uniform_int_distribution<int> fluct_dist(min_fluct, max_fluct);

    auto simulator = get_simulator("fluct_overlap");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, fluct_dist,
                                     {1}, coverage, false, 1.0, true, true, "chr_",
                                     false, false, progress_stream, true));

    const auto reads = get_reads("fluct_overlap");

    BOOST_REQUIRE_GT(reads.size(), 0);

    check_reads_in_expanded_targets(reads, target_regions, -max_fluct, max_fluct);

    // every cell has two copies of chromosome 1 and the bases in the overlap
    // of the expanded targets are sequenced at most once per allele, so
    // no position is covered by more than two reads of the same cell
    std::map<std::string, std::map<ChrPosition, size_t>> cell_depth;
    size_t total_read_size{0};
    for (const auto& read : reads) {
        BOOST_REQUIRE(!read.cell.empty());

        auto& depth = cell_depth[read.cell];
        for (auto pos = read.begin; pos <= read.end; ++pos) {
            ++depth[pos];
        }
        total_read_size += read.end - read.begin + 1;
    }

    size_t max_depth{0};
    for (const auto& [cell, depth] : cell_depth) {
        for (const auto& [pos, value] : depth) {
            max_depth = std::max(max_depth, value);
        }
    }

    BOOST_CHECK_LE(max_depth, 2);

    // the overlap of the expanded targets does not change the number of reads
    const double expected_read_size = coverage * get_target_size(target_regions);

    BOOST_CHECK_GT(total_read_size, 0.9 * expected_read_size);
    BOOST_CHECK_LT(total_read_size, 1.1 * expected_read_size);
}

BOOST_AUTO_TEST_CASE(fluctuation_preserves_coverage)
{
    using namespace CLONES::Mutations;

    const std::vector<GenomicRegion> target_regions{{1, 100, 200}};
    const int max_fluct = 20;

    std::ostringstream progress_stream;

    const double coverage = get_max_coverage(target_regions) / 2;

    std::uniform_int_distribution<int> fluct_dist(0, max_fluct);

    auto simulator = get_simulator("fluct_coverage");
    BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, target_regions, fluct_dist,
                                     {1}, coverage, false, 1.0, true, true, "chr_",
                                     false, false, progress_stream, true));

    size_t total_read_size{0};
    for (const auto& read : get_reads("fluct_coverage")) {
        total_read_size += read.end - read.begin + 1;
    }

    // the border fluctuation moves the reads, but it does not change
    // their number, which only depends on the aimed coverage
    const double expected_read_size = coverage * get_target_size(target_regions);

    BOOST_CHECK_GT(total_read_size, 0.9 * expected_read_size);
    BOOST_CHECK_LT(total_read_size, 1.1 * expected_read_size);
}

BOOST_AUTO_TEST_SUITE_END()

/**
 * @brief A fixture to test PCR amplification
 *
 * The tests sequence the region [50,350] of chromosome 2 at one fifth of
 * the maximum coverage that the sample supports without PCR amplification.
 * The forest has no SIDs and the sequencer adds no errors, so the read
 * mismatches are PCR errors.
 */
struct PCRFixture : public ReadSimulatorFixture
{
    const CLONES::Mutations::GenomicRegion target;   //!< The target region
    const double coverage;                          //!< The aimed coverage

    PCRFixture():
        ReadSimulatorFixture(), target{2, 50, 350},
        coverage{get_max_coverage({target})/5}
    {}

    /**
     * @brief Sequence the target region
     *
     * @param simulator is the read simulator
     * @param name is the name of the simulator output subdirectory
     * @return the reads in the SAM files of `name`
     */
    std::vector<SAMRead>
    sequence(CLONES::Mutations::SequencingSimulations::ReadSimulator<>& simulator,
             const std::string& name) const
    {
        std::ostringstream progress_stream;

        BOOST_REQUIRE_NO_THROW(simulator(sequencer(), forest, {target}, {2}, coverage,
                                         false, 1.0, true, true, "chr_", false, false,
                                         progress_stream, true));

        return get_reads(name, false);
    }

    /**
     * @brief Sequence the target region without PCR amplification
     *
     * @param name is the name of the simulator output subdirectory
     * @return the reads in the SAM files of `name`
     */
    std::vector<SAMRead> sequence(const std::string& name) const
    {
        auto simulator = get_simulator(name);

        return sequence(simulator, name);
    }

    /**
     * @brief Sequence the target region after PCR amplification
     *
     * @param name is the name of the simulator output subdirectory
     * @param num_of_PCR_cycles is the number of PCR cycles
     * @param PCR_efficiency is the PCR efficiency
     * @param PCR_error_rate is the PCR error rate
     * @return the reads in the SAM files of `name`
     */
    std::vector<SAMRead> sequence(const std::string& name, const size_t num_of_PCR_cycles,
                                  const double PCR_efficiency, const double PCR_error_rate) const
    {
        auto simulator = get_simulator(name, num_of_PCR_cycles, PCR_efficiency,
                                       PCR_error_rate);

        return sequence(simulator, name);
    }

    /**
     * @brief Count the reads beginning in each position
     *
     * Without errors in the sequencer, the PCR copies of a single-read
     * template begin in the same position of the template.
     *
     * @param reads are the reads
     * @return the map associating every position to the number of reads
     *    beginning in it
     */
    static std::map<std::pair<CLONES::Mutations::ChromosomeId,
                              CLONES::Mutations::ChrPosition>, size_t>
    count_by_position(const std::vector<SAMRead>& reads)
    {
        std::map<std::pair<CLONES::Mutations::ChromosomeId,
                           CLONES::Mutations::ChrPosition>, size_t> counts;
        for (const auto& read : reads) {
            ++counts[{read.chr_id, read.begin}];
        }

        return counts;
    }

    /**
     * @brief Check that a number of templates is close to the expected one
     *
     * The PCR random draws change the template placement, and the templates
     * that do not fit in the genome fragments are dropped. Hence, the number
     * of templates slightly changes when PCR is enabled.
     *
     * @param num_of_templates is the number of templates
     * @param expected is the number of templates without PCR
     */
    static void check_num_of_templates(const double num_of_templates, const size_t expected)
    {
        BOOST_CHECK_SMALL(num_of_templates - expected, 0.01 * expected);
    }

    /**
     * @brief Count the mismatches of a read and check that they are PCR errors
     *
     * PCR switch errors are transitions, i.e., A<->G and C<->T. This
     * method also checks that the read NM tag reports the mismatches.
     *
     * @param read is the read
     * @return the number of read bases that differ from the reference
     */
    size_t count_PCR_errors(const SAMRead& read) const
    {
        const auto& chr_sequence = reference_sequences.at(read.chr_id);

        size_t mismatches{0};
        for (size_t i=0; i<read.sequence.size(); ++i) {
            const char ref_base = chr_sequence[read.begin-1+i];
            const char base = read.sequence[i];

            if (base != ref_base) {
                ++mismatches;

                const std::set<std::pair<char, char>> transitions{{'A', 'G'}, {'G', 'A'},
                                                                  {'C', 'T'}, {'T', 'C'}};
                BOOST_TEST_CONTEXT("read on chr " << static_cast<int>(read.chr_id)
                                   << " [" << read.begin << "," << read.end << "], base "
                                   << i << ": " << ref_base << "->" << base) {
                    BOOST_CHECK(transitions.contains({ref_base, base}));
                }
            }
        }

        BOOST_CHECK_EQUAL(read.Hamming_distance, mismatches);

        return mismatches;
    }
};

BOOST_FIXTURE_TEST_SUITE(PCR, PCRFixture)

BOOST_AUTO_TEST_CASE(no_PCR_cycles)
{
    // without PCR cycles, the PCR efficiency and error rate are irrelevant
    auto reads = sequence("no_PCR");
    auto zero_cycle_reads = sequence("zero_cycles", 0, 0.3, 0.2);

    BOOST_REQUIRE_GT(reads.size(), 0);

    std::sort(reads.begin(), reads.end());
    std::sort(zero_cycle_reads.begin(), zero_cycle_reads.end());

    BOOST_REQUIRE_EQUAL(zero_cycle_reads.size(), reads.size());
    for (size_t i=0; i<reads.size(); ++i) {
        BOOST_CHECK(!(reads[i] < zero_cycle_reads[i]) && !(zero_cycle_reads[i] < reads[i]));
    }
}

BOOST_AUTO_TEST_CASE(full_efficiency)
{
    const size_t num_of_templates = sequence("no_PCR").size();

    // every PCR cycle duplicates every fragment
    for (size_t num_of_cycles=1; num_of_cycles<=3; ++num_of_cycles) {
        const std::string name = "full_" + std::to_string(num_of_cycles);
        const size_t num_of_copies = size_t{1} << num_of_cycles;

        BOOST_TEST_CONTEXT(num_of_cycles << " PCR cycles") {
            const auto reads = sequence(name, num_of_cycles, 1.0, 0.01);

            // every template contributes `num_of_copies` reads to its position
            for (const auto& [position, count] : count_by_position(reads)) {
                BOOST_CHECK_EQUAL(count % num_of_copies, 0);
            }

            BOOST_CHECK_EQUAL(reads.size() % num_of_copies, 0);
            check_num_of_templates(static_cast<double>(reads.size()) / num_of_copies,
                                   num_of_templates);
        }
    }
}

BOOST_AUTO_TEST_CASE(null_efficiency)
{
    const size_t num_of_templates = sequence("no_PCR").size();

    // no fragment is duplicated, so the reads contain no PCR errors
    const auto reads = sequence("null_efficiency", 3, 0.0, 0.5);

    check_num_of_templates(reads.size(), num_of_templates);
    for (const auto& read : reads) {
        BOOST_CHECK_EQUAL(count_PCR_errors(read), 0);
    }
}

BOOST_AUTO_TEST_CASE(partial_efficiency)
{
    const size_t num_of_templates = sequence("no_PCR").size();

    const size_t num_of_cycles = 3;
    const double efficiency = 0.5;

    const auto reads = sequence("partial_efficiency", num_of_cycles, efficiency, 0.01);

    // the copies of a fragment evolve as a Galton-Watson process whose
    // offspring is 1 plus a Bernoulli variable of parameter `efficiency`
    const double mean = 1 + efficiency;
    const double variance = efficiency * (1 - efficiency);
    const double copies_mean = std::pow(mean, num_of_cycles);
    const double copies_variance = variance * std::pow(mean, num_of_cycles-1)
                                    * (copies_mean - 1) / (mean - 1);

    // the number of reads is within 5 standard deviations from its mean:
    // the tolerance also covers the small change in the number of templates
    BOOST_CHECK_SMALL(reads.size() - num_of_templates * copies_mean,
                      5 * std::sqrt(num_of_templates * copies_variance));
}

BOOST_AUTO_TEST_CASE(PCR_errors)
{
    const double error_rate = 0.05;

    // a single cycle duplicates every fragment once
    const auto reads = sequence("PCR_errors", 1, 1.0, error_rate);

    BOOST_REQUIRE_GT(reads.size(), 0);
    BOOST_REQUIRE_EQUAL(reads.size() % 2, 0);

    for (const auto& [position, count] : count_by_position(reads)) {
        BOOST_CHECK_EQUAL(count % 2, 0);
    }

    size_t num_of_errors{0}, error_free_reads{0};
    for (const auto& read : reads) {
        const size_t read_errors = count_PCR_errors(read);

        num_of_errors += read_errors;
        if (read_errors == 0) {
            ++error_free_reads;
        }
    }

    // the original fragments, i.e., half of the reads, contain no PCR errors
    BOOST_CHECK_GE(error_free_reads, reads.size()/2);

    // every base of the copies is altered with probability `error_rate`:
    // the number of errors is within 5 standard deviations from its mean
    const double num_of_copied_bases = (reads.size()/2) * read_size;
    BOOST_CHECK_SMALL(num_of_errors - num_of_copied_bases * error_rate,
                      5 * std::sqrt(num_of_copied_bases * error_rate * (1 - error_rate)));
}

BOOST_AUTO_TEST_CASE(null_error_rate)
{
    // the fragments are duplicated without errors
    const auto reads = sequence("null_error_rate", 2, 1.0, 0.0);

    BOOST_REQUIRE_GT(reads.size(), 0);
    for (const auto& [position, count] : count_by_position(reads)) {
        BOOST_CHECK_EQUAL(count % 4, 0);
    }
    for (const auto& read : reads) {
        BOOST_CHECK_EQUAL(count_PCR_errors(read), 0);
    }
}

BOOST_AUTO_TEST_CASE(distinct_template_names)
{
    // every PCR copy is a distinct template
    const auto reads = sequence("template_names", 2, 0.7, 0.01);

    std::set<std::string> template_names;
    for (const auto& read : reads) {
        BOOST_CHECK(template_names.insert(read.template_name).second);
    }
}

BOOST_AUTO_TEST_CASE(invalid_PCR_parameters)
{
    using namespace CLONES::Mutations::SequencingSimulations;

    // the output directory may exist: only invalid PCR parameters can make
    // the construction fail
    auto build = [this](const double PCR_efficiency, const double PCR_error_rate) {
        return ReadSimulator<>(tmp_dir.path() / "invalid_PCR", reference, read_size, 1,
                               PCR_efficiency, PCR_error_rate,
                               ReadSimulator<>::Mode::OVERWRITE);
    };

    // the PCR efficiency must be in [0,1]
    BOOST_CHECK_THROW(build(-0.1, 0.01), std::domain_error);
    BOOST_CHECK_THROW(build(1.1, 0.01), std::domain_error);
    BOOST_CHECK_NO_THROW(build(0.0, 0.01));
    BOOST_CHECK_NO_THROW(build(1.0, 0.01));

    // the PCR error rate must be in [0,1)
    BOOST_CHECK_THROW(build(0.5, -0.1), std::domain_error);
    BOOST_CHECK_THROW(build(0.5, 1.0), std::domain_error);
    BOOST_CHECK_NO_THROW(build(0.5, 0.0));
}

BOOST_AUTO_TEST_SUITE_END()
