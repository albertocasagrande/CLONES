/**
 * @file read_simulator.hpp
 * @author Alberto Casagrande (alberto.casagrande@uniud.it)
 * @brief Defines classes to simulate sequencing
 * @version 1.47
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

#ifndef __CLONES_READ_SIMULATOR__
#define __CLONES_READ_SIMULATOR__

#include <list>
#include <set>
#include <map>
#include <string>
#include <sstream>
#include <filesystem>
#include <algorithm>
#include <cctype>
#include <random>
#include <ranges>
#include <memory>
#include <iomanip> // std::setw and std::setfill

#include "sid.hpp"
#include "genome_mutations.hpp"
#include "phylogenetic_forest.hpp"
#include "tissue_sample.hpp"

#include "fasta_chr_reader.hpp"

#include "progress_bar.hpp"
#include "variables.hpp"

#include "distributions.hpp"

#include "utils.hpp"
#include "error.hpp"

#include "sequencer.hpp"

#if WITH_MATPLOT
#include <matplot/matplot.h>
#endif // WITH_MATPLOT

namespace CLONES
{

namespace Mutations
{

/**
 * @brief The sequencing simulation namespace
 */

namespace SequencingSimulations
{

/**
 * @brief An exception to signal not enough DNA
 *
 * This class represents an exception that is thrown when
 * there is not enough DNA to satisfy a sequencing request.
 */
class NotEnoughDNA : public std::runtime_error
{
public:

    /**
     * @brief A constructor
     *
     * @param msg is the exception message
     */
    explicit NotEnoughDNA(const std::string msg);

    /**
     * @brief A constructor
     *
     * @param msg is the exception message
     */
    explicit NotEnoughDNA(const char* msg);
};

using BaseCoverage = uint16_t;

/**
 * @brief Sequencing targets
 *
 * The objects of this class store for each sample the number
 * and the kind of the wild-cell contaminants. Moreover, their
 * maintains a copy of the wild-cell genome mutations.
 */
class SequencingTargets
{
public:

    /**
     * @brief The sample target
     *
     * The object of this class store the number and the kind
     * of the wild-cell contaminants of a sample.
     */
    class SampleTarget
    {
    public:
        std::string sample_name;    //!< the name of the sample
        Mutants::Evolutions::TissueSampleId sample_id;  //!< the identifier of the sample

        size_t num_of_tumour_cells; //!< the number of tumour cells in the sample
        std::map<Mutants::CellId, size_t> num_of_wild_types;    //!< the number of wild-type cells per forest root

        /**
         * @brief The empty constructor
         */
        SampleTarget();

        /**
         * @brief A constructor
         *
         * This constructor takes the number of sample cells and computes the number
         * of wild-type cells needed to achieve a specified purity. The wild-type cells
         * may or may be not added with the pre-neoplastic mutations. In the later case,
         * the number of wild-type cells having the same pre-neoplastic mutations of
         * each forest root is randomly chosen by using a multinomial distribution
         * whose probabilities respect the ratio of the sample cells in each tree.
         *
         * @tparam RANDOM_GENERATOR is a random number generator type
         * @param[in,out] generator is a random number generator
         * @param[in] sample is the sample for which the target is built
         * @param[in] sample_cells_per_tree is a map associating to each forest root
         *      the number of sample in the corresponding subtree
         * @param[in] purity is the aimed sequencing purity
         * @param[in] with_pre_neoplastic_mutations is a Boolean flag enabling/disabling
         *      pre-neoplastic mutations from target
         */
        template<typename RANDOM_GENERATOR>
        SampleTarget(RANDOM_GENERATOR& generator,
                     const Mutants::Evolutions::TissueSample& sample,
                     const std::map<Mutants::CellId, size_t>& sample_cells_per_tree,
                     const double& purity, const bool with_pre_neoplastic_mutations=true):
            sample_name{sample.get_name()},
            sample_id{sample.get_id()}
        {
            size_t num_of_contaminants;
            if (purity>0) {
                num_of_tumour_cells = sample.get_cell_ids().size();
                num_of_contaminants = static_cast<size_t>(num_of_tumour_cells*(1-purity)/purity);
            } else {
                num_of_tumour_cells = 0;

                if (with_pre_neoplastic_mutations) {
                    num_of_contaminants = sample.get_cell_ids().size();
                } else {
                    num_of_contaminants = 1;
                }
            }

            if (!with_pre_neoplastic_mutations) {
                num_of_wild_types.emplace(EMBRYO_CELL_ID, num_of_contaminants);

                return;
            }

            auto missing_cells = sample.get_cell_ids().size();
            for (const auto& [root_id, num_of_cells]: sample_cells_per_tree) {
                const double prob = static_cast<double>(num_of_cells)/missing_cells;
                missing_cells -= num_of_cells;

                std::binomial_distribution<size_t> dist(num_of_contaminants, prob);
                const size_t contaminant_from_root = dist(generator);

                if (contaminant_from_root>0) {
                    num_of_contaminants -= contaminant_from_root;
                    num_of_wild_types.emplace(root_id, contaminant_from_root);
                }
            }
        }

        /**
         * @brief Build the target for a normal sample
         *
         * @return the target for a normal sample
         */
        static SampleTarget build_normal_sample_target();

        /**
         * @brief Get the number of cells in the sample target
         *
         * @return the number of cells in the sample target
         */
        size_t num_of_cells() const;
    };
private:
    PhylogeneticForest const* phylo_forest;  //!< A pointer to the phylogenetic forest

    double seq_purity;    //!< The aimed sequencing purity
    bool pre_neoplastic;  //!< A Boolean flag for pre-neoplastic mutation sequencing
    bool germinal;        //!< A Boolean flag for germinal mutation sequencing

    std::map<Mutants::CellId, CellGenomeMutations> wt_genomes;  //!< The tree wild-type cell somatic mutations
    std::map<Mutants::Evolutions::TissueSampleId, SampleTarget> target_map;  //!< The sample id-target map

    /**
     * @brief Build the map sample identifier-target
     *
     * @tparam RANDOM_GENERATOR is a random number generator type
     * @param[in,out] generator is a random number generator
     * @param[in] forest is a phylogenetic forest
     * @param[in] produce_normal_sample is a Boolean flag to add/avoid a normal sample
     * @param[in] purity is the aimed sequencing purity
     * @param[in] with_pre_neoplastic is a Boolean flag to add/avoid pre-neoplastic
     *      mutations
     * @return the map sample identifier-target
     */
    template<typename RANDOM_GENERATOR>
    static std::map<Mutants::Evolutions::TissueSampleId, SampleTarget>
    build_seq_target_map(RANDOM_GENERATOR& generator, const PhylogeneticForest& forest,
                         const bool& produce_normal_sample, const double& purity,
                         const bool& with_pre_neoplastic)
    {
        std::map<Mutants::Evolutions::TissueSampleId, SampleTarget> sample_targets;
        const auto cells_per_root = forest.count_cells_per_root();
        for (const auto& sample : forest.get_samples()) {
            sample_targets.emplace(sample.get_id(),
                                    SampleTarget{generator, sample,
                                                 cells_per_root.at(sample.get_id()),
                                                 purity, with_pre_neoplastic});
        }

        if (produce_normal_sample) {
            sample_targets.emplace(NORMAL_SAMPLE_ID,
                                   SampleTarget::build_normal_sample_target());
        }

        return sample_targets;
    }

    /**
     * @brief A constructor
     *
     * This method is not meant to be public because it assumes that wild-type genomes and
     * sample targets are consistent to the Boolean flag and the purity.
     *
     * @param[in] forest is the phylogenetic forest of the samples to be sequenced
     * @param[in] purity is the aimed purity
     * @param[in] with_pre_neoplastic is a Boolean flag to enable/avoid pre-neoplastic
     *      mutations
     * @param[in] with_germinal is a Boolean flag to enable/avoid pre-neoplastic
     *      mutations
     * @param[in,out] wild_type_genomes is a map associating each forest tree to the corresponding
     *      wild-type genome mutations
     * @param[in,out] sample_targets is a map associating each sample id to the corresponding
     *      sample target
     */
    SequencingTargets(const PhylogeneticForest& forest, const double& purity,
                      const bool& with_pre_neoplastic,
                      const bool& with_germinal,
                      std::map<Mutants::CellId, CellGenomeMutations>&& wild_type_genomes,
                      std::map<Mutants::Evolutions::TissueSampleId, SampleTarget>&& sample_targets);
public:

    /**
     * @brief Get the sequencing targets
     *
     * @tparam RANDOM_GENERATOR is a random number generator type
     * @param[in,out] generator is a random number generator
     * @param[in] forest is a phylogenetic forest
     * @param[in] produce_normal_sample is a Boolean flag to add/avoid a normal sample
     * @param[in] purity is the aimed sequencing purity
     * @param[in] with_pre_neoplastic_mutations is a Boolean flag to add/avoid
     *      pre-neoplastic mutations
     * @param[in] with_germinal is a Boolean flag to add/avoid germinal mutations
     * @return the sequencing target of the samples in the phylogenetic forest
     */
    template<typename RANDOM_GENERATOR>
    inline static SequencingTargets
    get_targets(RANDOM_GENERATOR& generator, const PhylogeneticForest& forest,
                const bool& produce_normal_sample, const double& purity,
                const bool with_pre_neoplastic_mutations=true,
                const bool with_germinal=true)
    {
        auto seq_target_map = build_seq_target_map(generator, forest, produce_normal_sample,
                                                   purity, with_pre_neoplastic_mutations);

        return {forest, purity, with_pre_neoplastic_mutations, with_germinal,
                forest.get_wild_type_genomes(with_pre_neoplastic_mutations, false),
                std::move(seq_target_map)};
    }

    /**
     * @brief The phylogenetic forest of the samples
     *
     * @return A constant reference to the phylogenetic forest of the samples
     */
    inline const PhylogeneticForest& forest() const
    {
        return *phylo_forest;
    }

    /**
     * @brief The aimed sequencing purity
     *
     * @return a constant reference to the aimed sequencing purity
     */
    inline const double& purity() const
    {
        return seq_purity;
    }

    /**
     * @brief Check whether pre-neoplastic mutations must be sequenced
     *
     * @return `true` if and only if pre-neoplastic mutations must be
     *      sequenced
     */
    inline const bool& with_pre_neoplastic() const
    {
        return pre_neoplastic;
    }
    /**
     * @brief Check whether germinal mutations must be sequenced
     *
     * @return `true` if and only if germinal mutations must be sequenced
     */
    inline const bool& with_germinal() const
    {
        return germinal;
    }

    /**
     * @brief Get the wild type genomes
     *
     * @return a constant reference to a map associating each tree to the
     *      corresponding wild-type mutations
     */
    inline const std::map<Mutants::CellId, CellGenomeMutations>& wild_type_genomes() const
    {
        return wt_genomes;
    }

    /**
     * @brief Get sample target map
     *
     * @return a constant reference to a map associating each sample id to the
     *      corresponding sample target
     */
    inline const std::map<Mutants::Evolutions::TissueSampleId, SampleTarget>&
    sample_targets() const
    {
        return target_map;
    }
};

/**
 * @brief Simulated sequencing chromosome statistics
 */
class ChrCoverage
{
    ChromosomeId chr_id;                //!< The chromosome id
    std::vector<BaseCoverage> coverage; //!< The chromosome base coverage
public:

    /**
     * @brief The empty constructor
     */
    ChrCoverage();

    /**
     * @brief A constructor
     *
     * @param[in] chromosome_id is the identifier of the chromosome whose coverage refer to
     * @param[in] size is the size of the chromosome whose coverage refer to
     */
    ChrCoverage(const ChromosomeId& chromosome_id, const GenomicRegion::Length& size);

    /**
     * @brief Increase the coverage of a region
     *
     * @param[in] begin_pos is the initial position of the region whose coverage must be increase
     * @param[in] read_size is the size of the region whose coverage must be increase
     */
    void increase_coverage(const ChrPosition& begin_pos, const size_t& read_size);

    /**
     * @brief Increase the coverage of a region
     *
     * @param[in] region is the region whose coverage must be increase
     */
    inline void increase_coverage(const GenomicRegion& region)
    {
        increase_coverage(region.begin(),
                          static_cast<const GenomicRegion::Length&>(region.size()));
    }

    /**
     * @brief Increase the coverage of a region
     *
     * @param[in,out] region is the region whose coverage must be increase
     */
    inline void increase_coverage(GenomicRegion&& region)
    {
        increase_coverage(region.begin(),
                          static_cast<const GenomicRegion::Length&>(region.size()));
    }

    /**
     * @brief Get the identifier of the chromosome whose coverage refer to
     *
     * @return a constant reference to the identifier of the chromosome whose
     *          coverage refer to
     */
    inline const ChromosomeId& get_chr_id() const
    {
        return chr_id;
    }

    /**
     * @brief Get the length of the chromosome whose coverage refer to
     *
     * @return the size of the chromosome whose coverage refer to
     */
    inline size_t size() const
    {
        return coverage.size();
    }

    /**
     * @brief Check whether the chromosome coverage is initialized
     *
     * @return `true` if and only if this object was created by using
     *      a non-empty constructor or was copied by an initialized
     *      object
     */
    inline bool is_initialized() const
    {
        return coverage.size()!=0;
    }

    /**
     * @brief Get the coverage of a genomic position
     *
     * @param[in] position is the genomic position whose coverage is aimed
     * @return a constant reference to the coverage of the aimed position
     */
    const BaseCoverage& get_coverage(const GenomicPosition& position) const;

    /**
     * @brief Get the chromosome coverage
     *
     * @return a constant reference to the chromosome coverage vector
     */
    inline const std::vector<BaseCoverage>& get_coverage_vector() const
    {
        return coverage;
    }

    /**
     * @brief Join a chromosome coverage to the current one
     *
     * This method updates the coverage of the current object by
     * adding the coverage of the parameter. Moreover, it adds to
     * the current object mutation occurrences the occurrences of the
     * parameter.
     *
     * @param[in,out] chr_coverage is the sequencing chromosome coverage to join
     * @return a reference to the updated coverage
     */
    ChrCoverage& operator+=(ChrCoverage&& chr_coverage);

    /**
     * @brief Join a chromosome coverage to the current one
     *
     * This method updates the coverage of the current object by
     * adding the coverage of the parameter. Moreover, it adds to
     * the current object mutation occurrences the occurrences of the
     * parameter.
     *
     * @param[in] chr_coverage is the sequencing chromosome coverage to join
     * @return a reference to the updated coverage
     */
    ChrCoverage& operator+=(const ChrCoverage& chr_coverage);

    /**
     * @brief Save sequencing chromosome coverage in an archive
     *
     * @tparam ARCHIVE is the output archive type
     * @param[in,out] archive is the output archive
     */
    template<typename ARCHIVE, std::enable_if_t<std::is_base_of_v<Archive::Basic::Out, ARCHIVE>, bool> = true>
    inline void save(ARCHIVE& archive) const
    {
        archive & chr_id
                & coverage;
    }

    /**
     * @brief Load sequencing chromosome coverage from an archive
     *
     * @tparam ARCHIVE is the input archive type
     * @param[in,out] archive is the input archive
     * @return the sequencing chromosome coverage
     */
    template<typename ARCHIVE, std::enable_if_t<std::is_base_of_v<Archive::Basic::In, ARCHIVE>, bool> = true>
    inline static ChrCoverage load(ARCHIVE& archive)
    {
        ChrCoverage chr_coverage;

        archive & chr_coverage.chr_id
                & chr_coverage.coverage;

        return chr_coverage;
    }
};

/**
 * @brief Sequencing data of any SID mutation
 */
struct SIDData
{
    BaseCoverage num_of_occurrences;        //!< The number of occurrences
    std::set<std::string> causes;           //!< The causes of the SID
    std::set<Mutation::Nature> nature_set;  //!< The nature of the SID

    /**
     * @brief The empty constructor
     */
    SIDData();

    /**
     * @brief Construct a new SIDData object
     *
     * @param[in] mutation is the mutation whose data refer to
     * @param[in] num_of_occurrences is the number of occurrences of `mutation`
     */
    SIDData(const SID& mutation, const BaseCoverage num_of_occurrences);

    /**
     * @brief Update the SID data
     *
     * This method increases the number of occurrences of the
     * SID and adds the cause and type of a SID to the
     * causes and types stored in the SID data.
     *
     * @param[in] mutation is the SID whose cause and type should be
     *          added to the causes and types stored in the
     *          data
     */
    void update(const SID& mutation);

    /**
     * @brief Update the current object
     *
     * This method adds all the data contained in an SIDData
     * object to the current object. It sums the number of
     * occurrences of the parameter to those of the current
     * object. Moreover, it also adds the causes and the
     * types of the parameter to the current object causes
     * and types.
     *
     * @param[in] data is the SIDData object whose data is added
     *          to the current object
     */
    void update(const SIDData& data);
};

/**
 * @brief Simulated sequencing chromosome statistics
 */
class ChrSampleStatistics : public ChrCoverage
{
    CLONES::map<SID, SIDData> SID_data;    //!< The SID data about the simulated reads

    bool with_germline;     //!< A Boolean flag to account/avoid germinal mutations

    /**
     * @brief Add the mutation of a chromosome to the statistics
     *
     * @param[in] chromosome is the chromosome whose mutations must be
     *     added to the statistics
     */
    void account_for(const ChromosomeMutations& chromosome);
public:

    /**
     * @brief The empty constructor
     */
    ChrSampleStatistics();

    /**
     * @brief A copy constructor
     *
     * @param[in] original is the object to be copied
     */
    ChrSampleStatistics(const ChrSampleStatistics& original);

    /**
     * @brief A constructor
     *
     * @param[in] chromosome_id is the identifier of the chromosome whose sequencing
     *          statistics are collected
     * @param[in] size is the size of the chromosome whose sequencing
     *          statistics are collected
     * @param[in] forest is the phylogenetic forest of the samples to be sequenced
     * @param[in] with_missed_SID is a Boolean flag to account/avoid SIDs that are not
     *      sequenced
     * @param[in] with_germline is a Boolean flag to account/avoid germinal mutations
     */
    ChrSampleStatistics(const ChromosomeId& chromosome_id, const GenomicRegion::Length& size,
                        const PhylogeneticForest& forest, const bool& with_missed_SID=false,
                        const bool& with_germline=false);

    /**
     * @brief Update the data associated to an SID
     *
     * @param[in] mutation is the SID whose data must be updated
     */
    void update(const SID& mutation);

    /**
     * @brief Collect the data from a read
     *
     * @param[in] read is a read
     */
    void add(const GenomeFragment& read);

    /**
     * @brief Get the collected SID data
     *
     * @return a constant reference to the collected SID data
     */
    inline const CLONES::map<SID, SIDData>& get_data() const
    {
        return SID_data;
    }

    /**
     * @brief Get the collected SID data
     *
     * @return a constant reference to the collected SID data
     */
    inline CLONES::map<SID, SIDData>& get_data()
    {
        return SID_data;
    }

    /**
     * @brief Get the collected data of an SID
     *
     * @param[in] mutation is an SID
     * @return the data of `mutation`
     */
    SIDData get_data(const SID& mutation) const;

    /**
     * @brief Join other chromosome statistics to the current one
     *
     * This method updates the coverage of the current object by
     * adding the coverage of the parameter. Moreover, it adds to
     * the current object SID occurrences the occurrences of the
     * parameter.
     *
     * @param[in,out] chr_stats is the sequencing chromosome statistics to join
     * @return a reference to the updated objects
     */
    ChrSampleStatistics& operator+=(ChrSampleStatistics&& chr_stats);

    /**
     * @brief Join other chromosome statistics to the current one
     *
     * This method updates the coverage of the current object by
     * adding the coverage of the parameter. Moreover, it adds to
     * the current object SID occurrences the occurrences of the
     * parameter.
     *
     * @param[in] chr_stats is the sequencing chromosome statistics to join
     * @return a reference to the updated objects
     */
    ChrSampleStatistics& operator+=(const ChrSampleStatistics& chr_stats);
};

/**
 * @brief Statistics about simulated sequencing on a set of tissue samples
 */
class SampleSetStatistics;

/**
 * @brief Statistics about simulated sequencing of a tissue sample
 */
class SampleStatistics
{
    std::filesystem::path data_dir;     //!< The directory in which the data is saved
    std::string sample_name;            //!< The name of the sample

    std::set<ChromosomeId> chr_ids;     //!< The identifiers of the chromosomes included in the statistics

    CLONES::map<SID, SIDData> SID_data;    //!< The SID data in the sample
    CLONES::map<GenomicPosition, BaseCoverage> locus_coverage;   //!< The coverage of any position hosting an SID

    bool save_coverage; //!< A flag to enable/disable storage of coverage data

    /**
     * @brief Get the filename of the chromosome coverage file
     *
     * @param[in] chr_id is the identifier of the chromosome whose coverage is
     *          going to be saved/load
     * @return the filename of the chromosome coverage file
     */
    std::filesystem::path get_coverage_filename(const ChromosomeId& chr_id) const;


    /**
     * @brief Add chromosome statistics coverage to the genome statistics
     *
     * @param[in] chr_stats is the chromosome statistics
     */
    void add_coverage(const ChrSampleStatistics& chr_stats);
public:

    /**
     * @brief A constructor
     *
     * @param[in] data_directory is the path of the directory containing the data files
     * @param[in] sample_name is the name of the sample whose statistics refer to
     * @param[in] save_coverage is a flag to enable/disable storage of coverage data
     */
    SampleStatistics(const std::filesystem::path& data_directory, const std::string& sample_name,
                     const bool save_coverage=false);

    /**
     * @brief Add chromosome statistics to the genome statistics
     *
     * @param[in,out] chr_stats is the chromosome statistics
     */
    inline void add_chr_statistics(ChrSampleStatistics&& chr_stats);

    /**
     * @brief Add chromosome statistics to the genome statistics
     *
     * @param[in] chr_stats is the chromosome statistics
     */
    void add_chr_statistics(const ChrSampleStatistics& chr_stats);

    /**
     * @brief Get the chromosome coverage by its identifier
     *
     * @param[in] chr_id is the id of the chromosome whose sequencing coverage is aimed
     * @return the sequencing coverage of the chromosome whose identifier is `chr_id`
     */
    ChrCoverage get_chr_coverage(const ChromosomeId& chr_id) const;

    /**
     * @brief Get the chromosome statistics
     *
     * @return a constant reference to the chromosome statistics
     */
    inline const std::set<ChromosomeId>& get_chromosome_ids() const
    {
        return chr_ids;
    }

    /**
     * @brief Get the sample name
     *
     * @return the name of the sample whose data refer to
     */
    inline const std::string& get_sample_name() const
    {
        return sample_name;
    }

    /**
     * @brief Get the SID data
     *
     * @return a constant reference to the SID data
     */
    inline const CLONES::map<SID, SIDData>& get_data() const
    {
        return SID_data;
    }

    /**
     * @brief Get the collected data of an SID
     *
     * @param[in] mutation is an SID
     * @return the data of `mutation`
     */
    SIDData get_data(const SID& mutation) const;

    /**
     * @brief Get the coverage of the positions in which SIDs occur
     *
     * @return a constant reference to the coverage of the positions in which SIDs
     *      occur
     */
    inline const CLONES::map<GenomicPosition, BaseCoverage>& get_coverage() const
    {
        return locus_coverage;
    }

    /**
     * @brief Get the coverage of a position in which an SID occurs
     *
     * @return a constant reference to the coverage of `pos` assuming that
     *      `pos` is a position in which an SID occurs
     */
    const BaseCoverage& get_coverage(const GenomicPosition& pos) const;

    /**
     * @brief Get the data directory path
     *
     * @return as constant reference to the path of the directory
     *          which contained the object saved data
     */
    inline const std::filesystem::path& get_data_directory() const
    {
        return data_dir;
    }

    /**
     * @brief Save sequencing sample statistics in an archive
     *
     * @tparam ARCHIVE is the output archive type
     * @param[in,out] archive is the output archive
     */
    template<typename ARCHIVE, std::enable_if_t<std::is_base_of_v<Archive::Basic::Out, ARCHIVE>, bool> = true>
    inline void save(ARCHIVE& archive) const
    {
        archive & data_dir
                & sample_name
                & save_coverage
                & chr_ids
                & SID_data
                & locus_coverage;
    }

    /**
     * @brief Load sequencing sample statistics from an archive
     *
     * @tparam ARCHIVE is the input archive type
     * @param[in,out] archive is the input archive
     * @return the sequencing sample statistics
     */
    template<typename ARCHIVE, std::enable_if_t<std::is_base_of_v<Archive::Basic::In, ARCHIVE>, bool> = true>
    inline static SampleStatistics load(ARCHIVE& archive)
    {
        std::string data_dir, sample_name;
        bool save_coverage;

        archive & data_dir
                & sample_name
                & save_coverage;

        SampleStatistics sample_stats(data_dir, sample_name, save_coverage);

        archive & sample_stats.chr_ids
                & sample_stats.SID_data
                & sample_stats.locus_coverage;

        return sample_stats;
    }

    friend class SampleSetStatistics;
};

/**
 * @brief A read simulator
 *
 * @tparam RANDOM_GENERATOR is the random generator type used to sample genome
 */
template<typename RANDOM_GENERATOR=std::mt19937_64>
class ReadSimulator;

class SampleSetStatistics
{
    std::unique_ptr<std::map<std::string, SampleStatistics>> stats_map;  //!< The map of the sample statistics

    std::set<ChromosomeId> chr_ids; //!< The identifiers of the chromosomes whose statistics have been collected

    std::filesystem::path data_dir; //!< The directory in which the data is saved

    /**
     * @brief Stream the header of a VAF csv
     *
     * @param[in,out] os is the output stream
     * @param[in] separator is the column separator symbol
     * @return the updated stream
     */
    std::ofstream& stream_VAF_csv_header(std::ofstream& os, const char& separator) const;
public:
    /**
     * @brief A constructor
     *
     * @param[in] data_directory is the path of the directory containing the data files
     */
    SampleSetStatistics(const std::filesystem::path& data_directory);

    /**
     * @brief Check whether this object contains statistics about a sample
     *
     * @param[in] sample_name is the sample name
     * @return `true` if and only if this object contains statistics about
     *          a sample named `sample_name`
     */
    inline std::map<std::string, SampleStatistics>::const_iterator find(const std::string& sample_name) const
    {
        return stats_map->find(sample_name);
    }

    /**
     * @brief Get the first constant iterator of a map from the sample names to the corresponding statistics
     *
     * @return the first constant iterator of a map from the sample names to the corresponding statistics
     */
    inline std::map<std::string, SampleStatistics>::const_iterator begin() const
    {
        return stats_map->begin();
    }

    /**
     * @brief Get the last constant iterator of a map from the sample names to the corresponding statistics
     *
     * @return the last constant iterator of a map from the sample names to the corresponding statistics
     */
    inline std::map<std::string, SampleStatistics>::const_iterator end() const
    {
        return stats_map->end();
    }

    /**
     * @brief Get the identifiers of the represented chromosome
     *
     * @return a constant reference to the identifiers of the chromosomes whose statistics have been
     *          collected
     */
    std::set<ChromosomeId> get_represented_chromosomes() const;

    /**
     * @brief Add a new chromosome to the statistics of a sample
     *
     * @param[in] sample_name is the sample name
     * @param[in] chr_statistics are the statistics about a chromosome
     * @param[in] save_coverage is a flag to enable/disable storage of coverage data
     * @return a constant reference to the current statistics of the sample whose name is
     *          `sample_name`
     */
    const SampleStatistics& add_chr_statistics(const std::string& sample_name,
                                               ChrSampleStatistics&& chr_statistics,
                                               const bool save_coverage=false);

    /**
     * @brief Add a new chromosome to the statistics of a sample
     *
     * @param[in] sample_name is the sample name
     * @param[in] chr_statistics are the statistics about a chromosome
     * @param[in] save_coverage is a flag to enable/disable storage of coverage data
     * @return a constant reference to the current statistics of the sample whose name is
     *          `sample_name`
     */
    const SampleStatistics& add_chr_statistics(const std::string& sample_name,
                                               const ChrSampleStatistics& chr_statistics,
                                               const bool save_coverage=false);

    /**
     * @brief Add a new sample statistics
     *
     * @param[in] sample_statistics are the sample statistics to add
     * @return a constant reference to the added sample statistics
     */
    const SampleStatistics& add_statistics(const SampleStatistics& sample_statistics);

    /**
     * @brief Get a sample statistics
     *
     * @param[in] sample_name is the sample name
     * @return a constant reference to the sample statistics
     */
    const SampleStatistics& operator[](const std::string& sample_name) const;

    /**
     * @brief Get the data directory path
     *
     * @return as constant reference to the path of the directory
     *          which contained the object saved data
     */
    inline const std::filesystem::path& get_data_directory() const
    {
        return data_dir;
    }

    /**
     * @brief Get the list of the sample names
     *
     * @return the list of the sample names
     */
    std::list<std::string> get_sample_names() const;

    /**
     * @brief Get the number of samples in the set
     *
     * @return the number of samples in the set
     */
    inline size_t num_of_samples() const
    {
        return stats_map->size();
    }

    /**
     * @brief Check whether the statistics is canonical
     *
     * A statistics is canonical when all its samples stores the occurrences of
     * the very same SIDs.
     *
     * @return `true` if and only if current statistics is canonical
     */
    bool is_canonical() const;

    /**
     * @brief Canonize the statistics
     *
     * A statistics is canonical when all its samples stores the occurrences of
     * the very same SIDs.
     * This method alters the sample statistics of this object and canonizes it.
     */
    void canonize();

    /**
     * @brief Save CSV files reporting the SID VAFs
     *
     * This method saves one CSV for each chromosome in the reference
     * sequence. Each CSV reports the SID VAFs in the corresponding
     * chromosome.
     *
     * @param[in] base_name is the prefix of the name of the CSV files.
     *          The filename format is "<base_name><chromosome_name>.csv"
     * @param[in,out] progress_bar_stream is the output stream for the progress bar
     * @param[in] quiet is a Boolean flag to enable/disable a progress bar
     */
    void save_VAF_CSVs(const std::string& base_name,
                       std::ostream& progress_bar_stream=std::cout,
                       const bool& quiet = false) const;


    /**
     * @brief Save CSV files reporting the SID VAFs
     *
     * This method saves one CSV for each chromosome in the reference
     * sequence. Each CSV reports the SID VAFs in the corresponding
     * chromosome. The file names will have the format
     * "chr_<chromosome_name>.csv".
     *
     * @param[in,out] progress_bar_stream is the output stream for the progress bar
     * @param[in] quiet is a Boolean flag to enable/disable a progress bar
     */
    inline void save_VAF_CSVs(std::ostream& progress_bar_stream=std::cout,
                              const bool& quiet = false) const
    {
        save_VAF_CSVs("chr_", progress_bar_stream, quiet);
    }

    /**
     * @brief Save a CSV file reporting the SID VAFs in a chromosome
     *
     * @param[in] filename is the image filename
     * @param[in] chromosome_id is the identifier of the chromosome whose
     *          coverage must be represented
     */
    void save_VAF_CSV(const std::filesystem::path& filename,
                      const ChromosomeId& chromosome_id) const;

#if WITH_MATPLOT
    /**
     * @brief Save images representing the chromosome coverages
     *
     * This method saves one image for each chromosome in the reference
     * sequence. Each image depicts the coverage of the corresponding
     * chromosome.
     *
     * @param[in] base_name is the prefix of the name of the CSV files.
     *          The filename format is "<base_name><chromosome_name>_coverage.jpg"
     * @param[in,out] progress_bar_stream is the output stream for the progress bar
     * @param[in] quiet is a Boolean flag to enable/disable a progress bar
     */
    void save_coverage_images(const std::string& base_name,
                              std::ostream& progress_bar_stream=std::cout,
                              const bool& quiet = false) const;

    /**
     * @brief Save images representing the chromosome coverages
     *
     * This method saves one image for each chromosome in the reference
     * sequence. Each image depicts the coverage of the corresponding
     * chromosome. The file names will have the format
     * "chr_<chromosome_name>_coverage.jpg".
     *
     * @param[in,out] progress_bar_stream is the output stream for the progress bar
     * @param[in] quiet is a Boolean flag to enable/disable a progress bar
     */
    inline void save_coverage_images(std::ostream& progress_bar_stream=std::cout,
                                     const bool& quiet = false) const
    {
        save_coverage_images("chr_", progress_bar_stream, quiet);
    }

    /**
     * @brief Save a image representing the coverage of a chromosome
     *
     * @param[in] filename is the image filename
     * @param[in] chromosome_id is the identifier of the chromosome whose
     *          coverage must be represented
     */
    void save_coverage_image(const std::filesystem::path& filename,
                             const ChromosomeId& chromosome_id) const;

    /**
     * @brief Save images representing the histogram of SIDs
     *
     * This method saves one image for each chromosome in the reference
     * sequence. Each image depicts the SID histogram of the corresponding
     * chromosome.
     *
     * @param[in] base_name is the prefix of the name of the CSV files.
     *          The filename syntax is "<base_name><chromosome_name>_hist.jpg"
     * @param[in,out] progress_bar_stream is the output stream for the progress bar
     * @param[in] quiet is a Boolean flag to enable/disable a progress bar
     */
    void save_SID_histograms(const std::string& base_name,
                             std::ostream& progress_bar_stream=std::cout,
                             const bool& quiet = false) const;


    /**
     * @brief Save images representing the histogram of SIDs
     *
     * This method saves one image for each chromosome in the reference
     * sequence. Each image depicts the SID histogram of the corresponding
     * chromosome. The file names will have the format
     * "chr_<chromosome_name>_hist.jpg".
     *
     * @param[in,out] progress_bar_stream is the output stream for the progress bar
     * @param[in] quiet is a Boolean flag to enable/disable a progress bar
     */
    inline void save_SID_histograms(std::ostream& progress_bar_stream=std::cout,
                                    const bool& quiet = false) const
    {
        save_SID_histograms("chr_", progress_bar_stream, quiet);
    }

    /**
     * @brief Save a image representing the histogram of a chromosome SIDs
     *
     * @param[in] filename is the image filename
     * @param[in] chromosome_id is the identifier of the chromosome whose
     *          SIDs must be represented
     */
    void save_SID_histogram(const std::filesystem::path& filename,
                            const ChromosomeId& chromosome_id) const;
#endif // WITH_MATPLOT

    /**
     * @brief Save sequencing sample set statistics in an archive
     *
     * @tparam ARCHIVE is the output archive type
     * @param[in,out] archive is the output archive
     */
    template<typename ARCHIVE, std::enable_if_t<std::is_base_of_v<Archive::Basic::Out, ARCHIVE>, bool> = true>
    inline void save(ARCHIVE& archive) const
    {
        archive & data_dir
                & *stats_map;
    }

    /**
     * @brief Load sequencing sample set statistics from an archive
     *
     * @tparam ARCHIVE is the input archive type
     * @param[in,out] archive is the input archive
     * @return the sequencing sample set statistics
     */
    template<typename ARCHIVE, std::enable_if_t<std::is_base_of_v<Archive::Basic::In, ARCHIVE>, bool> = true>
    inline static SampleSetStatistics load(ARCHIVE& archive)
    {
        std::string data_dir;

        archive & data_dir;

        SampleSetStatistics statistics(data_dir);

        archive & *(statistics.stats_map);

        for (const auto& [sample_name, sample_stats] : *(statistics.stats_map) ) {
            for (const auto& chr_id : sample_stats.get_chromosome_ids()) {
                statistics.chr_ids.insert(chr_id);
            }
        }

        return statistics;
    }

    template<typename RANDOM_GENERATOR>
    friend class ReadSimulator;
};

template<typename RANDOM_GENERATOR>
class ReadSimulator
{
public:
    using insert_dist_type = CLONES::truncated_normal_distribution<double>;

    /**
     * @brief The type of simulated reads
     */
    enum class ReadType {
        SINGLE_READ,
        PAIRED_READ
    };

    /**
     * @brief SAM generator mode
     */
    enum class Mode {
        CREATE,     // Create
        OVERWRITE,  // Overwrite files
        UPDATE      // Add new files
    };

private:

    ReadType read_type;     //!< The type of the produced reads

    size_t read_size;       //!< The produced-read size
    double insert_size_mean;    //!< The aimed insert size mean
    insert_dist_type insert_size_dist;   //!< The insert size distribution

    bool write_SAM;         //!< A Boolean flag to write SAM files

    bool save_coverage;     //!< A flag to enable/disable storage of coverage data

    RANDOM_GENERATOR random_generator;  //!< The random generator

    std::filesystem::path output_directory;         //!< The output directory
    std::filesystem::path ref_genome_filename;      //!< The reference genome FASTA filename

    size_t num_of_reads;    //!< Number of already placed reads

    size_t hamming_distance_threshold;  //!< Hamming distance threshold for reads

    std::string template_name_prefix;   //!< The template name prefix

    size_t PCR_cycles;      //!< The total number of PCR cycles
    std::bernoulli_distribution PCR_efficiency_dist;     //!< The probability distribution that a fragment has to be duplicated by PCR
    double PCR_error_rate;      //!< The PCR error rate
    std::geometric_distribution<size_t> PCR_error_dist;  //!< The probability distribution of the distance among PCR errors

    /**
     * @brief A structure to maintain read simulation data
     */
    struct ReadTissueSimulationData
    {
        size_t non_covered_allelic_size;   //!< Allelic size to cover yet
        size_t missing_templates;          //!< Number of templates to be placed

        /**
         * @brief The empty constructor
         */
        ReadTissueSimulationData():
            ReadTissueSimulationData{0,0}
        {}

        /**
         * @brief A constructor
         *
         * @param[in] non_covered_allelic_size is the allelic size to cover yet
         * @param[in] missing_templates is the number of templates to be placed
         */
        ReadTissueSimulationData(const size_t& non_covered_allelic_size,
                           const size_t& missing_templates):
            non_covered_allelic_size{non_covered_allelic_size},
            missing_templates{missing_templates}
        {}
    };

    /**
     * @brief Get the insert read data
     *
     * @param[in] insert_first_position is the insert first position
     * @param[in] insert_size is the insert size
     * @return a vector containing a pair flag-first-base position for
     *       each read in the insert
     */
    std::vector<std::pair<int, ChrPosition>>
    get_insert_read_data(const ChrPosition& insert_first_position,
                         const size_t& insert_size)
    {
        std::uniform_int_distribution<int> c_dist(0,1);

        bool rev_comp = c_dist(random_generator)==0;

        std::vector<std::pair<int, ChrPosition>> insert_read_data;

        if (read_type == ReadType::PAIRED_READ) {
            int first_flag = 0x1 | 0x2 | 0x20;
            int second_flag = 0x1 | 0x2 | 0x10;

            if (rev_comp) {
                first_flag |= 0x80;
                second_flag |= 0x40;
            } else {
                first_flag |= 0x40;
                second_flag |= 0x80;
            }
            insert_read_data.push_back({first_flag, insert_first_position});

            insert_read_data.push_back({second_flag,
                                        insert_first_position+insert_size-read_size});

            return insert_read_data;
        }

        int flag = 0;
        if (rev_comp) {
            flag = 0x10;
        }

        return {{flag, insert_first_position}};
    }

    /**
     * @brief Get the name of a template
     *
     * @param[in] chr_id is the chromosome identifier from which the
     *      template comes from
     * @param[in] template_id is the identifier of the template
     * @return the name of the template whose identifier is
     *      `template_id`.
     */
    std::string get_template_name(const ChromosomeId& chr_id,
                                  const size_t& template_id) const
    {
        std::ostringstream oss_name;

        oss_name << template_name_prefix
                 << static_cast<size_t>(chr_id)
                 << std::setfill('0') << std::setw(11)
                 << template_id;

        return oss_name.str();
    }

    /**
     * @brief Encode cell identifier in a string
     *
     * @param[in] cell_id is the cell identifier to be encoded
     * @param[in] code_length is the cell code length
     * @param[in] alphabet is the code alphabet
     * @return a string that encodes the cell id by using
     *      `alphabet` as alphabet
     */
    std::string
    encode_cell_id(const CLONES::Mutants::CellId& cell_id,
                   const uint8_t code_length=8,
                   const std::string alphabet = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    {
        std::string code(code_length, '0');

        uint64_t cell_id_value = static_cast<uint64_t>(cell_id);
        for (auto code_it=code.rbegin(); code_it!=code.rend(); ++code_it) {
            const uint64_t remainder = cell_id_value % alphabet.size();
            *code_it = alphabet[remainder];
            cell_id_value /= alphabet.size();
        }

        return code;
    }

    /**
     * @brief Write the SAM alignment line corresponding to a simulated read
     *
     * This method extracts the template from the chromosome sequence, obtains the
     * template reads, applies germinal and somatic mutations to it, simulates
     * sequencing errors, collects sequencing statistics, and, whenever it is
     * required, writes the read alignments in the SAM stream.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] chr_statistics are the chromosome statistics about a tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated
     *   template come from
     * @param[in] cell_id is the identifier of the fragment cell
     * @param[in] germline_mutations is a the map from genomic positions to the
     *   corresponding germline SIDs to be inserted into the read
     * @param[in] somatic_mutations is a map from genomic positions to the corresponding
     *   somatic SIDs
     * @param[in] insert_begin_pos is the first position of the simulated insert
     * @param[in] insert_size is the size of the insert
     * @param[out] SAM_stream is a pointer to a SAM stream. If `SAM_stream` is
     *   different from `nullptr` and the hamming distance between the produced read
     *   and the reference fragment is below the threshold, the read alignments is
     *   written in the SAM stream
     * @param[in] sample_name is the tissue sample name
     */
    template<typename SEQUENCER,
             std::enable_if_t<std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>, bool> = true>
    void process_template(SEQUENCER& sequencer, ChrSampleStatistics& chr_statistics,
                          const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                          const CLONES::Mutants::CellId& cell_id,
                          const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& germline_mutations,
                          const CLONES::map<GenomicPosition, std::shared_ptr<SID>>& somatic_mutations,
                          const ChrPosition& insert_begin_pos, const size_t& insert_size,
                          std::ostream* SAM_stream, const std::string& sample_name="")
    {
        std::vector<GenomeFragment> reads;
        const auto insert_data = get_insert_read_data(insert_begin_pos, insert_size);

        for (const auto& read_data : insert_data) {
            const auto& read_first_position = read_data.second;

            const GenomicPosition genomic_position{chr_data.chr_id, read_first_position};

            reads.emplace_back(chr_data.nucleotides, germline_mutations,
                               somatic_mutations, genomic_position, read_size);
        }

        amplify_and_sequence(sequencer, chr_statistics, chr_data, cell_id,
                             insert_data, reads, insert_size, sample_name,
                             PCR_cycles, SAM_stream);
    }

    /**
     * @brief Add a PCR switch error in a fragment
     *
     * @param fragment is the fragment in which the PCR error is added
     * @param pos is the position in which the PCR switch error is added.
     *    If @p pos is not a valid position for @p fragment , then no
     *    error is added
     */
    static void add_PCR_switch_error(GenomeFragment& fragment, const size_t& pos)
    {
        if (pos>=fragment.size()) {
            return;
        }

        auto nucleotide = fragment[pos];

        switch (nucleotide) {
            case 'A':
            case 'a':
                fragment.alter_base(pos, 'G');
                break;
            case 'G':
            case 'g':
                fragment.alter_base(pos, 'A');
                break;
            case 'T':
            case 't':
                fragment.alter_base(pos, 'C');
                break;
            case 'C':
            case 'c':
                fragment.alter_base(pos, 'T');
                break;
            default:
                break;
        }
    }

    /**
     * @brief Amplify the fragment reads
     *
     * @param reads is the vector of the fragment reads
     * @return the vector of the amplified reads
     */
    std::vector<GenomeFragment> amplify(const std::vector<GenomeFragment>& reads)
    {
        std::vector<GenomeFragment> amplified_reads{reads};

        if (PCR_error_rate > 0) {
            for (auto& amplified_read : amplified_reads) {
                size_t pos{0};

                do {
                    pos += PCR_error_dist(random_generator);

                    add_PCR_switch_error(amplified_read, pos);

                    pos += 1;
                } while (pos<amplified_read.size());
            }
        }

        return amplified_reads;
    }

    /**
     * @brief Simulate PCR of the reads of an insert and then sequence them
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] chr_statistics are the chromosome statistics about a tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated
     *   template come from
     * @param[in] cell_id is the identifier of the fragment cell
     * @param[in] insert_data is the vector of the insert read size
     * @param[in] reads is the vector of the insert reads
     * @param[in] sample_name is the tissue sample name
     * @param PCR_cycles_to_perform is the number of PCR cycle to perform before the
     *    sequencing the reads
     * @param[out] SAM_stream is a pointer to a SAM stream. If `SAM_stream` is
     *   different from `nullptr` and the hamming distance between the produced read
     *   and the reference fragment is below the threshold, the read alignments is
     *   written in the SAM stream
     */
    template<typename SEQUENCER,
             std::enable_if_t<std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>, bool> = true>
    void amplify_and_sequence(SEQUENCER& sequencer, ChrSampleStatistics& chr_statistics,
                              const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                              const CLONES::Mutants::CellId& cell_id,
                              const std::vector<std::pair<int, ChrPosition>>& insert_data,
                              const std::vector<GenomeFragment>& reads, const size_t& insert_size,
                              const std::string& sample_name, const size_t PCR_cycles_to_perform,
                              std::ostream* SAM_stream)
    {
        if (PCR_cycles_to_perform == 0) {
            sequence_insert_reads(sequencer, chr_statistics, chr_data, cell_id,
                                  insert_data, reads, insert_size, sample_name,
                                  SAM_stream);

            return;
        }

        amplify_and_sequence(sequencer, chr_statistics, chr_data, cell_id,
                             insert_data, reads, insert_size, sample_name,
                             PCR_cycles_to_perform-1, SAM_stream);

        if (PCR_efficiency_dist(random_generator)) {
            auto amplified_reads = amplify(reads);

            amplify_and_sequence(sequencer, chr_statistics, chr_data, cell_id,
                                 insert_data, amplified_reads, insert_size,
                                 sample_name, PCR_cycles_to_perform-1, SAM_stream);
        }
    }

    /**
     * @brief Sequence the insert reads
     * 
     * This method simulate the sequencing of two reads adding sequencing error and
     * producing their quality scores. When the SAM stream is available, the SAM read
     * entries are also written in the SAM stream.
     * 
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] chr_statistics are the chromosome statistics about a tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated
     *   template come from
     * @param[in] cell_id is the identifier of the fragment cell
     * @param[in] insert_data is the vector of the insert read size
     * @param[in] reads is the vector of the insert reads
     * @param[in] sample_name is the tissue sample name
     * @param[out] SAM_stream is a pointer to a SAM stream. If `SAM_stream` is
     *   different from `nullptr` and the hamming distance between the produced read
     *   and the reference fragment is below the threshold, the read alignments is
     *   written in the SAM stream
     */
    template<typename SEQUENCER,
             std::enable_if_t<std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>, bool> = true>
    void sequence_insert_reads(SEQUENCER& sequencer, ChrSampleStatistics& chr_statistics,
                               const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                               const CLONES::Mutants::CellId& cell_id,
                               const std::vector<std::pair<int, ChrPosition>>& insert_data,
                               std::vector<GenomeFragment> reads, const size_t& insert_size,
                               const std::string& sample_name, std::ostream* SAM_stream)
    {
        if (reads.size() == 0) {
            return;
        }

        const auto& insert_chr_id = reads.front().get_genomic_position().chr_id;
        const size_t template_id = num_of_reads/reads.size();

        // update the number of reads
        num_of_reads += ((read_type == ReadType::PAIRED_READ)?2:1);

        const std::string template_name = get_template_name(insert_chr_id, template_id);

        std::vector<std::string> quality;
        std::vector<size_t> hamming_dist;

        size_t over_threshold{0};
        bool second{false};
        for (auto& read : reads) {
            quality.push_back(sequencer.simulate_seq(read, second));
            hamming_dist.push_back(read.Hamming_distance());

            if (hamming_dist.back() < hamming_distance_threshold) {
                ++over_threshold;

                chr_statistics.add(read);
            }
            second = true;
        }

        if (SAM_stream != nullptr) {
            for (size_t i=0; i<reads.size(); ++i) {
                if (hamming_dist[i] < hamming_distance_threshold) {
                    const auto& genomic_position = reads[i].get_genomic_position();

                    int flag = insert_data[i].first;

                    const auto mapq = 33 + 60;

                    if (over_threshold==1) {
                        flag = 0x10 & flag;
                    }

                    *SAM_stream << template_name                        // QNAME
                                << '\t' << flag                         // FLAG
                                << '\t' << chr_data.name                // RNAME
                                << '\t' << genomic_position.position    // POS
                                << '\t' << mapq                         // MAPQ
                                << '\t' << reads[i].get_CIGAR();        // CIGAR
                    if (read_type == ReadType::PAIRED_READ && over_threshold > 1) {
                        const auto paired_pos = reads[1-i].get_genomic_position().position;

                        *SAM_stream << '\t' << '='               // RNEXT
                                    << '\t' << paired_pos        // PNEXT
                                    << '\t' << (i==0?"":"-")
                                    << insert_size;            // TLEN
                    } else {
                        *SAM_stream << '\t' << '*'   // RNEXT
                                    << '\t' << '0'   // PNEXT
                                    << '\t' << '0';  // TLEN
                    }
                    *SAM_stream << '\t' << reads[i].get_sequence() // SEQ
                                << '\t' << quality[i];                // QUAL

                    // TAGS
                    if (sample_name.size()!=0) {
                        *SAM_stream << "\tRG:Z:" << sample_name;  // The read group
                    }
                    *SAM_stream << "\tNM:i:" << hamming_dist[i];  // The Hamming distance
                    *SAM_stream << "\tCB:Z:"
                                << encode_cell_id(cell_id);       // The cell identifier

                    *SAM_stream << std::endl;
                }
            }
        }
    }

    /**
     * @brief Get the fragment size threshold
     *
     * @return the minimum size of a fragment to produce an insert. For
     *   single-read sequencing, the function return the read size. The
     *   maximum among the read size and the insert size mean is, instead,
     *   returned in the case of paired-read sequencing.
     */
    size_t get_fragment_size_threshold() const
    {
        if (read_type==ReadType::SINGLE_READ || read_size>=insert_size_mean) {
            return read_size;
        }

        return static_cast<size_t>(insert_size_mean);
    }

    /**
     * @brief Sample the gap to the next insert
     *
     * The DNA of @p fragment is assumed to be fragmented into consecutive
     * chunks whose sizes are distributed as the insert sizes, and only
     * some of these chunks are sequenced. The gap between @p pos and the
     * next sequenced piece is the total size of the pieces skipped in
     * between.
     *
     * The method estimates the number of chunks from @p pos to the end of
     * @p fragment as \f$m = (\textrm{end} - \textrm{pos} + 1)/\mu_I\f$,
     * where \f$\mu_I\f$ is the insert size mean, and sets the probability
     * of sequencing a piece to \f$q = k/m\f$, where \f$k\f$ is
     * @p missing_inserts. The number \f$N\f$ of skipped chunks is sampled
     * from the geometric distribution \f$P(N=j) = (1-q)^j q\f$, and the
     * gap length, which is the sum of \f$N\f$ independent insert sizes,
     * is approximated by sampling the normal distribution having mean
     * \f$N\mu\f$ and standard deviation \f$\sqrt{N}\sigma\f$, where
     * \f$\mu\f$ and \f$\sigma\f$ are the parameters of the insert size
     * distribution (central limit theorem). The sampled value is rounded
     * and clamped at 0.
     *
     * The gap is 0 when no chunk is left after @p pos, when
     * \f$q \geq 1\f$, i.e., every remaining piece must be sequenced, or when
     * no chunk is skipped.
     *
     * Since \f$q\f$ is recomputed from the remaining inserts and chunks
     * at each call, successive calls along a fragment approximate the
     * selection of exactly \f$k\f$ chunks among the remaining ones (see
     * selection sampling, Algorithm S in D. E. Knuth, "The Art of
     * Computer Programming, Volume 2", Section 3.4.2).
     *
     * @param fragment is the fragment from which the inserts are extracted
     * @param pos is the position from which the gap starts
     * @param missing_inserts is the number of inserts still to be
     *      extracted between @p pos and the end of @p fragment
     * @return the length of the gap between @p pos and the next insert
     *      to be simulated from @p fragment
     */
    size_t sample_gap_to_next_insert(const AlleleFragment& fragment,
                                     const ChrPosition& pos,
                                     const size_t missing_inserts)
    {
        const auto num_of_exp_chunks = (fragment.end() + 1 -pos)/insert_size_mean;

        if (num_of_exp_chunks <= 0) {
            return 0;
        }

        const double prob_of_sim_insert = static_cast<double>(missing_inserts)/num_of_exp_chunks;

        if (prob_of_sim_insert >= 1) {
            return 0;
        }

        std::geometric_distribution<size_t> chunks_in_gap_dist(prob_of_sim_insert);
        const size_t chunks_in_gap = chunks_in_gap_dist(random_generator);

        if (chunks_in_gap == 0) {
            return 0;
        }

        std::normal_distribution<double> gap_length_dist(chunks_in_gap*insert_size_dist.get_mu(),
                                                         std::sqrt(chunks_in_gap)*insert_size_dist.get_sigma());

        // sample gap_length_dist, but avoid negative gaps
        return static_cast<size_t>(std::max(0.0,
                                            std::round(gap_length_dist(random_generator))));
    }

    /**
     * @brief Generate the reads in an allelic fragment
     *
     * The DNA of @p fragment is assumed to be fragmented into consecutive
     * chunks whose sizes are distributed as the insert sizes, and only
     * some of these chunks are sequenced. Hence, the simulated inserts
     * never overlap.
     *
     * If @p fragment is shorter than the fragment size threshold (see
     * `get_fragment_size_threshold()`), or no template is missing in the
     * sample, no read is generated. Otherwise, the method proceeds as
     * follows.
     * 1. The number of inserts in @p fragment is sampled from the
     *    binomial distribution \f$B(t, F/U)\f$, where \f$t\f$ is the
     *    number of missing templates of the sample, \f$F\f$ is the size of
     *    @p fragment, and \f$U\f$ is the allelic size of the sample that
     *    has not been considered yet. This number is bounded by \f$t\f$
     *    and by \f$\lfloor F/\mu_I \rfloor\f$, i.e., the number of pieces
     *    of average size \f$\mu_I\f$, the insert size mean, that fit
     *    @p fragment.
     * 2. Starting from the beginning of @p fragment, the method walks
     *    along it. At each step, it samples the length of the gap to the
     *    next insert by using `sample_gap_to_next_insert()` and the size
     *    of the insert, which is the read size for single reads and is
     *    sampled from the insert size distribution for paired reads. If
     *    the insert ends within @p fragment, its reads are generated by
     *    `process_template()` and the walk resumes from the base
     *    following the insert. Otherwise, the insert is discarded and a
     *    new gap and a new size are sampled from the same position.
     * 3. The walk stops when all the inserts have been considered or when
     *    the end of @p fragment has been passed. Hence, fewer inserts
     *    than sampled may be produced, and those not produced remain
     *    among the missing templates of the sample, which can be placed
     *    in the following fragments.
     *
     * Each produced insert decreases the number of missing templates of
     * the sample by 1 and increases the number of simulated reads by 1
     * (single reads) or 2 (paired reads). In any case, the allelic size
     * of the sample that has not been considered yet is decreased by
     * the size of @p fragment, and @p steps is increased by the same
     * amount.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] sample_simulation_data are the read simulation data relative to the considered `sample`
     * @param[in,out] chr_statistics are the chromosome statistics of the tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated read come from
     * @param[in] sample_name is the name of the considered tissue sample
     * @param[in] cell_id is the identifier of the fragment cell
     * @param[in] germline_fragment is a pointer to the germinal the allele fragment.
     *          No germinal mutation is considered when it is set to `nullptr`
     * @param[in] fragment is the allele fragment for which reads must be generated
     * @param[in] pos is the position from which the reads can be produced
     * @param[in] total_steps is the total number of steps required to complete the overall procedure
     * @param[in,out] steps is the number of performed steps
     * @param[in,out] progress_bar is the progress bar
     * @param[in,out] SAM_stream is the SAM file output stream
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    void generate_fragment_reads(SEQUENCER& sequencer,
                                 ReadTissueSimulationData& sample_simulation_data,
                                 ChrSampleStatistics& chr_statistics,
                                 const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                                 const std::string& sample_name,
                                 const CLONES::Mutants::CellId& cell_id,
                                 const AlleleFragment* germline_fragment,
                                 const AlleleFragment& fragment,
                                 ChrPosition& pos,
                                 const size_t& total_steps, size_t& steps,
                                 CLONES::UI::ProgressBar& progress_bar, std::ostream* SAM_stream)
    {
        pos = std::max(fragment.begin(), pos);
        const size_t available_in_frag = (pos <= fragment.end() ? fragment.end() + 1 - pos : 0);

        if (fragment.size() >= get_fragment_size_threshold() && available_in_frag > 0
                && sample_simulation_data.missing_templates > 0) {
            const double hit_probability = 
                (available_in_frag >= sample_simulation_data.non_covered_allelic_size?
                 1.0:static_cast<double>(available_in_frag)/sample_simulation_data.non_covered_allelic_size);
            std::binomial_distribution<size_t> b_dist(sample_simulation_data.missing_templates,
                                                      hit_probability);

            // the fragment is split in fragment.size()/insert_size_mean chunks at most
            const size_t max_num_of_chunks = std::floor(fragment.size()/insert_size_mean);

            const size_t num_of_inserts = std::min(max_num_of_chunks,
                                                   std::min(b_dist(random_generator),
                                                            sample_simulation_data.missing_templates));

            const double fragment_progress_ratio = (100*static_cast<double>(fragment.size())/num_of_inserts)/total_steps;

            const double current_progress = 100*static_cast<double>(steps)/total_steps;

            const auto& somatic_mutations = fragment.get_mutations();

            for (size_t i=0; i<num_of_inserts && pos <= fragment.end(); ++i) {
                pos += sample_gap_to_next_insert(fragment, pos, num_of_inserts-i);

                size_t insert_size{read_size};
                if (read_type == ReadType::PAIRED_READ) {
                    // insert_size_dist is a truncated normal distribution.
                    // The size lower than the read size are automatically discharged
                    // by the object
                    insert_size = static_cast<size_t>(std::round(insert_size_dist(random_generator)));
                }

                if (insert_size + pos <= fragment.end()+1) {

                    if (germline_fragment != nullptr) {
                        process_template(sequencer, chr_statistics, chr_data, cell_id,
                                         germline_fragment->get_mutations(), somatic_mutations,
                                         pos, insert_size, SAM_stream, sample_name);
                    } else {
                        CLONES::map<GenomicPosition, std::shared_ptr<SID>> germline_mutations;

                        process_template(sequencer, chr_statistics, chr_data, cell_id,
                                         germline_mutations, somatic_mutations,
                                         pos, insert_size, SAM_stream, sample_name);
                    }

                    pos += insert_size;

                    --sample_simulation_data.missing_templates;
                }

                progress_bar.set_progress(current_progress+(i+1)*fragment_progress_ratio);
            }
        }

        // this if condition is due to the fact that the fragment size may
        // change according to the target region border fluctuations
        if (available_in_frag < sample_simulation_data.non_covered_allelic_size) {
            sample_simulation_data.non_covered_allelic_size -= available_in_frag;
        } else {
            sample_simulation_data.non_covered_allelic_size = 0;
        }
        steps += fragment.size();
    }

    /**
     * @brief Generate simulated reads on a cell chromosome and write their SAM alignments
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] sample_simulation_data is the read simulation data of the sample
     * @param[in,out] chr_statistics are the chromosome statistics of the tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated read come from
     * @param[in] sample_name is the name of the sample
     * @param[in] cell_id is the identifier of the considered cell
     * @param[in] germline_chr_mut is a pointer to the germinal chromosome mutations of the
     *          considered cell. No germinal mutation is considered when it is set to `nullptr`
     * @param[in] chr_mutations are the somatic genome mutations of the considered cell
     * @param[in] chr_target_regions are the regions in the chromosome targeted by sequencing
     * @param[in] total_steps is the total number of steps required to complete the overall procedure
     * @param[in,out] steps is the number of performed steps
     * @param[in,out] progress_bar is the progress bar
     * @param[in,out] SAM_stream is the SAM file output stream
     * @return the sample statistics of the chromosome
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    void generate_chromosome_reads(SEQUENCER& sequencer,
                                   ReadTissueSimulationData& sample_simulation_data,
                                   ChrSampleStatistics& chr_statistics,
                                   const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                                   const std::string& sample_name,
                                   const Mutants::CellId& cell_id,
                                   const ChromosomeMutations* germline_chr_mut,
                                   const ChromosomeMutations& chr_mutations,
                                   const std::vector<GenomicRegion>& chr_target_regions,
                                   BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                   const size_t& total_steps, size_t& steps,
                                   CLONES::UI::ProgressBar& progress_bar,
                                   std::ostream* SAM_stream)
    {
        Allele const* germline_allele{nullptr};

        // the germline fragment in the target region, if germline is available
        AlleleFragment g_frag_in_target;

        for (const auto& [allele_id, allele] : chr_mutations.get_alleles()) {
            if (germline_chr_mut != nullptr) {
                const auto& germline_allele_id = allele.get_history().front();
                germline_allele = &(germline_chr_mut->get_allele(germline_allele_id));
            }

            ChrPosition pos{0};
            auto target_it = chr_target_regions.begin();
            for (const auto& [position, fragment] : allele.get_fragments()) {

                // skip target regions that end before the fragment
                while (target_it != chr_target_regions.end()
                        && target_it->ends_before(fragment)) {
                    ++target_it;
                }

                // while the target region overlaps the fragment
                while (target_it != chr_target_regions.end()
                        && target_it->overlaps(fragment)) {

                    // expand the target
                    const auto exp_target = target_it->get_expanded(
                        -target_border_fluct_dist(random_generator),
                        target_border_fluct_dist(random_generator)
                    );

                    // the target region may extend beyond the fragment: only
                    // their intersection must be sequenced
                    const auto region = intersect(exp_target, fragment);

                    AlleleFragment const* g_frag_ptr{nullptr};
                    if (germline_allele != nullptr) {
                        // searching for the germline fragment AFTER `fragment`
                        auto germline_it = germline_allele->get_fragments().upper_bound(position);

                        // update `germline_mutations` so to the last germline fragment starting
                        // BEFORE or in the SAME POSITION of `fragment`
                        --germline_it;

                        // since `cell_mutations` derives from `germline_mutations`,
                        // `germline_allele` fully contains `allele`, and, thus, `region`
                        g_frag_in_target = germline_it->second.copy(region);
                        g_frag_ptr = &g_frag_in_target;
                    }

                    const auto frag_in_target = fragment.copy(region);

                    generate_fragment_reads(sequencer, sample_simulation_data, chr_statistics,
                                            chr_data, sample_name, cell_id, g_frag_ptr,
                                            frag_in_target, pos, total_steps, steps,
                                            progress_bar, SAM_stream);

                    ++target_it;
                }

                if (target_it != chr_target_regions.begin()) {
                    --target_it;
                }
            }

            progress_bar.set_progress(100*steps/total_steps);
        }
    }

    /**
     * @brief Generate simulated tumour reads on a chromosome and write their SAM alignments
     *
     * This method takes a sample target and the corresponding sample forest, it generates
     * simulated reads over the sample tumour cells up to a specified coverage, and write the
     * corresponding SAM alignments in a stream.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] sample_simulation_data is the read simulation data of the sample
     * @param[in] chr_statistics are the chromosome statistics of the tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated read come from
     * @param[in] sample_target is the sample target
     * @param[in] sample_forest is the sample forest
     * @param[in] wild_type_genomes are the wild type genomes
     * @param[in] germline_chr_mut is a pointer to the germinal chromosome mutations of the
     *          considered cell. No germinal mutation is considered when it is set to `nullptr`
     * @param[in] chr_target_regions are the regions in the chromosome targeted by sequencing
     * @param[in] total_steps is the total number of steps required to complete the overall procedure
     * @param[in,out] steps is the number of performed steps
     * @param[in,out] progress_bar is the progress bar
     * @param[in,out] SAM_stream is the SAM file output stream
     * @return the sample statistics of the chromosome
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    ChrSampleStatistics&
    generate_chr_tumour_reads(SEQUENCER& sequencer, ReadTissueSimulationData& sample_simulation_data,
                              ChrSampleStatistics& chr_statistics,
                              const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                              const SequencingTargets::SampleTarget& sample_target,
                              const PhylogeneticForest& sample_forest,
                              const ChromosomeMutations* germline_chr_mut,
                              const std::vector<GenomicRegion>& chr_target_regions,
                              BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                              const size_t& total_steps,
                              size_t& steps, CLONES::UI::ProgressBar& progress_bar,
                              std::ostream* SAM_stream=nullptr)
    {
        for (const auto& [cell_id, chr_mutations]:
                get_leaf_mutation_tour(sample_forest, chr_data.chr_id)) {

            generate_chromosome_reads(sequencer, sample_simulation_data, chr_statistics,
                                      chr_data, sample_target.sample_name, cell_id,
                                      germline_chr_mut, chr_mutations, chr_target_regions,
                                      target_border_fluct_dist, total_steps, steps,
                                      progress_bar, SAM_stream);
        }

        return chr_statistics;
    }


    /**
     * @brief Generate simulated wild type reads on a chromosome and write their SAM alignments
     *
     * This method takes a sample target and the corresponding sample forest, it generates
     * simulated reads over the sample wild type cells up to a specified coverage, and write the
     * corresponding SAM alignments in a stream.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] sample_simulation_data is the read simulation data of the sample
     * @param[in] chr_statistics are the chromosome statistics of the tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated read come from
     * @param[in] sample_target is the sample target
     * @param[in] sample_forest is the sample forest
     * @param[in] wild_type_genomes are the wild type genomes
     * @param[in] germline_chr_mut is a pointer to the germinal chromosome mutations of the
     *          considered cell. No germinal mutation is considered when it is set to `nullptr`
     * @param[in] chr_target_regions are the regions in the chromosome targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] total_steps is the total number of steps required to complete the overall procedure
     * @param[in,out] steps is the number of performed steps
     * @param[in,out] progress_bar is the progress bar
     * @param[in,out] SAM_stream is the SAM file output stream
     * @return the sample statistics of the chromosome
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    ChrSampleStatistics&
    generate_chr_wild_type_reads(SEQUENCER& sequencer, ReadTissueSimulationData& sample_simulation_data,
                                 ChrSampleStatistics& chr_statistics,
                                 const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                                 const SequencingTargets::SampleTarget& sample_target,
                                 const std::map<Mutants::CellId, CellGenomeMutations>& wild_type_genomes,
                                 const ChromosomeMutations* germline_chr_mut,
                                 const std::vector<GenomicRegion>& chr_target_regions,
                                 BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                 const size_t& total_steps,
                                 size_t& steps, CLONES::UI::ProgressBar& progress_bar,
                                 std::ostream* SAM_stream=nullptr)
    {
        for (const auto& [cell_id, multiplicity] : sample_target.num_of_wild_types) {
            const auto& wild_cell_mutations = wild_type_genomes.at(cell_id);

            for (size_t i=0; i<multiplicity; ++i) {
                const auto& chr_mutations = wild_cell_mutations.get_chromosome(chr_data.chr_id);

                generate_chromosome_reads(sequencer, sample_simulation_data, chr_statistics,
                                          chr_data, sample_target.sample_name, cell_id,
                                          germline_chr_mut, chr_mutations, chr_target_regions,
                                          target_border_fluct_dist, total_steps, steps,
                                          progress_bar, SAM_stream);
            }
        }

        return chr_statistics;
    }

    /**
     * @brief Generate simulated reads on a chromosome and write their SAM alignments
     *
     * This method takes a list of genome mutations and a reference genome chromosome, it
     * generates simulated reads over it up to a specified coverage of the mutated genomes,
     * and write the corresponding SAM alignments in a stream.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] sample_simulation_data is the read simulation data of the sample
     * @param[in] chr_statistics are the chromosome statistics of the tissue sample
     * @param[in] chr_data is the data about the chromosome from which the simulated read come from
     * @param[in] sample_target is the sample target
     * @param[in] forest is the phylogenetic forest
     * @param[in] wild_type_genomes are the wild type genomes
     * @param[in] with_germinal_mutations is a Boolean flag to enable/disable germinal mutations
     * @param[in] chr_target_regions are the regions in the chromosome targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] total_steps is the total number of steps required to complete the overall procedure
     * @param[in,out] steps is the number of performed steps
     * @param[in,out] progress_bar is the progress bar
     * @param[in,out] SAM_stream is the SAM file output stream
     * @return the sample statistics of the chromosome
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    ChrSampleStatistics
    generate_chromosome_reads(SEQUENCER& sequencer, ReadTissueSimulationData& sample_simulation_data,
                              ChrSampleStatistics chr_statistics,
                              const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                              const SequencingTargets::SampleTarget& sample_target,
                              const PhylogeneticForest& forest,
                              const std::map<Mutants::CellId, CellGenomeMutations>& wild_type_genomes,
                              const bool& with_germinal_mutations,
                              const std::vector<GenomicRegion>& chr_target_regions,
                              BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                              const size_t& total_steps,
                              size_t& steps, CLONES::UI::ProgressBar& progress_bar,
                              std::ostream* SAM_stream=nullptr)
    {
        ChromosomeMutations const* germline_chr_mut{nullptr};
        if (with_germinal_mutations) {
            const auto& germline_mutations = forest.get_germline_mutations();

            germline_chr_mut = &(germline_mutations.get_chromosome(chr_data.chr_id));
        }

        if (sample_target.sample_id != NORMAL_SAMPLE_ID) {
            const auto sample_forest = forest.get_subforest_for({sample_target.sample_name});
            generate_chr_tumour_reads(sequencer, sample_simulation_data, chr_statistics,
                                      chr_data, sample_target, sample_forest, germline_chr_mut,
                                      chr_target_regions, target_border_fluct_dist,
                                      total_steps, steps, progress_bar, SAM_stream);
        }

        generate_chr_wild_type_reads(sequencer, sample_simulation_data, chr_statistics,
                                     chr_data, sample_target, wild_type_genomes,
                                     germline_chr_mut, chr_target_regions,
                                     target_border_fluct_dist, total_steps, steps,
                                     progress_bar, SAM_stream);

        return chr_statistics;
    }

    /**
     * @brief Generate simulated reads on a chromosome and write their SAM alignments
     *
     * This method takes a list of genome mutations and a reference genome chromosome, it
     * generates simulated reads over it up to a specified coverage of the mutated genomes,
     * and write the corresponding SAM alignments in a stream.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in, out] statistics are the sample statistics that will be updated with the chromosome read data
     * @param[in,out] simulation_data is a list of simulated data corresponding to `mutations_list` elements
     * @param[in] chr_data is the data about the chromosome from which the simulated read come from
     * @param[in] seq_targets are the sequencing targets
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] total_steps is the total number of steps required to complete the overall procedure
     * @param[in,out] steps is the number of performed steps
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics about SIDs that
     *      never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics about germinal mutations
     * @param[in,out] progress_bar is the progress bar
     * @param[in,out] SAM_stream is the SAM file output stream
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    void generate_chromosome_reads(SEQUENCER& sequencer, SampleSetStatistics& statistics,
                                   std::map<Mutants::Evolutions::TissueSampleId, ReadTissueSimulationData>& simulation_data,
                                   const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                                   const SequencingTargets& seq_targets,
                                   const std::map<ChromosomeId, std::vector<GenomicRegion>>& target_regions,
                                   BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                   const size_t& total_steps, size_t& steps,
                                   const bool& missed_SID_statistics, const bool& germinal_statistics,
                                   CLONES::UI::ProgressBar& progress_bar,
                                   std::ostream* SAM_stream=nullptr)
    {
        auto chr_name = GenomicPosition::chrtos(chr_data.chr_id);
        progress_bar.set_message("Processing chr. " + chr_name);

        const auto target_regions_it = target_regions.find(chr_data.chr_id);

        if (target_regions_it != target_regions.end()) {
            const auto& chr_target_regions = target_regions_it->second;

            ChrSampleStatistics basic_chr_stats{chr_data.chr_id,
                                                static_cast<GenomicRegion::Length>(chr_data.length),
                                                seq_targets.forest(), missed_SID_statistics,
                                                germinal_statistics};

            for (const auto& [sample_id, sample_target] : seq_targets.sample_targets()) {
                auto chr_stats = generate_chromosome_reads(sequencer, simulation_data.at(sample_id),
                                                           basic_chr_stats, chr_data, sample_target,
                                                           seq_targets.forest(),
                                                           seq_targets.wild_type_genomes(),
                                                           seq_targets.with_germinal(),
                                                           chr_target_regions, target_border_fluct_dist,
                                                           total_steps, steps, progress_bar, SAM_stream);

                statistics.add_chr_statistics(sample_target.sample_name, std::move(chr_stats),
                                              save_coverage);
            }
        }
    }

    /**
     * @brief Get the SAM stream
     *
     * @param[in] chr_data in the information available about the chromosome to be considered
     * @param[in] targets are the sequencing targets
     * @param[in] mutations_list is a list of sample mutations
     * @param[in] base_name is the prefix of the filename
     * @return the SAM stream
     */
    std::ofstream
    get_SAM_stream(const CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>& chr_data,
                   const SequencingTargets& targets,
                   const std::string& base_name="chr_",
                   const std::string& platform="ILLUMINA") const
    {
        auto chr_str = GenomicPosition::chrtos(chr_data.chr_id);

        std::string SAM_filename = base_name + chr_str + ".sam";
        auto SAM_file_path = output_directory/SAM_filename;

        size_t i{0};
        while (std::filesystem::exists(SAM_file_path)) {
            if (!std::filesystem::is_regular_file(SAM_file_path)) {
                throw Error<std::runtime_error>("\"" + to_string(SAM_file_path)
                                                 + "\" is not a regular file.");
            }
            SAM_filename = base_name + chr_str + "_"
                            + std::to_string(i++) + ".sam";
            SAM_file_path = output_directory/SAM_filename;
        }

        auto SAM_stream = std::ofstream(SAM_file_path);

        // write the SAM header
        SAM_stream << "@HD\tVN:1.6\tSO:unknown" << std::endl;
        SAM_stream << "@SQ\tSN:" << chr_data.name << "\tLN:" << chr_data.length
                << "\tAN:chr"<< chr_str << ", chromosome" << chr_str
                << ",chromosome_" << chr_str << ",chr_" << chr_str << std::endl;
        for (const auto& [sample_id, sample_target] : targets.sample_targets()) {
            SAM_stream << "@RG\tID:" << sample_target.sample_name
                       << "\tSM:" << sample_target.sample_name
                       << "\tPL:" << platform << std::endl;
        }

        return SAM_stream;
    }

    /**
     * @brief Record the quantity of DNA to be sequenced from a cell
     *
     * This method record the quantity of DNA to be sequenced from a cell
     * according to a set of target regions. This method also supports
     * sequencing partition by chromosome.
     *
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in] sample_data is the structure storing the quantity of DNA
     *    to be sequenced according to `target_regions` and `chromosome_ids`
     * @param[in] non_relevant_in_sample is the structure storing the quantity
     *    of DNA in `target_regions` that will not be sequenced by the current
     *    task because it chromosome in not contained by `chromosome_ids`
     * @param[in] cell_mutations is the cell mutations whose DNA has
     *    to be sequenced
     * @param[in] target_regions is a structure storing the regions targeted by
     *    the sequencing process. It is a map from the chromosome identifiers
     *    to sorted vectors of target regions in the corresponding chromosome
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param chromosome_ids is the chromosome identifiers whose sequencing
     *    is performed by the current task.
     */
    template<IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
    void record_allelic_size_in_targets(ReadTissueSimulationData& sample_data,
                                        size_t& non_relevant_in_sample,
                                        const GenomeMutations& cell_mutations,
                                        const std::map<ChromosomeId, std::vector<GenomicRegion>>& target_regions,
                                        BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                        const std::set<ChromosomeId>& chromosome_ids)
    {
        for (const auto& [chr_id, chr_mutations]: cell_mutations.get_chromosomes()) {
            const auto target_regions_it = target_regions.find(chr_id);

            if (target_regions_it != target_regions.end()) {
                const auto& chr_target_regions = target_regions_it->second;

                size_t in_targets{0};
                for (const auto& [allele_id, allele_mutations]: chr_mutations.get_alleles()) {

                    ChrPosition pos{0};
                    auto target_it = chr_target_regions.begin();
                    for (const auto& [frag_pos, fragment]: allele_mutations.get_fragments()) {

                        // skip target regions that end before the fragment
                        while (target_it != chr_target_regions.end()
                                && target_it->ends_before(fragment)) {
                            ++target_it;
                        }

                        // while the target region overlaps the fragment
                        while (target_it != chr_target_regions.end()
                                && target_it->overlaps(fragment)) {

                            // we expand here the target to account for target changes.
                            // Notice that the target border fluctuations are
                            // re-sampled when actual sequencing is performed and the
                            // two samples may differs. However, on the average, the
                            // effect of the expansion should be mitigated
                            const auto target_exp = target_it->get_expanded(
                              -target_border_fluct_dist(random_generator),
                              target_border_fluct_dist(random_generator)
                            );

                            // evaluate the overlap between the fragment and the region
                            const auto targeted_region = intersect(target_exp, fragment);

                            if (pos <= targeted_region.end()) {

                                // add the overlap size + the target fluctuations
                                in_targets += targeted_region.end() + 1
                                                - std::max(pos, targeted_region.begin());

                                pos = targeted_region.end() + 1;
                            }

                            ++target_it;
                        }

                        // the same target region may overlap two successive fragments
                        if (target_it != chr_target_regions.begin()) {
                            --target_it;
                        }
                    }
                }

                if (chromosome_ids.count(chr_id)>0) {
                    sample_data.non_covered_allelic_size += in_targets;
                } else {
                    non_relevant_in_sample += in_targets;
                }
            }
        }
    }

    /**
     * @brief Trim the target regions
     *
     * This method trims the target regions according to a reference genome so that any
     * target region is contained in the associated chromosome.
     *
     * @param reference is a reference genome
     * @param target_regions is a vector of target regions
     * @return A vector of regions in the reference genome that exclusively contains
     *   all non-empty intersections between regions in `target_regions` and the
     *   `reference`.
     */
    static std::vector<GenomicRegion>
    trim_target_regions(const GenomeMutations& reference,
                        const std::vector<GenomicRegion>& target_regions)
    {
        std::vector<GenomicRegion> output;

        output.reserve(target_regions.size());

        const auto& r_chromosomes = reference.get_chromosomes();
        for (const auto& target_region : target_regions) {
            const auto r_chr_it = r_chromosomes.find(target_region.get_chromosome_id());

            if (r_chr_it != r_chromosomes.end()) {

                const auto chr_size = r_chr_it->second.size();

                const auto target_begin = target_region.begin();
                const auto target_end = std::min(target_region.end(), chr_size);

                // the target region begins beyond the chromosome end
                if (target_end >= target_begin) {
                    output.emplace_back(target_region.get_chromosome_id(),
                                        target_begin, target_end);
                }
            }
        }

        return output;
    }

    /**
     * @brief Get the total target size
     *
     * This method computes the sum of all target regions.
     *
     * @param target_regions are the target regions
     * @return the sum of all target regions.
     */
    static size_t get_total_target_size(const std::map<ChromosomeId, std::vector<GenomicRegion>>& target_regions)
    {
        size_t total_target_size{0};
        for (const auto& [chr_id, chr_target_regions]: target_regions) {
            for (const auto& target_region : chr_target_regions) {
                total_target_size += target_region.size();
            }
        }

        return total_target_size;
    }

    /**
     * @brief Compute the number of templates to be produced by sequencing
     *
     * @param total_target_size is the total DNA target size
     * @return The number of templates to be produced to cover the total target size
     */
    size_t get_num_of_templates(const size_t total_target_size) const
    {
        // compute missing templates
        const size_t total_read_size = (read_type==ReadType::PAIRED_READ?2:1)*read_size;
        return static_cast<size_t>(total_target_size/total_read_size);
    }

    /**
     * @brief Compute the initial read simulation data
     *
     * This method computes the quantity of DNA to be sequenced and the
     * number of reads to be simulated per sample.
     * Notice that the parameters `target_regions` and `chromosome_ids`
     * have two different roles: the former specifies which regions are
     * targeted during the over-all sequencing process; the latter
     * specifies the identifiers of the chromosomes whose reads are
     * produced by the current task.
     * In particular, the average coverage of the produced reads and
     * the coverage specified as the parameter `coverage` may differ
     * when `chromosome_ids` does not contain all the identifiers of
     * the genome chromosomes because the method simulates random
     * selections of templates from the chromosomes in
     * `chromosome_ids` over the whole set of chromosomes. On the
     * contrary, the average coverage of the produced reads in the
     * regions `target_regions` should be that specified by the
     * parameter `coverage`.
     *
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in] seq_targets are the sequencing targets
     * @param[in] target_regions are the targeted regions
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] chromosome_ids is the set of chromosome identifiers
     *       whose reads will be simulated
     * @param[in] coverage is the aimed coverage
     * @return the list of the initial sample read simulation data.
     *       The order of the returned list matches that of
     *       `mutations_list`
     */
    template<IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
    std::map<Mutants::Evolutions::TissueSampleId, ReadTissueSimulationData>
    get_initial_data(const SequencingTargets& seq_targets,
                     const std::map<ChromosomeId, std::vector<GenomicRegion>>& target_regions,
                     BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                     const std::set<ChromosomeId>& chromosome_ids,
                     const double& coverage)
    {
        // compute complete and non relevant allelic sizes
        std::map<Mutants::Evolutions::TissueSampleId, ReadTissueSimulationData> simulation_data;
        std::map<Mutants::Evolutions::TissueSampleId, size_t> non_relevant;

        const auto& forest = seq_targets.forest();
        for (const auto& [leaf_id, leaf_mutations]: get_leaf_mutation_tour(forest)) {
            const auto leaf = forest.get_node(leaf_id);
            const auto sample_id = leaf.get_sample().get_id();

            record_allelic_size_in_targets(simulation_data[sample_id], non_relevant[sample_id],
                                           leaf_mutations, target_regions, target_border_fluct_dist,
                                           chromosome_ids);
        }

        const auto total_target_size = get_total_target_size(target_regions);
        const auto aimed_DNA_quantity = total_target_size*coverage;

        const auto& wild_type_genomes = seq_targets.wild_type_genomes();
        for (const auto& [sample_id, sample_target]: seq_targets.sample_targets()) {
            size_t& non_relevant_in_sample = non_relevant[sample_id];
            ReadTissueSimulationData& sample_data = simulation_data[sample_id];
            for (const auto& [cell_id, num_of_cells]: sample_target.num_of_wild_types) {
                record_allelic_size_in_targets(sample_data, non_relevant_in_sample,
                                               wild_type_genomes.at(cell_id),
                                               target_regions, target_border_fluct_dist,
                                               chromosome_ids);
            }

            if (sample_id != NORMAL_SAMPLE_ID
                    && sample_data.non_covered_allelic_size < aimed_DNA_quantity) {

                const double max_coverage = static_cast<double>(sample_data.non_covered_allelic_size)
                                                / total_target_size;

                std::ostringstream oss;
                oss << "The maximum coverage for sample \""
                    << sample_target.sample_name
                    << "\" without PCR amplification is " << max_coverage << ".";

                throw CLONES::Error<NotEnoughDNA>(oss.str());
            }
        }

        // compute missing templates
        const size_t num_of_templates =  get_num_of_templates(static_cast<size_t>(aimed_DNA_quantity));
        for (auto& [sample_id, sample_data] : simulation_data) {

            const size_t& non_relevant_in_sample = non_relevant[sample_id];

            // compute the probability for a template to cover a nucleotide in an allele of
            // a relevant chromosome
            const size_t total_allelic_size = sample_data.non_covered_allelic_size + non_relevant_in_sample;
            const double hit_probability = static_cast<double>(sample_data.non_covered_allelic_size)
                                                / total_allelic_size;

            // get the number of templates that cover a relevant chromosome
            std::binomial_distribution<size_t> b_dist(num_of_templates, hit_probability);

            if (sample_id == NORMAL_SAMPLE_ID) {
                sample_data.missing_templates = b_dist(random_generator);
            } else {
                // sample the number of templates for the sample until it is not greater than
                // the number of total templates in the sample
                const auto num_of_templates_in_sample =  get_num_of_templates(sample_data.non_covered_allelic_size);
                do {
                    sample_data.missing_templates = b_dist(random_generator);
                } while (sample_data.missing_templates > num_of_templates_in_sample);
            }
        }

        return simulation_data;
    }

    /**
     * @brief Get the identifiers of the chromosomes in the genome
     *
     * This method deduces the identifiers of the chromosomes in the
     * considered genome.
     *
     * @param[in] genome_mutations is a genome mutations
     * @return the set of identifiers of the genome chromosomes
     */
    static std::set<ChromosomeId>
    get_genome_chromosome_ids(const GenomeMutations& genome)
    {
        std::set<ChromosomeId> chr_ids;
        for (const auto& [chr_id, chr_mutations] : genome.get_chromosomes()) {
            chr_ids.insert(chr_id);
        }

        return chr_ids;

    }

    /**
     * @brief Generate simulated reads
     *
     * This method takes a list of sample mutations and it generates simulated reads up to a
     * specified coverage of the mutated genomes. The base-coverage and SID occurrences are
     * collected and, upon request, the SAM alignments corresponding to the produced reads
     * are saved.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in,out] seq_targets are the sequencing targets
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] chromosome_ids is the set of chromosome identifiers whose reads will be
     *      simulated
     * @param[in] coverage is the aimed coverage
     * @param[in] base_name is the prefix of the filename
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics about SIDs that
     *      never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics about germinal mutations
     * @param[in] progress_bar is the progress bar
     * @return the statistics about the generated reads
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    SampleSetStatistics generate_reads(SEQUENCER& sequencer, SequencingTargets& seq_targets,
                                       const std::map<ChromosomeId, std::vector<GenomicRegion>>& target_regions,
                                       BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                       const std::set<ChromosomeId>& chromosome_ids,
                                       const double& coverage, const std::string& base_name,
                                       const bool& missed_SID_statistics, const bool& germinal_statistics,
                                       UI::ProgressBar& progress_bar)
    {
        auto read_simulation_data = get_initial_data(seq_targets, target_regions,
                                                     target_border_fluct_dist,
                                                     chromosome_ids, coverage);

        using namespace CLONES::IO::FASTA;

        IndexedReader<ChromosomeData<Sequence>> chr_reader(ref_genome_filename);

        const auto relevant_chr_names = get_relevant_chr_names(chr_reader, seq_targets.forest(),
                                                               chromosome_ids);

        size_t total_steps = 2*relevant_chr_names.size()*seq_targets.sample_targets().size();
        for (const auto& [sample_id, sample_data]: read_simulation_data) {
            total_steps += sample_data.non_covered_allelic_size;
        }

        SampleSetStatistics statistics(output_directory);

        size_t steps{0};
        ChromosomeData<Sequence> chr_data;
        for (const auto& chr_name: relevant_chr_names) {
            chr_reader.read(chr_data, chr_name, progress_bar);
            progress_bar.set_progress((100*(++steps))/total_steps);

            if (write_SAM) {
                std::ofstream SAM_stream = get_SAM_stream(chr_data, seq_targets, base_name,
                                                          sequencer.get_platform_name());

                generate_chromosome_reads(sequencer, statistics, read_simulation_data,
                                          chr_data, seq_targets, target_regions,
                                          target_border_fluct_dist,
                                          total_steps, steps, missed_SID_statistics,
                                          germinal_statistics, progress_bar, &SAM_stream);
            } else {
                generate_chromosome_reads(sequencer, statistics, read_simulation_data,
                                          chr_data, seq_targets, target_regions,
                                          target_border_fluct_dist,
                                          total_steps, steps, missed_SID_statistics,
                                          germinal_statistics, progress_bar);
            }

            statistics.chr_ids.insert(chr_data.chr_id);
        }

        progress_bar.set_progress(100, "Reads simulated");

        return statistics;
    }

    /**
     * @brief A constructor
     *
     * @param[in] output_directory is the output directory
     * @param[in] ref_genome_filename is reference genome filename
     * @param[in] read_type is the type of the produced-read, i.e., single or paired-read
     * @param[in] read_size is the size of the output reads
     * @param[in] insert_size_distribution is the insert size distribution
     * @param[in] max_insert_size is the maximum size of the insert
     * @param[in] num_of_PCR_cycles is the number of PCR cycles performed to amplify
     *    the library after the fragmentation
     * @param[in] PCR_efficiency is the probability that a fragment is duplicated
     *    by PCR during a PCR cycle
     * @param[in] PCR_error_rate is the PCR error rate
     * @param[in] mode is the SAM generator output mode
     * @param[in] save_coverage is a flag to enable/disable storage of coverage data
     * @param[in] template_name_prefix is the template name prefix
     * @param[in] seed is the random generator seed
     */
    ReadSimulator(const std::filesystem::path& output_directory,
                  const std::filesystem::path& ref_genome_filename,
                  const ReadType read_type, const size_t read_size,
                  const std::normal_distribution<double> insert_size_distribution,
                  const size_t max_insert_size,
                  const size_t num_of_PCR_cycles, const double PCR_efficiency,
                  const double PCR_error_rate,
                  const Mode mode, const bool save_coverage,
                  const std::string& template_name_prefix, const int& seed):
        read_type(read_type), read_size{read_size},
        insert_size_mean{insert_size_distribution.mean()}, insert_size_dist{},
        write_SAM(false), save_coverage(save_coverage), random_generator(seed),
        output_directory(output_directory), ref_genome_filename(ref_genome_filename),
        num_of_reads(0), hamming_distance_threshold(30),
        template_name_prefix(template_name_prefix), PCR_cycles{num_of_PCR_cycles},
        PCR_error_rate{PCR_error_rate}
    {
        namespace fs = std::filesystem;

        if (!fs::exists(this->ref_genome_filename)) {
            throw Error<std::domain_error>("\"" + to_string(ref_genome_filename)
                                            + "\" does not exist.");
        }

        if (!fs::is_regular_file(this->ref_genome_filename)) {
            throw Error<std::domain_error>("\"" + to_string(ref_genome_filename)
                                            + "\" is not a regular file.");
        }

        if (PCR_efficiency > 1 || PCR_efficiency < 0) {
            throw Error<std::domain_error>("The PCR efficiency must be a value "
                                           "in [0,1]");
        }

        PCR_efficiency_dist = std::bernoulli_distribution(PCR_efficiency);

        if (PCR_error_rate >= 1 || PCR_error_rate < 0) {
            throw Error<std::domain_error>("The PCR error rate must be a value "
                                           "in [0,1)");
        }

        if (PCR_error_rate != 0) {
            PCR_error_dist = std::geometric_distribution<size_t>(PCR_error_rate);
        }

        std::ifstream ref_stream(ref_genome_filename);
        int c = ref_stream.get();

        if (c != EOF && c != '>') {
            throw Error<std::domain_error>("\"" + to_string(ref_genome_filename)
                                            + "\" is not a FASTA file.");
        }

        try {
            const auto lower_cut = static_cast<double>(read_size);
            const auto upper_cut = static_cast<double>(max_insert_size);

            const auto fitted = insert_dist_type::fit_untruncated(insert_size_distribution.mean(),
                                                                  insert_size_distribution.stddev(),
                                                                  lower_cut, upper_cut);

            insert_size_dist = insert_dist_type(fitted, lower_cut, upper_cut);
        } catch (std::invalid_argument& e) {
            throw CLONES::Error<std::domain_error>(std::string("Invalid insert size "
                                                               "distribution: ")
                                                   + e.what());
        }

        // create, or overwrite, the output directory only once all the
        // other parameters have been validated
        if (fs::exists(this->output_directory)) {
            if (mode==Mode::CREATE) {
                throw Error<std::domain_error>("\"" + to_string(output_directory)
                                                + "\" already exists.");
            }

            if (!fs::is_directory(this->output_directory)) {
                throw Error<std::domain_error>("\"" + to_string(output_directory)
                                                + "\" is not a directory.");
            }

            if (mode==Mode::OVERWRITE) {
                fs::remove_all(this->output_directory);
            }
        }

        fs::create_directory(this->output_directory);
    }

    /**
     * @brief Get the sorted list of relevant names
     *
     * This method identifies the chromosomes whose identifiers appear
     * in both `mutations_list` and `chromosome_ids` and build the
     * list of their names sorted according their position in the
     * file indexed by `chr_reader`.
     *
     * @param[in] chr_reader is the indexed reader of the FASTA file
     *      containing the chromosome sequences
     * @param[in] forest is a phylogenetic forest
     * @param[in] chromosome_ids is a list of chromosome identifiers
     * @return the list of their names sorted according their
     *      position in the file indexed by `chr_reader`
     */
    std::list<std::string>
    get_relevant_chr_names(const CLONES::IO::FASTA::IndexedReader<CLONES::IO::FASTA::ChromosomeData<CLONES::IO::FASTA::Sequence>>& chr_reader,
                           const PhylogeneticForest& forest,
                           const std::set<ChromosomeId>& chromosome_ids)
    {
        const auto chr_ids = get_genome_chromosome_ids(forest.get_germline_mutations());
        std::set<ChromosomeId> relevant_ids;
        std::set_intersection(chr_ids.begin(), chr_ids.end(),
                              chromosome_ids.begin(), chromosome_ids.end(),
                              std::inserter(relevant_ids, relevant_ids.begin()));

        std::list<std::string> relevant_names;
        for (const auto& chr_id : relevant_ids) {
            relevant_names.push_back(GenomicPosition::chrtos(chr_id));
        }

        return chr_reader.get_index().sort_according_offset(relevant_names);
    }


    /**
     * @brief Get the default target regions for the wild-type genome of a forest
     *
     * @param forest is a phylogenetic forest
     * @return the default target regions for the wild-type genome of a forest
     */
    static std::vector<GenomicRegion> get_default_target_regions(const PhylogeneticForest& forest)
    {
        // the germline mutations have the same chromosomes as the wild-type
        // genomes. Moreover, `get_wild_type_genomes()` returns a temporary
        // map, so a reference to one of its genomes would dangle.
        const auto& germline_mutations = forest.get_germline_mutations();

        std::vector<GenomicRegion> target_regions;
        for (const auto& [chr_id, chr_mutations]: germline_mutations.get_chromosomes()) {
            target_regions.emplace_back(chr_id, chr_mutations.size());
        }

        return target_regions;
    }

    /**
     * @brief Partition, and sort target regions
     *
     * This static method partitions target regions according to the region
     * chromosomes and sorts them according to their position in the chromosome.
     *
     * @param target_regions is the vector of the targeted regions
     * @return a map that associates the chromosomes to the sorted vector
     *      of the target regions occurring in them. If no target regions
     *      occurs in a chromosome, the chromosome is not listed in the
     *      map.
     */
    static std::map<ChromosomeId, std::vector<GenomicRegion>>
    partition_and_sort(const std::vector<GenomicRegion>& target_regions)
    {
        std::map<ChromosomeId, std::vector<GenomicRegion>> target_map;

        for (const auto& region: target_regions) {
            target_map[region.get_chromosome_id()].push_back(region);
        }

        CLONES::order<GenomicRegion> region_cmp;
        for (auto& [chr_id, regions] : target_map) {
            std::sort(regions.begin(), regions.end(), region_cmp);
        }

        return target_map;
    }

public:

    /**
     * @brief The empty constructor
     *
     * This constructor builds a valid simulator that is not bound to any
     * reference genome or output directory. It neither checks nor creates
     * any file, and it is meant to provide default-constructible objects,
     * e.g., to be replaced by assignment later.
     *
     * The simulator produces single reads having size 150. Its insert
     * size distribution has mean 650 and standard deviation 100, and it
     * is truncated to the interval \f$[150, 950]\f$, i.e., from the read
     * size to the mean plus three standard deviations; the parameters of
     * the untruncated normal distribution are fitted by
     * `truncated_normal_distribution::fit_untruncated()`.
     *
     * Moreover:
     * - SAM files and coverage data are not saved;
     * - the output directory and the reference genome filename are empty;
     * - the random generator is default-constructed, i.e., it uses its
     *   default seed;
     * - the Hamming distance threshold for reads is 30;
     * - the template name prefix is "r";
     * - the number of PCR cycles is set to 0;
     * - the PCR efficiency is set to 1.0;
     * - the PCR error rate is set to 0.0.
     *
     * @throw std::domain_error if the insert size distribution cannot be
     *      fitted. This cannot happen with the above parameters
     */
    ReadSimulator():
        read_type(ReadType::SINGLE_READ), read_size(150),
        insert_size_mean(650), insert_size_dist{}, write_SAM(false),
        save_coverage(false), random_generator(), output_directory(""), ref_genome_filename(""),
        num_of_reads(0), hamming_distance_threshold(30), template_name_prefix("r"),
        PCR_cycles{0}, PCR_efficiency_dist{1.0}, PCR_error_rate{0.0}
    {
        constexpr double insert_size_stddev = 100;
        const double max_insert_size = insert_size_mean+3*insert_size_stddev;

        try {

            const auto fitted = insert_dist_type::fit_untruncated(insert_size_mean, insert_size_stddev,
                                                                  read_size, max_insert_size);

            insert_size_dist = insert_dist_type(fitted, read_size, max_insert_size);
        } catch (std::invalid_argument& e) {
            throw CLONES::Error<std::domain_error>(std::string("Invalid insert size "
                                                               "distribution: ")
                                                   + e.what());
        }
    }

    /**
     * @brief Create a simulator that produces single reads
     *
     * @param[in] output_directory is the output directory
     * @param[in] ref_genome_filename is reference genome filename
     * @param[in] read_size is the size of the output reads
     * @param[in] num_of_PCR_cycles is the number of PCR cycles performed to amplify
     *    the library after the fragmentation
     * @param[in] PCR_efficiency is the probability that a fragment is duplicated
     *    by PCR during a PCR cycle
     * @param[in] PCR_error_rate is the PCR error rate
     * @param[in] mode is the SAM generator output mode
     * @param[in] save_coverage is a flag to enable/disable storage of coverage data
     * @param[in] template_name_prefix is the template name prefix
     * @param[in] seed is the random generator seed
     */
    ReadSimulator(const std::filesystem::path& output_directory,
                  const std::filesystem::path& ref_genome_filename,
                  const size_t& read_size,
                  const size_t num_of_PCR_cycles = 0,
                  const double PCR_efficiency = 1.0,
                  const double PCR_error_rate = 0.0,
                  const Mode mode=Mode::CREATE,
                  const bool& save_coverage=false,
                  const std::string& template_name_prefix="r", const int& seed=0):
        ReadSimulator(output_directory, ref_genome_filename, ReadType::SINGLE_READ, read_size,
                      std::normal_distribution<double>(read_size, 0), read_size,
                      num_of_PCR_cycles, PCR_efficiency, PCR_error_rate, mode,
                      save_coverage, template_name_prefix, seed)
    {}

    /**
     * @brief Create a simulator that produces paired reads
     *
     * @param[in] output_directory is the SAM output directory
     * @param[in] ref_genome_filename is reference genome filename
     * @param[in] read_size is the size of the output reads
     * @param[in] insert_size_distribution is the insert size distribution
     * @param[in] max_insert_size is the maximum insert size
     * @param[in] num_of_PCR_cycles is the number of PCR cycles performed to amplify
     *    the library after the fragmentation
     * @param[in] PCR_efficiency is the probability that a fragment is duplicated
     *    by PCR during a PCR cycle
     * @param[in] PCR_error_rate is the PCR error rate
     * @param[in] mode is the SAM generator output mode
     * @param[in] save_coverage is a flag to enable/disable storage of coverage data
     * @param[in] template_name_prefix is the template name prefix
     * @param[in] seed is the random generator seed
     */
    ReadSimulator(const std::filesystem::path& output_directory,
                  const std::filesystem::path& ref_genome_filename,
                  const size_t& read_size,
                  const std::normal_distribution<double>& insert_size_distribution,
                  const size_t& max_insert_size,
                  const size_t num_of_PCR_cycles = 0,
                  const double PCR_efficiency = 1.0,
                  const double PCR_error_rate = 0.0,
                  const Mode mode=Mode::CREATE, const bool& save_coverage=false,
                  const std::string& template_name_prefix="r", const int& seed=0):
        ReadSimulator{output_directory, ref_genome_filename, ReadType::PAIRED_READ,
                      read_size, insert_size_distribution, max_insert_size,
                      num_of_PCR_cycles, PCR_efficiency, PCR_error_rate,
                      mode, save_coverage, template_name_prefix, seed}
    {}

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] chromosome_ids is the set of chromosome identifiers whose reads will be
     *      simulated
     * @param[in] coverage is the aimed coverage
     * @param[in] produce_normal_sample is a Boolean flag to produce/avoid a normal sample
     * @param[in] purity is ratio between the number of sampled tumour cells, which are
     *              represented in the mutation list, and that of the overall sampled
     *              cells which contains normal cells too
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                   const std::vector<GenomicRegion>& target_regions,
                                   BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                   const std::set<ChromosomeId>& chromosome_ids,
                                   const double& coverage, const bool& produce_normal_sample,
                                   const double purity, const bool& with_pre_neoplastic=true,
                                   const bool& with_germinal=true, const std::string& base_name="chr_",
                                   const bool& missed_SID_statistics=false,
                                   const bool& germinal_statistics=false,
                                   std::ostream& progress_bar_stream=std::cout,
                                   const bool quiet=false)
    {
        using namespace CLONES;

        if (coverage < 0) {
            throw Error<std::domain_error>("The coverage value must be non-negative: got "
                                           + std::to_string(coverage) + ".");
        }

        if (purity < 0 || purity > 1) {
            throw Error<std::domain_error>("The purity value must be in [0,1]: got "
                                           + std::to_string(purity) + ".");

        }

        if (read_type == ReadType::PAIRED_READ
                && !sequencer.supports_paired_reads()) {
            throw Error<std::domain_error>(sequencer.get_model_name()
                                           + " does not support paired reads.");
        }

        auto seq_targets = SequencingTargets::get_targets(random_generator, forest,
                                                          produce_normal_sample,
                                                          purity,
                                                          with_pre_neoplastic,
                                                          with_germinal);

        const auto trimmed_target_regions = trim_target_regions(forest.get_germline_mutations(),
                                                                target_regions);

        const auto target_map = partition_and_sort(trimmed_target_regions);

        UI::ProgressBar progress_bar(progress_bar_stream, quiet);

        return generate_reads<SEQUENCER>(sequencer, seq_targets, target_map,
                                         target_border_fluct_dist,
                                         chromosome_ids, coverage, base_name,
                                         missed_SID_statistics,
                                         germinal_statistics, progress_bar);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] chromosome_ids is the set of chromosome identifiers whose reads will be
     *      simulated
     * @param[in] coverage is the aimed coverage
     * @param[in] produce_normal_sample is a Boolean flag to produce/avoid a normal sample
     * @param[in] purity is ratio between the number of sampled tumour cells, which are
     *              represented in the mutation list, and that of the overall sampled
     *              cells which contains normal cells too
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          const std::set<ChromosomeId>& chromosome_ids,
                                          const double& coverage, const bool& produce_normal_sample,
                                          const double purity, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        std::discrete_distribution<int> target_border_fluct_dist{1.0};

        return this->operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                                chromosome_ids, coverage, produce_normal_sample, purity,
                                with_pre_neoplastic, with_germinal, base_name,
                                missed_SID_statistics, germinal_statistics,
                                progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] chromosome_ids is the set of chromosome identifiers whose reads will be
     *      simulated
     * @param[in] coverage is the aimed coverage
     * @param[in] produce_normal_sample is a Boolean flag to produce/avoid a normal sample
     * @param[in] purity is ratio between the number of sampled tumour cells, which are
     *              represented in the mutation list, and that of the overall sampled
     *              cells which contains normal cells too
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::set<ChromosomeId>& chromosome_ids,
                                          const double& coverage, const bool& produce_normal_sample,
                                          const double purity, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        const auto target_regions = get_default_target_regions(forest);

        return this->operator()(sequencer, forest, target_regions, chromosome_ids, coverage,
                                produce_normal_sample, purity, with_pre_neoplastic,
                                with_germinal, base_name, missed_SID_statistics,
                                germinal_statistics, progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] chromosome_ids is the set of chromosome identifiers whose reads will be
     *      simulated
     * @param[in] coverage is the aimed coverage
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                          const std::set<ChromosomeId>& chromosome_ids,
                                          const double& coverage, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          chromosome_ids, coverage, false, 1.0, with_pre_neoplastic,
                          with_germinal, base_name, missed_SID_statistics,
                          germinal_statistics, progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] chromosome_ids is the set of chromosome identifiers whose reads will be
     *      simulated
     * @param[in] coverage is the aimed coverage
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          const std::set<ChromosomeId>& chromosome_ids,
                                          const double& coverage, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        std::discrete_distribution<int> target_border_fluct_dist{1.0};

        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          chromosome_ids, coverage, with_pre_neoplastic,
                          with_germinal, base_name, missed_SID_statistics,
                          germinal_statistics, progress_bar_stream, quiet);
    }


    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] chromosome_ids is the set of chromosome identifiers whose reads will be
     *      simulated
     * @param[in] coverage is the aimed coverage
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::set<ChromosomeId>& chromosome_ids,
                                          const double& coverage, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        const auto target_regions = get_default_target_regions(forest);

        return operator()(sequencer, forest, target_regions, chromosome_ids, coverage, with_pre_neoplastic,
                          with_germinal, base_name, missed_SID_statistics, germinal_statistics,
                          progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] coverage is the aimed coverage
     * @param[in] produce_normal_sample is a Boolean flag to produce/avoid a normal sample
     * @param[in] purity is ratio between the number of sampled tumour cells, which are
     *              represented in the mutation list, and that of the overall sampled
     *              cells which contains normal cells too
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                          const double& coverage, const bool& produce_normal_sample,
                                          const double purity, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        const auto chromosome_ids = get_genome_chromosome_ids(forest.get_germline_mutations());

        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          chromosome_ids, coverage, produce_normal_sample, purity,
                          with_pre_neoplastic, with_germinal, base_name, missed_SID_statistics,
                          germinal_statistics, progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] coverage is the aimed coverage
     * @param[in] produce_normal_sample is a Boolean flag to produce/avoid a normal sample
     * @param[in] purity is ratio between the number of sampled tumour cells, which are
     *              represented in the mutation list, and that of the overall sampled
     *              cells which contains normal cells too
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          const double& coverage, const bool& produce_normal_sample,
                                          const double purity, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        std::discrete_distribution<int> target_border_fluct_dist{1.0};

        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          coverage, produce_normal_sample, purity, with_pre_neoplastic,
                          with_germinal, base_name, missed_SID_statistics,
                          germinal_statistics, progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] coverage is the aimed coverage
     * @param[in] produce_normal_sample is a Boolean flag to produce/avoid a normal sample
     * @param[in] purity is ratio between the number of sampled tumour cells, which are
     *              represented in the mutation list, and that of the overall sampled
     *              cells which contains normal cells too
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const double& coverage, const bool& produce_normal_sample,
                                          const double purity, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        const auto target_regions = get_default_target_regions(forest);

        return operator()(sequencer, forest, target_regions, coverage, produce_normal_sample,
                          purity, with_pre_neoplastic, with_germinal, base_name,
                          missed_SID_statistics, germinal_statistics, progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] coverage is the aimed coverage
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                          const double& coverage, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          coverage, false, 1.0, with_pre_neoplastic, with_germinal, base_name,
                          missed_SID_statistics, germinal_statistics, progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] coverage is the aimed coverage
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          const double& coverage, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        std::discrete_distribution<int> target_border_fluct_dist{1.0};

        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          coverage, with_pre_neoplastic, with_germinal, base_name,
                          missed_SID_statistics, germinal_statistics, progress_bar_stream,
                          quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] coverage is the aimed coverage
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const double& coverage, const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        const auto target_regions = get_default_target_regions(forest);

        return operator()(sequencer, forest, target_regions, coverage, with_pre_neoplastic, with_germinal,
                          base_name, missed_SID_statistics, germinal_statistics, progress_bar_stream,
                          quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @tparam BORDER_FLUCTUATION_DIST is the target border fluctuation distribution type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] target_border_fluct_dist is the distribution of the target border fluctuations
     * @param[in] coverage is the aimed coverage
     * @param[in] purity is the aimed sample purity
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER, IntDistribution<RANDOM_GENERATOR> BORDER_FLUCTUATION_DIST>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          BORDER_FLUCTUATION_DIST& target_border_fluct_dist,
                                          const double& coverage, const double& purity,
                                          const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          coverage, false, purity, with_pre_neoplastic, with_germinal,
                          base_name, missed_SID_statistics, germinal_statistics,
                          progress_bar_stream, quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] target_regions are the regions targeted by sequencing
     * @param[in] coverage is the aimed coverage
     * @param[in] purity is the aimed sample purity
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const std::vector<GenomicRegion>& target_regions,
                                          const double& coverage, const double& purity,
                                          const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        std::discrete_distribution<int> target_border_fluct_dist{1.0};

        return operator()(sequencer, forest, target_regions, target_border_fluct_dist,
                          coverage, purity, with_pre_neoplastic, with_germinal, base_name,
                          missed_SID_statistics, germinal_statistics, progress_bar_stream,
                          quiet);
    }

    /**
     * @brief Generate simulated reads for a list of sample genome mutations
     *
     * This method generates simulated reads for a list of sample genome mutations and,
     * if requested, writes the corresponding SAM alignments. The number of simulated reads
     * depends on the specified coverage.
     *
     * @tparam SEQUENCER is the sequencer model type
     * @param[in,out] sequencer is the sequencer
     * @param[in] forest is a phylogenetic forest
     * @param[in] coverage is the aimed coverage
     * @param[in] purity is the aimed sample purity
     * @param[in] with_pre_neoplastic is a Boolean flag to consider/avoid pre-neoplastic
     *              mutations (default: true)
     * @param[in] with_germinal is a Boolean flag to consider/avoid germinal mutations
     *              (default: true)
     * @param[in] base_name is the prefix of the filename (default: "chr_")
     * @param[in] missed_SID_statistics is a Boolean flag that enable/disable statistics
     *      about SIDs that never occurred in the chromosome reads
     * @param[in] germinal_statistics is a Boolean flag that enable/disable statistics
     *      about germinal mutations
     * @param[in] progress_bar_stream is the output stream for the progress bar
     *              (default: std::cout)
     * @param[in] quiet is a Boolean flag to avoid progress bar and user messages
     *              (default: false)
     * @return the sample set statistics about the generated reads
     */
    template<typename SEQUENCER>
        requires std::is_base_of_v<CLONES::Sequencers::BasicSequencer, SEQUENCER>
    inline SampleSetStatistics operator()(SEQUENCER& sequencer, const PhylogeneticForest& forest,
                                          const double& coverage, const double& purity,
                                          const bool& with_pre_neoplastic=true,
                                          const bool& with_germinal=true, const std::string& base_name="chr_",
                                          const bool& missed_SID_statistics=false,
                                          const bool& germinal_statistics=false,
                                          std::ostream& progress_bar_stream=std::cout,
                                          const bool quiet=false)
    {
        const auto target_regions = get_default_target_regions(forest);

        return operator()(sequencer, forest, target_regions, coverage, purity, with_pre_neoplastic,
                          with_germinal, base_name, missed_SID_statistics, germinal_statistics,
                          progress_bar_stream, quiet);
    }

    /**
     * @brief Get the simulated read size
     *
     * @return the simulated read size
     */
    inline size_t get_read_size() const
    {
        return read_size;
    }

    /**
     * @brief Get the output directory
     *
     * @return a constant reference to the output directory path
     */
    inline const std::filesystem::path& get_output_directory() const
    {
        return output_directory;
    }

    /**
     * @brief Get the insert size distribution
     *
     * @return a constant reference to the insert size distribution
     */
    inline const CLONES::truncated_normal_distribution<double>&
    get_insert_size_distribution() const
    {
        return insert_size_dist;
    }

    /**
     * @brief Enable SAM file writing
     *
     * @param[in] enable is a flag to enable(true)/disable(false) SAM file writing
     */
    inline void enable_SAM_writing(const bool& enable)
    {
        write_SAM = enable;
    }
};

}   // SequencingSimulations

}   // Mutations

}   // CLONES

#endif // __CLONES_READ_SIMULATOR__
