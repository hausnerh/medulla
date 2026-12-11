/**
 * @file trees.cc
 * @brief Implementation file for the trees namespace.
 * @details This file contains the implementation of the functions that read
 * and interface with the TTrees produced by the CAFAna analysis framework.
 * Different "copying" actions can be performed on the TTrees, such as a simple
 * copy or adding systematics to the output file based on the selected signal
 * candidates and the configured systematics.
 * @author mueller@fnal.gov
 */
#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "trees.h"
#include "detsys.h"
#include "utilities.h"
#include "configuration.h"
#include "genie_record.h"
#include "systematic.h"
#include "weight_reader.h"

#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TH1D.h"
#include "TH2D.h"

// Copy the input TTree to the output TTree.
void sys::trees::copy_tree(cfg::ConfigurationTable & table, TFile * output, TFile * input)
{
    /**
     * @brief Create the output subdirectory following the nesting outlined
     * in the configuration file.
     */
    TDirectory * directory = (TDirectory *) output;
    directory = create_directory(directory, table.get_string_field("destination").c_str());
    directory->cd();

    /**
     * @brief Check if the exposure information ("POT", "Livetime") has
     * alread been copied and saved. If not, copy the exposure information
     * to the output TTree.
     */
    if(!directory->GetListOfKeys()->Contains("POT"))
    {
        std::cout << "Copying POT and Livetime histograms." << std::endl;
        TDirectory * parent = (TDirectory *) input;
        parent = get_parent_directory(parent, table.get_string_field("origin").c_str());
        TH1D * pot = (TH1D *) parent->Get("POT");
        TH1D * livetime = (TH1D *) parent->Get("Livetime");
        directory->WriteObject(pot, "POT");
        directory->WriteObject(livetime, "Livetime");
    }
    
    /**
     * @brief Create the output TTree with the name specified in the
     * configuration file.
     */
    TTree * output_tree = new TTree(table.get_string_field("name").c_str(), table.get_string_field("name").c_str());

    /**
     * @brief Connect to the input TTree and associated branches.
     * @details Three are N+3 branches in the input TTree, where N is the
     * number of branches in the input TTree of type double. The three
     * other branches (Run, Subrun, Evt) are of type int. This block uses
     * a single array to store the values of the double branches and three
     * separate variables to store the values of the int branches.
     */
    TTree * input_tree = (TTree *) input->Get(table.get_string_field("origin").c_str());
    int run, subrun, event;
    double br[input_tree->GetNbranches()-3];
    for (int i = 0; i < input_tree->GetNbranches()-3; i++)
        input_tree->SetBranchAddress(input_tree->GetListOfBranches()->At(i)->GetName(), br+i);
    input_tree->SetBranchAddress("Run", &run);
    input_tree->SetBranchAddress("Subrun", &subrun);
    input_tree->SetBranchAddress("Evt", &event);

    /**
     * @brief Create the branches in the output TTree following the same
     * structure as the input TTree.
     * @details The same array (type double) and three variables (type int)
     * as used above with the input TTree are used to create the branches
     * in the output TTree. The branches are created in the same order as
     * the input TTree. This process streamlines the copying of the values
     * from the input TTree to the output TTree.
     */
    for (int i = 0; i < input_tree->GetNbranches()-3; i++)
        output_tree->Branch(input_tree->GetListOfBranches()->At(i)->GetName(), br+i);
    output_tree->Branch("Run", &run);
    output_tree->Branch("Subrun", &subrun);
    output_tree->Branch("Evt", &event);

    /**
     * @brief Loop over the input TTree and copy the values to the output
     * TTree.
     */
    for(int i(0); i < input_tree->GetEntries(); ++i)
    {
        input_tree->GetEntry(i);
        output_tree->Fill();
    }

    /**
     * @brief Write the output TTree to the output ROOT file.
     */
    directory->WriteObject(output_tree, table.get_string_field("name").c_str());
}

namespace sys::trees
{
namespace
{
    /**
     * @brief A selected candidate key's rows in the input TTree, and whether
     * a neutrino of the weight files has been matched to it.
     * @details One true neutrino can be reconstructed as more than one selected
     * interaction (a split interaction), and each of those rows is a selected
     * candidate that must reach the output with the neutrino's weights. (A
     * one-entry value kept only the first such row; the others were written to
     * neither the output nor the "_nonmatched" tree, which the grid validator
     * reports as match_accounting.) The flag replaces a list of matched keys
     * that was searched linearly for every candidate, which was quadratic in
     * the number of candidates.
     */
    struct Candidate
    {
        std::vector<size_t> rows;
        bool matched{false};
    };

    /**
     * @brief The state of one `add_weights` tree while the weight files are
     * read.
     * @details Every `add_weights` tree used to make its own pass over the CAF
     * files, so a configuration with N such trees read every weight file N
     * times. Nothing in a pass depends on the tree: each tree only looks the
     * current neutrino up in its own candidate map. A job therefore holds
     * everything that belongs to one tree, and a single pass offers each
     * neutrino to every job. The constructor and finish() do what the start
     * and the end of the per-tree function did, and each job still sees the
     * neutrinos in chain order, so its output is the one the per-tree pass
     * wrote.
     */
    class WeightJob
    {
        public:

        WeightJob(cfg::ConfigurationTable & config, cfg::ConfigurationTable & table, TFile * output, TFile * input, sys::detsys::DetsysCalculator & calc);

        WeightJob(const WeightJob &) = delete;
        WeightJob & operator=(const WeightJob &) = delete;

        void attach(sys::WeightReader & reader);

        void process(sys::WeightReader & reader, size_t idn, const index_t & index);

        void finish(cfg::ConfigurationTable & config, TFile * output);

        private:

        std::string name;
        TDirectory * directory;
        sys::detsys::DetsysCalculator & calc;
        TTree * input_tree;
        std::map<std::string, double> brs;
        double nu_id;
        Int_t run, subrun, event;
        bool store_genie;
        TTree * output_tree;
        TTree * nonmatched_tree{nullptr};
        std::map<index_t, Candidate> candidates;
        std::map<std::string, Systematic *> systematics;
        std::map<std::string, TTree *> systrees;
        std::vector<SysVariable> sysvariables;
        std::map<syst_t, TH2D *> results2d;
        std::map<syst_t, TH1D *> results1d;
        std::unique_ptr<sys::GenieRecordWriter> genie_writer;
        double nominal_count{0};
    };

    WeightJob::WeightJob(cfg::ConfigurationTable & config, cfg::ConfigurationTable & table, TFile * output, TFile * input, sys::detsys::DetsysCalculator & c)
    : name(table.get_string_field("name")),
      calc(c)
    {
        /**
         * @brief Create the output subdirectory following the nesting outlined
         * in the configuration file.
         */
        directory = (TDirectory *) output;
        directory = create_directory(directory, table.get_string_field("destination").c_str());
        directory->cd();

        /**
         * @brief Check if the exposure information ("POT", "Livetime") has
         * alread been copied and saved. If not, copy the exposure information
         * to the output TTree.
         */
        if(!directory->GetListOfKeys()->Contains("POT"))
        {
            std::cout << "Copying POT and Livetime histograms." << std::endl;
            TDirectory * parent = (TDirectory *) input;
            parent = get_parent_directory(parent, table.get_string_field("origin").c_str());
            TH1D * pot = (TH1D *) parent->Get("POT");
            TH1D * livetime = (TH1D *) parent->Get("Livetime");
            directory->WriteObject(pot, "POT");
            directory->WriteObject(livetime, "Livetime");
        }

        /**
         * @brief Connect to the input TTree and associated branches.
         * @details Three are N+3 branches in the input TTree, where N is the
         * number of branches in the input TTree of type double. The three
         * other branches (Run, Subrun, Evt) are of type int. The double
         * branches are held in a map keyed by branch name, and the
         * "true_neutrino_id" branch is bound to its own variable.
         */
        input_tree = (TTree *) input->Get(table.get_string_field("origin").c_str());
        for(int i(0); i < input_tree->GetNbranches()-3; ++i)
        {
            std::string brname = input_tree->GetListOfBranches()->At(i)->GetName();

            // We explicitly handle this branch, so we skip it in this loop.
            if(brname == "true_neutrino_id")
                continue;

            // Initialize the branch value to 0 and set the branch address.
            brs[brname] = 0;
            input_tree->SetBranchAddress(brname.c_str(), &brs[brname]);
        }
        input_tree->SetBranchAddress("true_neutrino_id", &nu_id);
        input_tree->SetBranchAddress("Run", &run);
        input_tree->SetBranchAddress("Subrun", &subrun);
        input_tree->SetBranchAddress("Evt", &event);

        /**
         * @brief Check whether the GENIE event records have been requested, and
         * whether the inputs can actually supply them.
         * @details The records rest on the "true_neutrino_id" branch of the
         * selected candidate tree (checked here), and on the
         * "rec.mc.nu.genie_evtrec_idx" branch and the "GenieEvtRecTree" of the
         * CAF files (checked in attach(), once the files are open). A missing
         * ingredient downgrades the request to a warning, so that a
         * configuration file shared across samples does not fail on the samples
         * that lack the records.
         */
        store_genie = config.get_bool_field("general.store_genie_evt_rec", false);
        if(store_genie && input_tree->GetBranch("true_neutrino_id") == nullptr)
        {
            std::cerr << "Warning: 'general.store_genie_evt_rec' is set, but the tree "
                      << table.get_string_field("origin") << " has no 'true_neutrino_id' branch. "
                      << "The GENIE event records will not be stored." << std::endl;
            store_genie = false;
        }

        /**
         * @brief Create the output TTree, with the same branches as the input
         * TTree, bound to the same variables.
         */
        output_tree = new TTree(name.c_str(), name.c_str());
        for(auto & br : brs)
            output_tree->Branch(br.first.c_str(), &br.second);
        output_tree->Branch("true_neutrino_id", &nu_id);
        output_tree->Branch("Run", &run);
        output_tree->Branch("Subrun", &subrun);
        output_tree->Branch("Evt", &event);

        /**
         * @brief Create an output TTree for non-matched signal candidates
         * (cosmics, failed truth matching, or neutrinos absent from the weight
         * files), if "output.nonmatched" is set (default true).
         */
        if(config.get_bool_field("output.nonmatched", true))
        {
            nonmatched_tree = new TTree((name + "_nonmatched").c_str(), (name + "_nonmatched").c_str());
            for(auto & br : brs)
                nonmatched_tree->Branch(br.first.c_str(), &br.second);
            nonmatched_tree->Branch("Run", &run);
            nonmatched_tree->Branch("Subrun", &subrun);
            nonmatched_tree->Branch("Evt", &event);
        }

        /**
         * @brief Create the map of selected signal candidates, keyed by run,
         * subrun, event, nu_id and (optionally) the true neutrino energy.
         * @details Only entries with a valid neutrino ID are considered. That
         * is, cosmics and failed truth matching are not included in the
         * candidates map and are copied to the non-matched TTree in finish().
         */
        bool use_additional_hash = config.get_bool_field("input.use_additional_hash", false);
        for(int i(0); i < input_tree->GetEntries(); ++i)
        {
            input_tree->GetEntry(i);
            if(nu_id >= 0)
            {
                if(!use_additional_hash)
                    candidates[std::make_tuple(run, subrun, event, nu_id, 0)].rows.push_back(i);
                else
                    candidates[std::make_tuple(run, subrun, event, nu_id, brs["true_neutrino_energy"])].rows.push_back(i);
            }
        }

        /**
         * @brief Configure the systematic variables, the systematic TTrees
         * (one per type), and the weight-based systematics.
         * @details The systematics are split (by type) into separate TTrees,
         * which is enforced by the "type" field in the configuration block for
         * each systematic. The variable "systematics" is a map of Systematic
         * objects keyed by the name of the systematic parameter, each holding
         * a pointer to its output TTree and its weights vector.
         */
        for(cfg::ConfigurationTable & t : config.get_subtables("sysvar"))
        {
            sysvariables.push_back(SysVariable(t));
            calc.add_variable(sysvariables.back());
        }

        std::vector<std::string> table_types = table.get_string_vector("table_types");
        for(const std::string & s : table_types)
        {
            std::string tname = name + '_' + s;
            systrees[tname] = new TTree(
                (tname + "Tree").c_str(),
                (tname + "Tree").c_str());
            systrees[tname]->SetDirectory(nullptr);
            systrees[tname]->Branch("Run", &run);
            systrees[tname]->Branch("Subrun", &subrun);
            systrees[tname]->Branch("Evt", &event);
            systrees[tname]->SetDirectory(directory);
            systrees[tname]->SetAutoFlush(1000);
        }

        std::vector<double> default_clip = config.has_field("general.weight_clip")
            ? config.get_double_vector("general.weight_clip")
            : std::vector<double>{};

        for(cfg::ConfigurationTable & t : config.get_subtables("sys"))
        {
            std::string tname = name + '_' + t.get_string_field("type");
            systematics.insert(std::make_pair<std::string, Systematic *>(t.get_string_field("name"), new Systematic(t, systrees[tname], default_clip)));
            Systematic * tmp = systematics[t.get_string_field("name")];
            tmp->get_tree()->Branch(t.get_string_field("name").c_str(), &systematics[t.get_string_field("name")]->get_weights());
            if(tmp->get_nsigma()->size() > 0)
            {
                tmp->get_tree()->Branch((t.get_string_field("name") + "_sigma").c_str(), &systematics[t.get_string_field("name")]->get_nsigma());
            }
        }
    }

    /**
     * @brief Finish the GENIE event record checks now that the CAF files are
     * open, and create the record writer.
     * @details Writing a record requires ROOT to stream a TObject-derived
     * class. Without a compiled dictionary ROOT emulates the class well enough
     * to read it, but writing it dispatches a virtual call against an object
     * that has no vtable, which is a segmentation fault rather than a
     * recoverable error. The check is therefore made up front, and the feature
     * is disabled rather than risking a crash partway through a long job.
     */
    void WeightJob::attach(sys::WeightReader & reader)
    {
        if(store_genie && !reader.has_genie_evtrec())
        {
            std::cerr << "Warning: 'general.store_genie_evt_rec' is set, but the input CAF files "
                      << "do not carry both 'rec.mc.nu.genie_evtrec_idx' and 'GenieEvtRecTree'. "
                      << "The GENIE event records will not be stored." << std::endl;
            store_genie = false;
        }
        std::string reason;
        if(store_genie && !sys::records_are_writable(reader.get_genie_tree(), reason))
        {
            std::cerr << "Warning: 'general.store_genie_evt_rec' is set, but the GENIE event records "
                      << "cannot be written: " << reason << ". "
                      << "The GENIE event records will not be stored." << std::endl;
            store_genie = false;
        }
        genie_writer = std::make_unique<sys::GenieRecordWriter>(name + "_genieTree", directory);
    }

    /**
     * @brief Offer neutrino "idn" of the reader's current entry to this tree.
     * @details If the neutrino matches selected candidates, every selected row
     * of it gets an output entry, its universe weights and (if stored) its
     * GENIE record, so the systematic and record trees stay aligned with the
     * output TTree row by row.
     */
    void WeightJob::process(sys::WeightReader & reader, size_t idn, const index_t & index)
    {
        auto match = candidates.find(index);
        if(match == candidates.end())
            return;

        for(size_t row : match->second.rows)
        {
            input_tree->GetEntry(row);
            run = reader.get_run();
            subrun = reader.get_subrun();
            event = reader.get_event();
            calc.increment_nominal_count(1.0);
            nominal_count += 1.0;
            output_tree->Fill();

            /**
             * @brief Store the GENIE event record for the parent neutrino.
             * @details "idn" is the position of the parent neutrino within
             * "rec.mc.nu", which is what the "true_neutrino_id" branch holds
             * and what the candidates map was keyed on. The record index is
             * relative to the CAF file that is currently loaded, so it is
             * resolved against that file's own record tree. Exactly one entry
             * is appended per selected candidate.
             */
            if(store_genie)
                genie_writer->fill(reader.get_genie_tree(), reader.get_file_index(), reader.get_genie_evtrec_idx(idn));

            for(auto & [key, value] : systematics)
            {
                value->get_weights()->clear();
                if(value->get_type() == Type::kMULTISIM || value->get_type() == Type::kMULTISIGMA)
                {
                    // The weights are stored once per event. (They used to be appended
                    // inside the loop over the [[sysvar]] entries below, so a toml with
                    // N sysvars stored every weight vector N times over, e.g. a 6-point
                    // multisigma knob as 30 entries, which downstream code then took
                    // for 30 universes.)
                    reader.set(value->get_index());
                    for(size_t u(0); u < reader.get_nuniv(idn); ++u)
                        value->get_weights()->push_back(value->clip(reader.get_weight(idn, u)));
                    for(SysVariable & sv : sysvariables)
                    {
                        syst_t syskey = std::make_pair(sv.name, value->get_index());
                        if(results1d.find(syskey) == results1d.end())
                        {
                            results1d[syskey] = new TH1D((sv.name + "_" + key + "_1d").c_str(), (sv.name + "_" + key + "_1d").c_str(), 1000, -0.25, 0.25);
                            results1d[syskey]->SetDirectory(nullptr);
                            results2d[syskey] = new TH2D((sv.name + "_" + key + "_2d").c_str(), (sv.name + "_" + key + "_2d").c_str(), sv.nbins, sv.min, sv.max, reader.get_nuniv(idn), 0, reader.get_nuniv(idn));
                            results2d[syskey]->SetDirectory(nullptr);
                        }
                        const std::vector<double> & w = *value->get_weights();
                        for(size_t u(0); u < w.size(); ++u)
                            results2d[syskey]->Fill(brs[sv.name], u, w[u]);
                    }
                }
                else
                {
                    for(double & z : calc.get_zscores(key))
                        value->get_weights()->push_back(value->clip(calc.get_weight(key, brs[calc.get_variable()], z)));
                    for(SysVariable & sv : sysvariables)
                        calc.add_value(sv.name, brs[sv.name], key, brs[calc.get_variable()]);
                }
            } // End of loop over the configured systematics.

            for(auto & [key, value] : systrees)
                value->Fill();
        } // End of loop over the selected rows of this neutrino.

        match->second.matched = true;
    }

    /**
     * @brief Fill the non-matched TTree and write this tree's outputs.
     */
    void WeightJob::finish(cfg::ConfigurationTable & config, TFile * output)
    {
        if(nonmatched_tree)
        {
            // Neutrino candidates with no neutrino in the weight files (file
            // mismatching) are copied to the non-matched TTree as an "audible"
            // sign that something is amiss.
            for(auto & [key, value] : candidates)
            {
                if(value.matched)
                    continue;
                for(size_t row : value.rows)
                {
                    input_tree->GetEntry(row);
                    run = std::get<0>(key);
                    subrun = std::get<1>(key);
                    event = std::get<2>(key);
                    nonmatched_tree->Fill();
                }
            }

            // Cosmics and failed truth matching. An unmatched reco interaction
            // is given true_neutrino_id = NaN (kNoMatchValue), not a negative
            // number, so it must be checked for explicitly: NaN compares false
            // against both "< 0" and ">= 0", so without this check these
            // entries would silently be dropped from both trees.
            //
            // GetEntry(i) loads this entry's own Run/Subrun/Evt, so they are
            // written as-is. They must not be taken from the weight reader,
            // which by now sits on the last event of the chain.
            for(int i(0); i < input_tree->GetEntries(); ++i)
            {
                input_tree->GetEntry(i);
                if(nu_id < 0 || std::isnan(nu_id))
                    nonmatched_tree->Fill();
            }

            directory->WriteObject(nonmatched_tree, nonmatched_tree->GetName());
            delete nonmatched_tree;
            nonmatched_tree = nullptr;
        }

        // Write the output TTree to the output file.
        directory->WriteObject(output_tree, name.c_str());
        for(auto & [key, value] : systrees)
            directory->WriteObject(value, (key+"Tree").c_str());

        // Write the GENIE event records to the output file.
        if(store_genie)
            genie_writer->write();

        // Write the systematic histograms to the output file.
        std::string destination = config.get_string_field("output.histogram_destination", "");
        if(destination != "")
        {
            TDirectory * histogram_directory = create_directory(output, destination.c_str());
            for(auto & [key, value] : results2d)
            {
                std::string hname = value->GetName();
                histogram_directory->WriteObject(value, hname.c_str());
                for(int i(0); i < value->GetNbinsY(); ++i)
                {
                    double sum(0);
                    for(int j(0); j < value->GetNbinsX(); ++j)
                        sum += value->GetBinContent(j+1, i+1);
                    results1d[key]->Fill((sum - nominal_count) / nominal_count);
                }
                delete value;
            }
            for(auto & [key, value] : results1d)
            {
                std::string hname = value->GetName();
                histogram_directory->WriteObject(value, hname.c_str());
                delete value;
            }
        }

        // Write detector systematic histograms to the output file.
        if(calc.is_initialized())
            calc.write_results();
    }
} // namespace
} // namespace sys::trees

// Add reweightable systematics to the output TTrees of several trees, with a
// single pass over the weight files.
void sys::trees::copy_with_weight_systematics(cfg::ConfigurationTable & config, std::vector<cfg::ConfigurationTable> & tables, TFile * output, TFile * input, sys::detsys::DetsysCalculator & calc)
{
    if(tables.empty())
        return;

    // Set up every tree first (candidate maps, output and systematic trees),
    // in configuration order.
    std::vector<std::unique_ptr<WeightJob>> jobs;
    for(cfg::ConfigurationTable & table : tables)
    {
        std::cout << "Preparing weights for tree: " << table.get_string_field("origin") << std::endl;
        jobs.push_back(std::make_unique<WeightJob>(config, table, output, input, calc));
    }

    sys::WeightReader reader(config.get_string_field("input.weights"));
    for(auto & job : jobs)
        job->attach(reader);

    /**
     * @brief The single pass over the weight files.
     * @details Each neutrino in the CAF files is keyed once and offered to
     * every tree, which fills its outputs if the neutrino matches one of its
     * selected candidates.
     */
    bool use_additional_hash = config.get_bool_field("input.use_additional_hash", false);
    std::cout << "Reading the weight files once for " << jobs.size() << " tree(s)." << std::endl;
    while(reader.next())
    {
        for(size_t idn(0); idn < reader.get_nnu(); ++idn)
        {
            index_t index;
            if(!use_additional_hash)
                index = std::make_tuple(reader.get_run(), reader.get_subrun(), reader.get_event(), idn, 0);
            else
                index = std::make_tuple(reader.get_run(), reader.get_subrun(), reader.get_event(), idn, (double)reader.get_energy(idn));
            for(auto & job : jobs)
                job->process(reader, idn, index);
        }
    }

    // Write each tree's outputs, in configuration order.
    for(auto & job : jobs)
        job->finish(config, output);
}

// Add reweightable systematics to the output TTree of one tree (its own pass
// over the weight files).
void sys::trees::copy_with_weight_systematics(cfg::ConfigurationTable & config, cfg::ConfigurationTable & table, TFile * output, TFile * input, sys::detsys::DetsysCalculator & calc)
{
    std::vector<cfg::ConfigurationTable> tables{table};
    copy_with_weight_systematics(config, tables, output, input, calc);
}
