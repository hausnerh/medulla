/**
 * @file trees.h
 * @brief Header file for the trees namespace.
 * @details This file contains the header for the trees namespace. The trees
 * namespace contains functions that read and interface with the TTrees
 * produced by the CAFAna analysis framework. Different "copying" actions can
 * be performed on the TTrees, such as a simple copy or adding systematics to
 * the output file based on the selected signal candidates and the configured
 * systematics.
 * @author mueller@fnal.gov
 */
#ifndef TREES_H
#define TREES_H
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include "detsys.h"
#include "configuration.h"

#include "TFile.h"

/**
 * @namespace sys::trees
 * @brief Namespace for functions that read and interface with the TTrees
 * produced by the CAFAna analysis framework.
 * @details This namespace contains functions that read and interface with the
 * TTrees produced by the CAFAna analysis framework. Different "copying" 
 * actions can be performed on the TTrees, such as a simple copy or the
 * addition of systematics to the output file based on the selected signal
 * candidates and the configured systematics.
 */
namespace sys::trees
{
    /**
     * @brief Type definitions for systematic indexing (variable name and
     * index).
     */
    typedef std::pair<std::string, int64_t> syst_t;
    typedef std::tuple<uint64_t, uint64_t, uint64_t, uint64_t, double> index_t;

    /**
     * @brief Copy the input TTree to the output TTree.
     * @details This function copies the input TTree to the output TTree. The
     * function loops over the input TTree and copies the values of the branches
     * to the output TTree. The output TTree is created with the same branches
     * as the input TTree.
     * @param table The table that contains the configuration for the tree.
     * @param output The output TFile.
     * @param input The input TFile.
     * @return void
     */
    void copy_tree(cfg::ConfigurationTable & table, TFile * output, TFile * input);

    /**
     * @brief Add reweightable systematics to the output TTree.
     * @details This function adds reweightable systematics to the output
     * TTree. The function loops over the input TTree to build a map for the
     * selected signal candidates to their index in the input TTree. The
     * function then loops over the neutrinos in the CAF input files and
     * populates the output TTree with the selected signal candidates and the
     * universe weights for matched neutrinos.
     * @param table The table that contains the configuration for the tree.
     * @param output The output TFile.
     * @param input The input TFile.
     * @return void
     */
    void copy_with_weight_systematics(cfg::ConfigurationTable & config, cfg::ConfigurationTable & table, TFile * output, TFile * input, sys::detsys::DetsysCalculator & calc);

    /**
     * @brief Add reweightable systematics to the output TTrees of several
     * trees, with a single pass over the weight files.
     * @details Each tree is set up as in the single-tree version, the CAF
     * input files are then read once, offering every neutrino to every tree,
     * and each tree's outputs are written in the order given. A tree's output
     * is the one its own pass would write, since it sees the neutrinos in the
     * same order. The detector systematics calculator accumulates across
     * calls, so a caller with a configured calculator should process one tree
     * at a time instead.
     * @param config The full configuration.
     * @param tables The tables that contain the configuration for each tree.
     * @param output The output TFile.
     * @param input The input TFile.
     * @param calc The detector systematics calculator.
     * @return void
     */
    void copy_with_weight_systematics(cfg::ConfigurationTable & config, std::vector<cfg::ConfigurationTable> & tables, TFile * output, TFile * input, sys::detsys::DetsysCalculator & calc);
}
#endif