//
// Created by mzoll on 07/08/2026.
//

#ifndef TDBSCAN_TDBSCAN_ALGOD_H
#define TDBSCAN_TDBSCAN_ALGOD_H

#include "auxilary/auxil.h"
#include "tdbcluster.h"
#include "tdbscan_helpers.h"


namespace tdbscan {

/**
 * The main algorithm class with optimizations for discrete Ordinates.
 * Needs to be configured with a connector and a parameter set then can be fed with a sequence of blibs.
 */
template<class tBlib>
class TDBScan_AlgoD {
public: //shorthands for types

  using Time_t = typename tBlib::Time_t;
  using TimeDiff_t = typename tBlib::Time_t::TimeDiff_t;
  using Distance_t = typename tBlib::Ordinate_t::Distance_t;

  /// A set of hits, time-order is enforced automatically
  using BlibSet = std::set<tBlib>;

  struct BlibSetTimeOrder {
    /// implement the order principle for sets of blibs; order them by the earliest time blib they contain
    bool operator()(const BlibSet &lhs, const BlibSet &rhs) const;
  };

  ///a time-ordered sequence of time-ordered HitSets
  using BlibSetSequence = std::set<BlibSet, BlibSetTimeOrder>;

  using Connector_t = Connector<tBlib>;
  using CausalCluster_t = CausalCluster<tBlib>;

public: //typedefs: some internal definitions and shorthands
  //  SET_LOGGER("HiveSplitter");

  /// A set of parameters that steer the algorithm behavior
  struct TDBScan_ParameterSet {
    /// PARAM: Required multiplicity of connected !DOMs! with any hit within the time-window for to be accepted to the cluster
    unsigned int multiplicity;

    /// PARAM: Time span for emerging clusters within which hits ought to be considered:: pure positive
    Time_t emergenceTimeWindow;
    /// PARAM: Time span within which the multiplicity requirement must be met
    Time_t multiplicityTimeWindow;
    /// PARAM: When considering the multiplicity, blibs on the same Ordinate (but different time) should be individually considered
    bool multiplicityCountIdentical{false};
    /// PARAM: Connect all blibs on same Ordinate up to this time limit after the initial hit regardlessly; deactivate by setting to 0; needs to be pure positive value
    Time_t acceptAfterFirstTimeWindow{0};
    /// PARAM: Reject all blibs on same Ordinate from to this time limit after the initial hit regardlessly; deactivate by setting to 0; needs to be pure positive value
    Time_t rejectAfterFirstTimeWindow{0};
    /// PARAM: Connect all blibs on same Ordinate up to this time limit after the initial hit regardlessly; deactivate by setting to 0; needs to be pure positive value
    Time_t acceptAfterLastTimeWindow{0};
    /// PARAM: Reject all blibs on same Ordinate from to this time limit after the initial hit regardlessly; deactivate by setting to 0; needs to be pure positive value
    Time_t rejectAfterLastTimeWindow{0};
    // /// PARAM: number of overlapping !DOMs! required for (partial)subevents to be merged into a super set
    // unsigned int mergeOverlap;
    /// PARAM: ratio of overlapping blibs required for (partial)subevents to be merged into a super set
    ZeroOne earlyMergeMultiplicityRatio{1.}; //needs within [0. ... 1.]
    /// PARAM: number of overlapping blibs required for (partial)subevents to be merged into a super set
    ZeroOne lateMergeOverlapRatio{1.}; //needs within [0. ... 1.]

    ///constructor
    TDBScan_ParameterSet();
  };

protected: // internal state
  //==================
  // Properties
  //==================

  /// the time of the last processed hit
  Time_t last_now_time_{Time_t::min()};
  /// the time of the algo
  Time_t sync_time{Time_t::min()};

  /// all emerging-clusters
  std::list<CausalCluster_t> emerging_clusters_;
  /// all in-progress causal clusters
  std::list<CausalCluster_t> active_clusters_;
  /// all concluded clusters
  std::list<CausalCluster_t> concluded_clusters_;

private: //parameters
  //========================
  // Configurable Parameters
  //========================
  /// PARAM: A parameter-set to run on
  const TDBScan_ParameterSet params_;
  /// PARAM: this defines the 'physics' at play
  const Connector_t *connector_;

public: //interface
  /**
   * Constructor from a ParameterSet and Connector
   * @param params Collection of Parameters which govern the algorithm
   * @param connector Pointer to a Connector, which facilítates the comparison of hits
   */
  TDBScan_AlgoD(
    const TDBScan_ParameterSet &params,
    const Connector_t *connector);

  /** @brief ACTION
   * Perform the Splitting feeding it a series of Hits
   * Than call the Main-Algorithm and iterate over all the hits, try to form clusters of Hits and add Hits to them, discard them or form a new cluster.
   * When Hit-Series is exhausted and Clusters/Subevents have been found write them to the data-stream (either as separate frames or into the same frame).
   * Save the SplitCount also if that is wanted,
   * Push everything back into te pipeline.
   * Clean up the memory.
   * @tparam tBlibContainer any type of iterable object containing tBlibs
   * @param blibs the hits to process
   * @return a series of hits, which are the subevents (time-order in sequence and in hit-order)
   */
  template<class tBlibContainer>
  BlibSetSequence Process(const tBlibContainer &blibs);

  BlibSetSequence Process(const BlibSet &blibs);

public: // probe of internal state
  /// Get the time until which the result is static and no active hits are percolating in the algorithm/clusters
  [[nodiscard]]
  Time_t FinalizedUntil() const;

  //probe into the algorithm
  bool CausallyConnected(const tBlib &b1, const tBlib &b2) const;

protected: // --- THE REAL MACHINERY ---
  //===================
  // Internal Methods
  //===================

  /**The main driver for the entire algorithm:
   * Adds a new hit to all clusters with which it is connected (including subsets of existing clusters).
   * By 'advancing' the clusters this function also causes subevents to be built when possible.
   * @param b the blib to add
   */
  void NextBlib(const tBlib &b);

  void Finalize();

private: //work on *clusters*
  /** Attempt to add Hit h to existing cluster c, or to the subset of c with which it is connected by enough hits in c
   * to meet the multiplicity condition.
   * @param c the cluster to add to
   * @param b the blib to add
  */
  bool IsConnected_Emergence(CausalCluster<tBlib> &c, const tBlib &b);

  bool IsConnected_Established(CausalCluster<tBlib> &c, const tBlib &b);
};
};

#include "tdbscan_algod.hh"

#endif //TDBSCAN_TDBSCAN_ALGOD_H
