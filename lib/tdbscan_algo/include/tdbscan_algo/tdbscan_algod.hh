/**
 * \file TDBScan_AlgoDd.hh
 *
 * (c) 2026
 *
 * \author Marcel Zoll <marcel.zoll.physics@gmail.com>
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <cassert>
#include <format>


#include "external/common_clib/trivial_logging.h"

//===========================================
//============== IMPLEMENTATION =============
//===========================================

namespace tdbscan {
using namespace std;

//=============== namespace tdbscan::details =================

//=============== class TDBScan_ParameterSet =================


template<class tBlib>
TDBScan_AlgoD<tBlib>::TDBScan_ParameterSet::TDBScan_ParameterSet() {};


//=============== class TDBScan_AlgoD =================================

template<class tBlib>
bool
TDBScan_AlgoD<tBlib>::BlibSetTimeOrder::operator()(const BlibSet &lhs, const BlibSet &rhs) const {
  return lhs.cbegin()->getTime() < rhs.cbegin()->getTime();
}

template<class tBlib>
TDBScan_AlgoD<tBlib>::TDBScan_AlgoD(
  const TDBScan_ParameterSet &params,
  const Connector_t *const connector) : params_(params),
                                        connector_(connector) {
  if (params_.multiplicity <= 0)
    LOG_FATAL("Multiplicity should be greater than zero");
  if (params_.multiplicityTimeWindow <= 0.0)
    LOG_FATAL("TimeWindow should be greater than zero");
  if (params_.acceptAfterFirstTimeWindow < TimeDiff_t{0.})
    LOG_FATAL("AcceptTimeWindow cannot be negative");
  if (params_.rejectAfterFirstTimeWindow < TimeDiff_t{0.})
    LOG_FATAL("RejectTimeWindow cannot be negative");
  if (params_.acceptAfterLastTimeWindow < TimeDiff_t{0.})
    LOG_FATAL("AcceptTimeWindow cannot be negative");
  if (params_.rejectAfterLastTimeWindow < TimeDiff_t{0.})
    LOG_FATAL("RejectTimeWindow cannot be negative");

  // if (params_.mergeOverlap==0)
  //    LOG_WARNn("RequiredDOMOverlap configured with 0, everything will be merged");

  if (params_.rejectAfterFirstTimeWindow <= params_.acceptAfterFirstTimeWindow)
    LOG_FATAL("RejectTimeWindow needs to be greater than AcceptTimeWindow");
  if (params_.rejectAfterLastTimeWindow <= params_.acceptAfterLastTimeWindow)
    LOG_FATAL("RejectTimeWindow needs to be greater than AcceptTimeWindow");

  if (!connector_)
    LOG_ERROR("No ConnectionBlock defined!");

  LOG_INFO("This is TDBScan!");
  LOG_DEBUG("Leaving Init()");
};


template<class tBlib>
template<class tBlibContainer>
typename TDBScan_AlgoD<tBlib>::BlibSetSequence
TDBScan_AlgoD<tBlib>::Process(const tBlibContainer &blibs) {
  LOG_DEBUG("Entering Process()");
  concluded_clusters_.clear();
  active_clusters_.clear();
  emerging_clusters_.clear();

  //enforce time-order be converting to an explicit time-ordered container
  BlibSet blibs_to; // time-order
  for (const auto &b: blibs)
    blibs_to.insert(b);

  for (const auto &b: blibs_to)
    //process through machinery
    NextBlib(b);

  LOG_DEBUG("Finalize");
  Finalize();

  //prepare output
  BlibSetSequence bss;
  for (const auto &c: concluded_clusters_)
    bss.insert(BlibSet(c.hits.begin(), c.hits.end()));

  LOG_DEBUG("Leaving Process()");
  return bss;
};


template<class tBlib>
void
TDBScan_AlgoD<tBlib>::Finalize() {
  sync_time = Time_t::max();

  emerging_clusters_.clear();

  auto ac_iter = active_clusters_.begin();
  while (ac_iter != active_clusters_.end()) {
    if (params_.lateMergeOverlapRatio < 1.) {
      // ==1 means no late-merge applied
      LOG_DEBUG("Late merge mechanism");
      // probe if the qualified overlap with any remaining active cluster surpasses the required __lateMergeOverlapRatio__
      // if so, the cluster's blibs are reabsorbed by the other cluster, and the cluster deleted
      auto acother_iter = active_clusters_.begin();
      bool was_reabsorbed = false;
      while (acother_iter != active_clusters_.end()) {
        if (ac_iter == acother_iter) {
          // it's the cluster itself
          ++acother_iter;
          continue;
        }

        if (ac_iter->nOverlap(*acother_iter) / std::min(ac_iter->count(), acother_iter->count()) >= params_.
            lateMergeOverlapRatio) {
          LOG_TRACE("this cluster can be reabsorbed ...");
          was_reabsorbed = true;
          acother_iter->copyBlibs(*ac_iter);
        }
        ++acother_iter;
      }
      if (was_reabsorbed) {
        LOG_TRACE("... and was thus erased")
        ac_iter = active_clusters_.erase(ac_iter);
        continue;
      }
    }

    LOG_TRACE("... and was pushed to the concluded clusters");
    concluded_clusters_.push_back(*ac_iter);
    ac_iter = active_clusters_.erase(ac_iter);
  }

  assert(active_clusters_.empty());
};


//specialize for BlibSet, which is already time-ordered
template<class tBlib>
typename TDBScan_AlgoD<tBlib>::BlibSetSequence
TDBScan_AlgoD<tBlib>::Process(const std::set<tBlib> &blibs) {
  LOG_DEBUG("Entering Process()");
  emerging_clusters_.clear();
  active_clusters_.clear();
  concluded_clusters_.clear();

  //process through machinery
  for (const auto &b: blibs) {
    NextBlib(b);
  }

  LOG_DEBUG("Finalize");
  Finalize();

  //prepare output
  BlibSetSequence bss;
  for (const auto &c: concluded_clusters_) {
    bss.insert(c.getBlibs());
  }

  last_now_time_ = Time_t::max();
  sync_time = Time_t::max();
  LOG_DEBUG("Leaving Process()");
  return bss;
};


template<class tBlib>
bool TDBScan_AlgoD<tBlib>::CausallyConnected(const tBlib &b1, const tBlib &b2) const {
  return detail::CausallyConnected(*connector_, b1, b2);
};


template<class tBlib>
void TDBScan_AlgoD<tBlib>::NextBlib(const tBlib &b) {
  LOG_DEBUG("Entering NextBlib()");
  LOG_DEBUG(">>> NEXT BLIB : {}", b);
  LOG_TRACE("current:: emerging: {} ; active: {} ; concluded: {}",
      emerging_clusters_.size(), active_clusters_.size(), concluded_clusters_.size());
  const auto now = b.getTime();

  if (now < last_now_time_) {
    const std::string msg = "violation against time order in sequence of blibs!";
    LOG_ERROR("violation against time order in sequence of blibs!"); // msg.c_str());
    throw std::logic_error(msg);
  }
  /*
   * 10. go through all emerging clusters and see if blibs have fallen out of the emergence time window, kill them off;
   * 11. try to add the hit to remaining clusters; if it was added and cluster establishes (multiplicity met) put the clusters on a new_established list;
   * 12. put the hit on a newly created cluster by its own
   * 20. go through all active clusters and see if blibs have fallen out of the time window and multiplicity cannot be fulfilled; if there is nothing left mark as 'concluded'
   * 30. try to add the hit to existing emerging clusters; if it was added, put the emerging clusters that fulfill multiplicity on a 'new_established' list;
   * 40. try to add the hit to existing active clusters;
   * 50. traverse the newly established list and try to merge clusters with the active clusters
   */

  LOG_DEBUG("Eliminating emerging clusters, adding to emerging clusters");
  // 10. go through all emerging clusters and see if blibs have fallen out of the emergence time window, if so kill the cluster off
  std::list<CausalCluster<tBlib> > _newly_established_clusters;
  auto ec_iter = emerging_clusters_.begin();
  while (ec_iter != emerging_clusters_.end()) {
    const auto _n_active = ec_iter->nHitsWithinTimeWindow(now - params_.emergenceTimeWindow, now);
    if (_n_active < ec_iter->count()) {
      LOG_TRACE("Killing off one emerging cluster!");
      ec_iter = emerging_clusters_.erase(ec_iter);
      continue;
    }

    // 11. try to add the hit to remaining clusters; if it was added and cluster establishes (multiplicity met) put the clusters on a new_established list;
    if (IsConnected_Emergence(*ec_iter, b)) {
      LOG_TRACE("Adding Blib to emerging Cluster");
      ec_iter->insertBlib(b);

      //count the multiplicity
      unsigned int mult = ec_iter->count();
      if (! params_.multiplicityCountIdentical) {
        //special treatment if individual Ordinated should count only once
        std::set<Ordinate_t> indiv_ord;
        for (const auto& cb: ec_iter->blibs_)
          indiv_ord.insert(cb.getOrdinate());
        mult = indiv_ord.size();
      }

      if (mult == params_.multiplicity) {
        LOG_TRACE("Promote one emerging cluster!");
        _newly_established_clusters.push_back(*ec_iter);
        ec_iter = emerging_clusters_.erase(ec_iter);
        continue;
      }
    }

    ++ec_iter;
  }

  LOG_DEBUG("Create self-contained cluster");
  // 12. put the blib on a newly created emerging cluster by its own
  emerging_clusters_.insert(emerging_clusters_.end(), CausalCluster(b));


  LOG_DEBUG("Traversing active clusters");
  // 20. go through all __active clusters__ and see if blibs have fallen out of the time window and multiplicity cannot be fulfilled;
  // if there is nothing left, move to 'concluded'
  // 21. try to add blib to any __active cluster__ that has sufficient causal evidence
  auto ac_iter = active_clusters_.begin();
  while (ac_iter != active_clusters_.end()) {
    const auto _n_active = ac_iter->nHitsWithinTimeWindow(now - params_.emergenceTimeWindow, now);
    if (_n_active < params_.multiplicity) {
      LOG_TRACE("Active cluster concluded");

      if (params_.lateMergeOverlapRatio < 1.) {
        // ==1 means no late-merge applied
        LOG_DEBUG("Late merge mechanism");
        // probe if the qualified overlap with any remaining active cluster surpasses the required __lateMergeOverlapRatio__
        // if so, the cluster's blibs are reabsorbed by the other cluster, and the cluster deleted
        auto acother_iter = active_clusters_.begin();
        bool was_reabsorbed = false;
        while (acother_iter != active_clusters_.end()) {
          if (ac_iter == acother_iter) {
            // it's the cluster itself
            ++acother_iter;
            continue;
          }

          if (ac_iter->nOverlap(*acother_iter) / std::min(ac_iter->count(), acother_iter->count()) >= params_.
              lateMergeOverlapRatio) {
            LOG_TRACE("this cluster can be reabsorbed ...");
            was_reabsorbed = true;
            acother_iter->copyBlibs(*ac_iter);
          }
          ++acother_iter;
        }
        if (was_reabsorbed) {
          LOG_TRACE("... and was thus erased")
          ac_iter = active_clusters_.erase(ac_iter);
          continue;
        }
      }

      LOG_TRACE("... and was pushed to the concluded clusters");
      concluded_clusters_.push_back(*ac_iter);
      ac_iter = active_clusters_.erase(ac_iter);
      continue;
    }

    if (IsConnected_Established(*ac_iter, b)) {
      LOG_TRACE("Adding Blib to active cluster");
      ac_iter->insertBlib(b);
    }

    ++ac_iter;
  }


  if (!_newly_established_clusters.empty() && !active_clusters_.empty()) {
    LOG_DEBUG("Early merge: iterating _newly_established_clusters: {}", _newly_established_clusters.size());
    LOG_TRACE("current:: emerging: {} ; active: {} ; concluded: {}", emerging_clusters_.size(), active_clusters_.size(),
              concluded_clusters_.size());

    // 50. traverse the newly established list and try to merge clusters with the active clusters
    auto nec_citer = _newly_established_clusters.cbegin();
    while (nec_citer != _newly_established_clusters.cend()) {
      auto ac_iter = active_clusters_.rbegin();
      bool to_discard = false;
      while (ac_iter != active_clusters_.rend() && nec_citer != _newly_established_clusters.cend()) {
        // clusters which do not share the latest Blib are never to be considered
        if (ac_iter->getLatestBlib() != nec_citer->getLatestBlib()) {  // == b
          ++ac_iter;
          continue;
        }

        const auto overlap = nec_citer->nOverlap(*ac_iter);

        // cluster might me a merging root
        if (overlap >= params_.multiplicity * params_.earlyMergeMultiplicityRatio) {
          if (overlap != params_.multiplicity)
            ac_iter->copyBlibs(*nec_citer);
          to_discard = true;
        }
        ++ac_iter;
      }
      nec_citer = to_discard ? _newly_established_clusters.erase(nec_citer) : std::next(nec_citer, 1); //nec_citer++
    }
  }


  //transfer any remaining newly_established clusters
  if (!_newly_established_clusters.empty()) {
    LOG_DEBUG("Inserting {} genuine new active clusters", _newly_established_clusters.size());
    active_clusters_.insert(active_clusters_.end(), _newly_established_clusters.begin(),
                            _newly_established_clusters.end());
    _newly_established_clusters.clear();
  }

  LOG_TRACE("current:: emerging: {} ; active: {} ; concluded: {}", emerging_clusters_.size(), active_clusters_.size(),
            concluded_clusters_.size());
  last_now_time_ = now;
  LOG_DEBUG("Leaving NextHit()");
}


template<class tBlib>
bool TDBScan_AlgoD<tBlib>::IsConnected_Emergence(
  CausalCluster<tBlib> &c,
  const tBlib &b) {
  LOG_DEBUG("Entering TryInsertHit_Emergence()");
  //all blibs in the emerging Cluster must connect

  static bool _same_ord_treatment =
      params_.acceptAfterFirstTimeWindow != 0 &&
      params_.rejectAfterFirstTimeWindow != 0 &&
      params_.acceptAfterLastTimeWindow != 0 &&
      params_.rejectAfterLastTimeWindow != 0;

  std::set<tBlib> same_ord_blibs;

  for (const auto &cb: c.blibs_) {
    const auto timediff = cb.timeTo(b);
    if (timediff >= params_.emergenceTimeWindow) {
      LOG_TRACE("Timediff past the allowed emergenceTimeWindow({}): {}", double(params_.emergenceTimeWindow), double(timediff));
      return false;
    }

    if (_same_ord_treatment and cb.getOrdinate() == b.getOrdinate()) {
      //special treatment when coinciding on the same Ordinate
      same_ord_blibs.insert(cb);
      continue;
    }

    if (! CausallyConnected(cb, b)) {
      LOG_TRACE("Blibs not causally connected: {} {}", cb, b);
      return false;
    }
  }

  if (same_ord_blibs.count()) {
    //special treatment when coinciding on the same Ordinate
    const auto& first_cb =  *(same_ord_blibs.cbegin());
    const auto timediff_first = first_cb.timeTo(b);
    if (params_.rejectAfterFirstTimeWindow != 0 && timediff_first<=params_.rejectAfterFirstTimeWindow) {
      LOG_TRACE("Blib on same Ordinate rejected by last-reject criterion: {}, {}", first_cb, b);
      return false;
    }
    if (params_.acceptAfterFirstTimeWindow != 0 && timediff_first<=params_.acceptAfterFirstTimeWindow) {
      LOG_TRACE("Blibs on same Ordinate accepted by last-accept criterion: {}, {}", first_cb, b);
      return true;
    }

    const auto& last_cb =  *(same_ord_blibs.cend());
    const auto timediff_last = last_cb.timeTo(b);
    if (params_.rejectAfterLastTimeWindow != 0 && timediff_first<=params_.rejectAfterLastTimeWindow) {
      LOG_TRACE("Blib on same Ordinate rejected by last-reject criterion: {}, {}", last_cb, b);
      return false;
    }
    if (params_.acceptAfterLastTimeWindow != 0 && timediff_first<=params_.acceptAfterLastTimeWindow) {
      LOG_TRACE("Blibs on same Ordinate accepted by last-accept criterion: {}, {}", last_cb, b);
      return true;
    }

    //no quick decision; need to test all causal connections explicitly
    for (const auto &cb: c.blibs_) {
      const auto timediff = cb.timeTo(b);
      if (! CausallyConnected(cb, b)) {
        LOG_TRACE("Blibs not causally connected: {} {}", cb, b);
        return false;
      }
    }
  }

  LOG_DEBUG("Leaving TryInsertHit_Emergence()");
  return true;
}


template<class tBlib>
bool TDBScan_AlgoD<tBlib>::IsConnected_Established(
  CausalCluster<tBlib> &c,
  const tBlib &b) {
  LOG_DEBUG("Entering TryInsertHit_Established()");
  /* iterate over all blibs in the cluster starting with the latest time moving to the earliest;
   * > if the time distance between the iterated blib and the inspecting blib becomes greater than the permitted
   * __multiplicity time window__ the iteration is stopped with a negative result
   * > if the iterated blib and the inspecting blib causally connect, determined by the connector, __found evidence__ counter
   * is raised by one.
   * >> if the found evidence surpasses the required __multiplicity__ the blib is considered to evidently connected with
   * the clustered and is added to it
   */

  auto _result = false;

  if (params_.acceptAfterFirstTimeWindow or params_.rejectAfterFirstTimeWindow) {
    // search the first hit, by iterating from the front
    auto cb_iter = c.blibs_.cbegin();
    while (cb_iter != c.blibs_.cend()) {
      if (c.getOrdinate() == cb_iter->getOrdinate()) {
        const auto t_diff = cb_iter->timeTo(b);
        if (params_.acceptAfterFirstTimeWindow and t_diff<= params_.acceptAfterFirstTimeWindow)
          return true;
        if (params_.rejectAfterFirstTimeWindow and t_diff<= params_.rejectAfterFirstTimeWindow)
          return false;
      }
    }
  }
  if (params_.acceptAfterLastTimeWindow or params_.rejectAfterLastTimeWindow) {
    // search the last hit, by iterating from the back
    auto cb_riter = c.blibs_.crbegin();
    while (cb_riter != c.blibs_.crend()) {
      if (c.getOrdinate() == cb_riter->getOrdinate()) {
        const auto t_diff = cb_riter->timeTo(b);
        if (params_.acceptAfterLastTimeWindow and t_diff<= params_.acceptAfterLastTimeWindow)
          return true;
        if (params_.rejectAfterLastTimeWindow and t_diff<= params_.rejectAfterLastTimeWindow)
          return false;
      }
    }
  }

  if (params_.multiplicityCountIdentical) {
    // all connected Blibs count as one for the multiplicity
    // do the iteration from back and search for evidence
    unsigned int found_evidence = 0;
    auto cb_riter = c.blibs_.crbegin();
    while (cb_riter != c.blibs_.crend()) {
      if (cb_riter->timeTo(b) >= params_.multiplicityTimeWindow) {
        /// the timeframe to reach the multiplicity has passed
        break;
      }
      found_evidence += CausallyConnected(*cb_riter, b);
      if (found_evidence >= params_.multiplicity) {
        _result = true;
        break;
      }
      ++cb_riter;
    }
  }
  else { // params_.multiplicityCountIdentical==false
    //only each different Ordinate counts for the multiplicity
    std::set<Ordinate_t> _found_evidence_ord;
    auto cb_riter = c.blibs_.crbegin();
    while (cb_riter != c.blibs_.crend()) {
      if (cb_riter->timeTo(b) >= params_.multiplicityTimeWindow) {
        /// the timeframe to reach the multiplicity has passed
        break;
      }
      if (CausallyConnected(*cb_riter, b))
        _found_evidence_ord.insert(cb_riter->getOrdinate());
      if (_found_evidence_ord.size() >= params_.multiplicity) {
        _result = true;
        break;
      }
      ++cb_riter;
    }
  }

  if (_result) {
    LOG_DEBUG("Sufficient Multiplicity in causal overlap");
    _result = true;
  }

  LOG_DEBUG("Leaving TryInsertHit_Established()");
  return _result;
};
} //namespace tdbscan
