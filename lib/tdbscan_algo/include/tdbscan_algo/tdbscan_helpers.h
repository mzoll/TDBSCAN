//
// Created by netsu on 06/12/2026.
//

#ifndef TDBSCAN_TDBSCAN_HELPER_H
#define TDBSCAN_TDBSCAN_HELPER_H

#include "tdbscan_algo/connector.h"

namespace tdbscan {
namespace detail {
template<class tBlib>
bool CausallyConnected(
  const Connector<tBlib> &connector,
  const tBlib &h1,
  const tBlib &h2) {
  if (h1.getTime() > h2.getTime())
    return CausallyConnected(connector, h2, h1); //recursive call to enforce time-order at this point
  return connector.eval(h1, h2);
}
} // namespace tdbscan::detail
} // namespace tdbscan


#endif //TDBSCAN_TDBSCAN_HELPER_H
