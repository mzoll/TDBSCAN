//
// Created by netsu on 27/09/2026.
//

#ifndef TDBSCAN__EXD1D__BLIB_H
#define TDBSCAN__EXD1D__BLIB_H

#include "tdbscan_algo/common_blibs.h"

namespace exd1d {
using namespace tdbscan;
/**
 * A twist to the DiscreteBlib class that allows to keep track of its source, either Noise or Signal
 */
class DBlibWithTrace final : public DiscreteBlib {
public:
  /// denotes the origin of the Blib; either Noise or Signal
  enum Origin {
    UNKNOWN = 0,
    NOISE = 20,
    SIGNAL = 100,
  } origin_{UNKNOWN};

  ///convenience to convert `Origin` into a string for human reading
  inline
  static std::string origin_tostr(const Origin o) {
    switch (o) {
      case UNKNOWN: return "UNKNOWN";
      case NOISE: return "NOISE";
      case SIGNAL: return "SIGNAL";
      default: throw std::invalid_argument("Value_error");
    }
  }

  ///mark this Blib as to stem either from a Noise or Signal source
  DBlibWithTrace &mark(const Origin o) {
    origin_ = o;
    return *this;
  };

  /**
   * Fully qualified constructor
   * @param ord the Ordinate
   * @param t time of the blib
   * @param o the origin of the Blib, aka SIGNAL, or NOISE
   */
  DBlibWithTrace(
    const DBlibWithTrace::Ordinate_t &ord,
    const DBlibWithTrace::Time_t &t,
    const Origin o) : DiscreteBlib(ord, t), origin_(o) {};

  inline
  bool operator==(const DBlibWithTrace &rhs) const {
    return this->origin_ == rhs.origin_ && static_cast<DiscreteBlib>(*this) == static_cast<DiscreteBlib>(rhs);
  };

public:
  friend
  std::ostream &operator<<(std::ostream &outs, const DBlibWithTrace &st);
};


/// custom ostream output; nicely formats the class as a string
inline
std::ostream &operator<<(std::ostream &os, const DBlibWithTrace &dblib_trace) {
  return os <<
         DBlibWithTrace::origin_tostr(dblib_trace.origin_) << "::" <<
         static_cast<DiscreteBlib>(dblib_trace);
};
} // namespace exd1d

/// custom formatter for DBlibWithTrace. Used in conjunction with `std::format` or `fmt::format`
template<>
struct std::formatter<exd1d::DBlibWithTrace> {
  constexpr auto parse(std::format_parse_context &ctx) { return ctx.begin(); }

  auto format(const exd1d::DBlibWithTrace &sb, std::format_context &ctx) const {
    return std::format_to(ctx.out(), "[ord:{}, time:{}]::{}",
                          static_cast<double>(sb.getOrdinate()),
                          static_cast<double>(sb.getTime()),
                          exd1d::DBlibWithTrace::origin_tostr(sb.origin_));
  };
};

#endif //TDBSCAN__EXD1D__BLIB_H
