//
// Created by mzoll on 07/08/2026.
//

#ifndef TDBSCAN_BASE_DEFS_H
#define TDBSCAN_BASE_DEFS_H

namespace tdbscan {

/** Prototype for a time-like object
    * On first principles time is a continuous monotonic increasing variable,
    * that adheres a strict order principle
    */
class Time_t {
public:
  /// this needs to be defined by the Final Class!
  typedef void *Timediff_t;

public:
  bool operator<(const Time_t &rhs) const;

  bool operator==(const Time_t &rhs) const;

  Timediff_t operator-(const Time_t &rhs) const;

  static void *min(); //needs to be implemented by subclass

  static void *max(); //needs to be implemented by subclass
};


/** forward declare a Ordinate Interface
 *
 * An Ordinate type needs to declare:
 *   * a type to measure distance in the comparison between to Ordinates
 *   * an identity comparison
 *   * a lesser-operator (<), so that objects can be ordered
 *   * a 'distance' function, usually denoted by the (-)-operator
 *   * a 'magnitude' function, which typically is the absolute distance to the origin
 */
class Ordinate_t {
public:
  /// this needs to be defined by the Final Class!
  typedef void *Distance_t;

public:
  [[nodiscard]]
  bool operator<(const Ordinate_t &rhs) const;

  [[nodiscard]]
  bool operator==(const Ordinate_t &rhs) const;

  [[nodiscard]]
  Distance_t magnitude() const;

  [[nodiscard]]
  Distance_t distance(const Ordinate_t &other) const;
};

/// a Mixin that can be used to indicate the discrete nature of the ordinate (which could allow optimizations)
struct Ordinate_mixin {
  Ordinate_mixin(bool is_discrete) : is_discrete_(is_discrete) {};
  bool is_discrete_;
};

/**
 * Mixin for continuous Ordinates
 * An Ordinate is continuous if *any* of its components are continuous.
 */
struct ContOrdinate : Ordinate_mixin {
  ContOrdinate() : Ordinate_mixin(false) {};
};

/**
 * Mixin for discrete Ordinates
 * An Ordinate is discrete if *all* of its components are discrete.
 */
struct DiscreteOrdinate : Ordinate_mixin {
  DiscreteOrdinate() : Ordinate_mixin(true) {};
};
} // namespace tdbscan

#endif //TDBSCAN_BASE_DEFS_H
