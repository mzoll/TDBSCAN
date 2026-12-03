TDBSCAN: Temporal Density-Based Spatial Clustering for Applications with Noise
===
![image](./docs/resources/tdbscan_logo_white_1280x640.svg)

TDBScan is a portable algorithm that allows the identification of clusters of causally connected blibs in a sea of other quasi-randomly occurring blibs, commonly referred to as noise.
It is fast an 

## Quickstart

Having tied in TDBSCAN with your own project via Cmake or any other tooling of your preferences, using the algorithm should be simple and is performed in 3 easy steps:

1. Express your data point as Blib objects. This can be done by either creating native Blib objects, creating Blib objects referencing to your data or by extending your data class to Blib-objects.
2. Configure and create the algorithm object.
3. Process your data points through the algorithm and receive the clusters:

NOTE: The code below is just exemplary and in no way not complete. For complete examples please have a look at the dedicated examples in the respective folder. 

### 1. Relating your data points

For illustration consider a simple data object

    // your private dataclass
    struct MyDataclass {
        double timelike_;
        double ordlike_;
        Dataclass(double timelike, double ordlike): timelike_(timelike), ordlike_(ordlike) {};
    }

and provided norms on it
   
    double my_timediff(DataClass lhs, DataClass lhs) { return rhs.timelike_ - lhs.timelike_;};
    double my_norm(DataClass lhs, DataClass lhs) { return rhs.ordlike_ - lhs.ordlike_;};

#### make a choice for Time and Ordinate types

Either create your own data types for Time and Ordinate

    #include "tdbscan_algo/absblib.h"

    struct MyTime : Time_t {
        using Timediff_t = double;
        //implement these
        ...
    }

    struct MyOrdinate : Ordinate_t {
        using Distance_t = double;
        //implement these
        ...
    }

or chose to use provided standard types: `ScalarTime_t` and `Ordinate1d_t`.

#### 1a and 1b: Extending the Base

Either extend the base of your class to satisfy the interface for Blib: 

    struct MyBlib<MyTime, MyOrd> : tdbscan::AbsBlib, MyDataclass {
        MyBlib((double timelike, double ordlike): MyDataclass((timelike, ordlike) {};

        // TODO: implement interface; here just indicative
        Ordinate_t getOrdinate() const {this->ordlike_;};
        Time_t getTime() const {this->timelike_;};
        Ordinate_t::Distance_t distanceTo(const AbsBlib &other) const {return my_norm(...);};
        Time_t::TimeDiff_t timeDiff(const AbsBlib &other) const {return my_timediff(...);};
        bool operator<(const AbsBlib &other) const {return this->timelike_ < other.timelike_};
        bool operator==(const AbsBlib &other) const {return this->timelike_ == other.timelike_};
    }

### 1c. Make Blib reference the Data-object

or make the blib just reference the Data object and plump and ducttape the interface, thereby the Blib object remains lightweight
(This approach might be better suited for most cases.)

    struct MyBlib<ScalarTime_t, Ordinate_1d> : tdbscan::AbsBlib {
        const MyDataclass* const MyDataclass dc_;
        
        MyBlib(const MyDataclass* const dc) : dc_(dc) {};

        // TODO: implement interface; here just indicative
        Ordinate_t getOrdinate() const {dc_->ordlike_;};
        Time_t getTime() const {dc_->timelike_;};
        Ordinate_t::Distance_t distanceTo(const AbsBlib &other) const {return my_norm(...);};
        Time_t::TimeDiff_t timeDiff(const AbsBlib &other) const {return my_timediff(dc_->timelike_, other.dc_->timelike_);};
        bool operator<(const AbsBlib &other) const {return dc_->timelike_ < other.dc_->timelike_};
        bool operator==(const AbsBlib &other) const {return dc_->timelike_ == other.dc_->timelike_};
    }


### 2. Create Algorithm Object

Create the algorithm object:

    //define a connector; Domain knowledge goes in here
    class DistanceLimiter : public ConnectorSingle<MyBlib> {
        // TODO: implement interface
    }

    //define algorthm parameters
    TDBScan_Algo<MyBlib>::TDBScan_ParameterSet params;
    params.multiplicity = 4;
    params.multiplicityTimeWindow = 6.; //internally converted into MyBlib<..., tTime>::tTime::Time_t
    params.emergenceTimeWindow = 2.; //internally converted into MyBlib<..., tTime>::tTime::Time_t
    params.earlyMergeMultiplicityRatio = 1.; //ZeroOne: it is a ratio
    params.lateMergeOverlapRatio = 1.; //ZeroOne: it is a ratio

    auto my_algo = TDBScan_Algo<MyBlib>(params, limcon);


### 3. Execution

    // create 100 DataPoints and store in a vector 
    std::vector<MyBlib> input
    for (int i=0, i<1000, i++) {input.push_back(MyBlib(i, random_int(-42,42)));};

    //execution here, ca 10us per datapoint
    auto result = my_algo.Process(input);

# Author

This Project is authored by [M. Zoll](mailto:marcel.zoll.physics@gmail.com).

Please do not hesitate to reach out in case of questions or criticism. 


# Legal

This project and code is provided under the GNU GENERAL PUBLIC LICENSE Version 3.

For further information please read the [LICENSE](/LICENSE)