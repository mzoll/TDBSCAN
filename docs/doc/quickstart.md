<a id="top"></a>

# Quickstart

<!-- toc -->
## Contents
  * [First Steps](#steps)
  * [Relating your data points](#relating-data)
  * [Create Connector Object](#connector-obj)
  * [Create Algorithm Object](#algorithm-obj)
  * [Execution](#execution)
<!-- endToc -->

## First Steps
<a id="steps"></a>
Having tied TDBSCAN in with your own project via Cmake or any other tooling, using the algorithm should be simple and is performed in 3 easy steps:

   1. Express your data point as Blib objects. This can be done by either creating native Blib objects, creating Blib objects referencing to your data or by extending your data class to Blib-objects.
   2. Define your connector.
   3. Configure and create the algorithm object.
   4. Process your data points through the algorithm and receive the clusters.

NOTE: The code below is just exemplary, indicative and in no way not complete. For an complete example please have a look at the dedicated examples in the respective folder.

## 1. Relating your data points
<a id="relating-data"></a>

### your data point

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

### make a choice for Time and Ordinate types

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

### 1a and 1b: Extending the Base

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


## 2. The Connector object
<a id="connector-obj"></a>
Define the _Connector_ object:

    //define a connector; Domain knowledge goes in here
    struct DistanceLimiter : public ConnectorSingle<MyBlib> {
        MyBlib::Ordinate_t::Distance_t maxDist_;
        //simple constructor
        DistanceLimiter(const MyBlib::Ordinate_t::Distance_t maxDistance)
        //the evaluation
        bool eval(const MyBlib &lhs, const MyBlib &rhs) const {
            return std::fabs(lhs.distanceTo(rhs)) <= maxDist_;
        };
        // TODO: implement rest of interface
    } 

and create the instance:
    
    DistanceLimiter limcon(5);


## 3. Create Algorithm Object
<a id="algorithm-obj"></a>
Create the algorithm parameter object and configure it:

    //define algorthm parameters
    TDBScan_Algo<MyBlib>::TDBScan_ParameterSet params;
    params.multiplicity = 4;
    params.multiplicityTimeWindow = 6.;
    params.emergenceTimeWindow = 2.;
    params.earlyMergeMultiplicityRatio = 1.;
    params.lateMergeOverlapRatio = 1.;

Create the algorithm object

    auto my_algo = TDBScan_Algo<MyBlib>(params, limcon);


## 4. Execution
<a id="execution"></a>
Now the algorithm can be executed on your data

    // create 100 DataPoints and stored in a vector 
    std::vector<MyBlib> input
    for (int i=0, i<1000, i++) 
        {input.push_back(MyBlib(i, random_int(-42,42)));};

    //execution here, ca 10us per datapoint
    auto output = my_algo.Process(input);

    //unpack the result
    for (const auto& cluster: output) {
        std::cout << "Cluster of size: " << cluster.size() << endl;
    }

---

[Back to User Guide](/docs/doc/index.md#top)