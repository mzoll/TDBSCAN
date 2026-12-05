<a id="top"></a>

# Introduction

<!-- toc -->
## Contents

  * [T-DBSCAN algorithm](#intro)
  * [Applications](#The T-DBSCAN algorithm)
<!-- endToc -->

## The T-DBSCAN algorithm
<a id="intro"></a>
TDBScan is a portable algorithm that allows the identification of clusters of causally connected blibs, commonly referred 
to as Signal, in a sea of other quasi-randomly occurring blibs, commonly referred to as noise, which do not share a common
generation process, aka do not stem from the same source.

The algorithm works on a time-series of blibs, where a _Blib_ is one occurrence, event or point of information in time.
In this context, a _Blib_ simply consists of a time-index and an Ordinate. The ordinate part may be any sort of data or 
set of variables; in a simple case it might be just be represented by a single continuous variable. 
We will later see that for example the Ordinate can be in the shape of a 3d-vector in space, thus relating the scenario
to applications in the real world. It might, however, also be something more complex with a variety of variables:
continuous, discrete or even categorical. The better one understands the relations and mechanisms governing these variables and also their evolvement in time, 
the better one will be able to the set appropriate parameters for the algorithm. In last consequence the better one is able to describe and model 
the mechanism driving the creation of said blibs as being caused by the _Signal_ source, one can really make the algorithm excel.

The algorithm can be applied with a fixed set of blibs fed to it, or can be run in a continuous mode feeding it new blibs bite for bite 
as they become available in real-time.

The algorithm shares many ideas and traits with its name-giving brother algorithm **DBScan**. However, by the exploitation 
of the monotonic continuous variable time, it is able to run very effectively through vast data-sets and keep memory footprint and cpu utilization at a minimum. 


## Applications of T-DBSCAN
<a id="applications"></a>
As a theoretical problem setting, and very similar to its namesake, the algorithm can be applied in order to cluster blibs in fixed
size datasets, which are either artificially constructed or already are an abstraction themselves: a vector of blibs is fed to the algorithm and a set of clusters is returned.

But the algorithm has also very real applications in real-life problems: 
One of the most prominent are segmented scientific instruments, **detectors**, which continuously monitor
for occurrences of deeper scientific interest. If such an incident should occur they record the morphology of such an event and 
from there derive properties that allow inference of a physical cause.

Such detectors most often consist of many isolated subdetectors instrumenting a single probe volume, having a limit set of states and readouts:
either simple on/off, thus detection/non-detection, or they have a quantitative dimension to the detection (signal-level, voltage, number of photons/elektrons, ...).
However, in real-world applications the subdetectors always suffer from sources of nuisance disturbance, so-called _Noise_,
causing a **triggering** of the detection-readout where no signal source had been present in the probe volume.
In some scientific experiments noise can be the dominant part of subdetector-triggers. The first step is always to 
discriminate noise at the level of the subdetector itself. But the possibilities for this are limited, as most often
the detector triggers caused by (irreducible) noise and those caused by actual signal are inherently the same. 
Thus, effective ways to further suppress noise, and identify those incidents in time, where an actual signal source was
present in the whole of the detector assembly, and rejecting all other noise triggers, is the next step in the process.

TDBScan can do just that. By bottom-up modeling the properties of the physical signal source, its 
morphology and time-development, as well as taking into account the detector assembly's physical setup,
detection efficiency and response, noise triggers can be very effectively separated from those actually caused by signal sources.

In application of the algorithm it is not important to exactly physically model the complete causal chain by means of
translation and propagation in time. It suffices to provide just an idea of how subdetector triggers that are close in time relate to each other.

## IceCube
This algorithm was developed with one such detector in mind, the neutrino observatory IceCube, which is build at the South Pole buried in glacial ice.
It consists of many thousands of photon detectors (Photomultiplier-tubes) frozen in ice in a regular pattern, instrumenting a cubic kilometre of probe volume (IC86).

Neutrinos traversing the detector can undergo interaction and cause ultra-short flashes of UV-light (typical duration of micro seconds) of specific morphology.
In the occurrence of such event, light-sensitive detection units, so-called photomultiplier tubes, in the vicinity of such event can be irradiated, trigger, and send their readout to the data collection on the ice's surface.
The simplest abstraction of such read-out is a **Hit**, which consist merely of a time-stamp and the location of the detection unit. 
The pattern in which hits are developing in time within the probe volume allow the interference of interaction type the neutrino underwent and its energy and direction.
However, the technology of the photomultiplier tubes is suffering from thermal emission of electrons along the same detection chain,
leading to said nuisance triggers und subsequently generated Hits, which is the primary source of noise in the detector. Among other processes in the detector, 
which do not relate to events caused by neutrinos, the level of such thermal noise hits those caused by particle interactions by a factor 1000.

* (MORE!)
* The algorithm was applied ...
* Successfully run on raw detector readout from the IceCube Detector in 86-string configuration.
* Raw-detector triggers frequency ~Ghz (SUM of all DOMs)
* Running at near-realtime at filter level on single CPU (2015)
* Link Licensiate thesis: [Improved methods for solar Dark Matter searches with the IceCube neutrino telescope](http://www.diva-portal.org/smash/record.jsf?pid=diva2%3A891768) 
* Link PhD thesis: [A search for solar dark matter with the IceCube neutrino detector: Advances in data treatment and analysis technique](http://www.diva-portal.org/smash/record.jsf?pid=diva2%3A892438)
* The algorithm  used to derive result for the following paper: [Search for annihilating dark matter in the Sun with 3 years of IceCube data](https://arxiv.org/abs/1612.05949)
* Check out these videos about the algorithms performance on real-world data:
  * [Raw detector readout - no treatment](https://youtu.be/Kxfi-zDacxI)
  * [Raw detector readout, visually emph. clusters](https://youtu.be/8dxrlA95h_4)
  * [Clusters isolated, reconstruction applied](https://youtu.be/HGEuLnkxe3s)
    (NOTE: the particle-trajectory reconstruction 'line-objects' is not part of the here discussed algorithm)

## Performance now

The original algorithm employed with the IceCube project has emerged around 2011, but was then further developed and refined 
until 2015 into the project _IceHive_ for the specific application with IceCube data structures. 

Revisiting past work in August and September 2026, the algorithmic portion of the _IceHive_ project was broken out, and rethought and finally code 
completely rewritten into what this project comprises. This allowed to make the algorithm more transparent in its working 
principle in code and generalize the framework for application in general data analysis of time-series.

In its current form, written in C++(17) the algorithm is: 

* Lightweight: No heavy dependencies to foreign libraries
* Fast (quantify this!)
* Efficient (minimal copying objects in memory, small memory footprint)
* Flexible (algorithm allows customization at parameter and functional level)
* Extensible (classes are all transparent)

---

[Back to User Guide](/docs/doc/index.md#top)