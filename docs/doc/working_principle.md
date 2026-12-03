
# Working principle

## Abstract Description
This is a very top level description about the algorithm:

At its core the TDBSCAN Algorithm works as a time progressive sorting machine, attributing blibs to one or more already identified 
Clusters of blibs:

By feeding the **next blib** ($b_i(t_{i},)$) in time (time-order!) into the machine, these clusters ($K$) will form, evolve, but
also eventually die; which is when no more blibs can be added to them. Thus at all times, there is a varying number of Clusters, 
which differ in shape and size, what we can refer to as morphology. At a minimum there is always one cluster present, which is the trivial Cluster,
formed by the previous blib ($b_{i-1}(t_{i-1}); t_{i-1} <= t_{i}$) by itself alone.

This current blib $b_{\text{c}}(t_\text{c},o)$, defining by its time coordinate the 'now' for the algorithm ($t_{\text{now}} = b_{\text{c}}(t_\text{c})$),
is upon it's processing evaluated by a user-defined but fixed
comparison prescription, the so-called **Connector** ($C(b_{n}, b_{c}); b_{n} \in K$), if it causally relates to the other blib within the cluster. 
If this is to be found true this forms **evidence** that the blib is causally connected with the cluster. The algorithm requires that there is enough 
evidence collected before a blib is to be considered causally connected to the cluster as a whole. Currently, this is implemented
as a multiplicity requirement, so that at least $m_{\text{evid}}$
causal connections with blibs already in the cluster must be found. Only those blibs, which lie reasonably close in the past, 
described by a permitted time-window $t_{\text{evid}}$, are considered for this criterion.  
If the evidence reaches the required limit the blib is effectively added to the cluster.

As clusters in their early development (seeding), the so-called **emerging** clusters, with less blibs then $m_{\text{evid}}-1$ cannot fulfil this criterion,
a different but somewhat stronger criterion is applied requiring that all blibs are causally connected to the new blib. 
As more blibs are added, a previously emerging cluster eventually becomes an **active** cluster once its multiplicity 
reaches the nominally required $m_{\text{evid}}$ blibs.

The time-window requirement results in that only the most recent blibs participate in the evaluation if a new blib should be added. 
In an abstract view this means that all blibs which are within this time-window form, the so-called **active volume** in the complex space formed
by varying variable time and ordinate. The morphology of this active volume exerted by its constituents and how the next blib relates to it, 
forms the driving principle for the further growth of any cluster.
Once having added a blib to a cluster it itself will be part of that active volume and influence its morphology when checking the next upcoming future blib.

With progression of time the addition of blibs to a cluster, its growth, can eventually stagnate. With more and more blibs falling out of the active volume as 
time moves forward, because they are then too far removed in time ($ b_{\text{past}}(t); b \in K < t_\text{now} - t_{\text{evid}}$), the active volume shrinks until
a point where less than $m_{\text{evid}}$ of the cluster's constituents are actively participating, and the evidence requirement for adding further blibs can no longer be fulfilled.
The cluster is then effectively concluded.
Some **emerging** clusters might not even make it out of infancy before die off. Only clusters which once where **active** will be presented as factual clusters. 

In extension that means that blibs, which never were added to any cluster making it to this adult stage, are regarded as 
not belonging to any factual cluster, and so are considered as noise.

In processing the algorithm keeps track of the blibs and clusters percolating through it, promoting clusters on the fly 
and pushing factual clusters to the output as soon as they deterministically concluded.
The output then is a list of sets of time-ordered blibs, each one being one factual cluster.

## Deep dive

On the Implementation level the algorithm works like this:

The algorithm object holds a registry for each: emerging clusters, active clusters and concluded clusters.

0. The next fed Blib is inspected, its time stamp becomes the new 'now' time. Time-order of the fed Blibs is ensured.
1. Each preexisting **emerging cluster** is checked if all blibs contained within are still within the eligible evidence time window. 
   If not, the cluster is eliminated.
2. Each preexisting **emerging cluster** is checked if __all__ blibs can be causally connected via the Connector to the current Blib.
   If so the blib is added to that cluster. If the multiplicity of blibs within the cluster reaches the required multiplicity $m$, it is transferred to a 
   temporary __newly established cluster__ list.
3. The blib is by itself put into a __new__ cluster on the **emerging cluster** registry.
4. Each preexisting **active cluster** is checked if at least $m$ blibs remain within the eligible evidence time window. 
   If not the cluster is transferred to the registry for **concluded clusters**.
5. Each remaining **active cluster is checked if __evidence__ greater than the required multiplicity is found.
   If so the blib is added to the cluster.
6. Each cluster on the temporary __newly established cluster__ list is validated against all active clusters if their overlap in number of blibs is at
   least the multiplicity $m$ times a user adjustable ratio. This called the early merge mechanism. 
   If enough overlap is found, the __newly established cluster__ is absorbed into the preexisting active cluster.
7. Repeat from step 0. as long as there are more blibs; If no more blibs are expected, the algorithm is promoted to **finalize**:
   * All remaining **emerging clusters** are eliminated.
   * All remaining **active clusters** are transferred to the registry for **concluded clusters**.
   * The registry of  concluded cluster is return as the output. 

### Implementation details

The code has been written, so that there is no fixed definition of a Blib, so that the user can customize it to his digression.
Any Object can act as a Blib as long as it can provide the following traits:
* It needs a Time defined, that is retrievable: ``::getTime()``
* In comparison to another Blib, their difference in time needs to be defined: ``::timeTo(other)``
* It needs an Ordinate defined, that is retrievable: ``getOrdinate()``
* In comparison to another Blib, their distance given by their ordinates needs to be defined: ``::distanceTo(other)``
* Objects need to be id-comparable ``::operator==(other)``, as well as ordered ``::operator<(other)``  

Objects for Time and Ordinate themselves also need to be well-defined in the mathematical sense, for example are well-structured, ordered and so on.
There are abstract base classes provided which can be extended to the exact use-case at hand. However, most standard variable types (``int``, ``double``, ...),
already serve well as prototypes to construct these properties for simple cases of Time and Ordinate classes.
Blibs are provided through an abstract Proto-class as well.

To Provide some head-start the most common and generalized use-case classes are already defined and implemented for convenience:
* ``ScalarTime``: scalar (floating-point) time-like object with double precision, time differences also represented by a double.
* ``Position1d``: scalar (floating-point) ordinate-like object with double precision, differences also represented by a double.
* ``Position3d``: 3-tuple of x,y,z with double precision, the difference being the scalar-(dot)-product; in earnest the 3 vector known from school mathematics.

Also, they combine in to the Blib classes
* ``ScalarBlib``: ``ScalarTime`` and ``Postion1d`` form a very simple formulation of a Blib
* ``Blib3d``: ``ScalarTime`` and ``Position3d`` form a very relatable real-world formulation of a Blib; this forms what 
  is oftimes called the 4-component space-time vector in physics.

If one does not want to implement custom Time or Ordinate objects the latter classes can also simply be extended by inheritance to arrive at a 
deeper (having further properties) but still algorithmic functional Blib object. 

## The Connector

The kernel of the algorithm is the evaluation of pairs of blibs if they (causally) connect. This is done by the `Connector`-class which
directly plugs into the algorithm. The better the employed connector is able to model the generation process of Signal blibs, the better the
algorithm is to cluster signal blibs together and discriminate noise blibs from entering.

As described in the driving principle of the algorithm the inclusion of further blibs into a preexisting cluster requires
the connector to allow the positive evaluation of at least $m$ blibs already included in the cluster with a future next blib 
that is also to be included. We have also seen that only blibs in the time-windows $t_{\text{evid}}$ before this furture blib
are eligible for such evaluation. We will however see, that these two restrictions of $m$ and $t_{\text{evid}}$ which are enforced on 
the algorithmic level can as well as be enforced by the Connector itself.  

So the problem of constructing the optimal Connector can rather be formulated as:
'Starting from a future blib ($b^{\dagger}$) which is generated from a signal source, looking into the past, what would have been the morphology 
of previous blibs ($b$) that stem from the same signal source'.
Thus, the problem is inverted in time or in its cause and consequence.

### Inversion time to construct Connector

As a guiding principle it is always good to put some guard rails to the problem first and analyze in the vicinity of what is known, rather than to
venture too far with the need to extrapolate.
We will thus just do that by limiting the Connector in space and time separately to limit the space and time search volume for these past blibs. The
easiest constructed restrictions are to limit the distances in each:
     $$ t|b^{\dagger} - t|b = T \leq T_{\text{max}} $$ and $$ abs(\vec{o}|b^{\dagger} - \vec{o}|b) = D \leq D_{\text{max}} $$ 
This simplest of all Connectors can already suffice for many problems where signal clusters are plentiful in blibs and dense.

Going step further, entwining all space and time is what will get us all the way. Most signal sources are not standstill, but have a time evolution 
of the morphology of blibs generated by them, which is either due to some sort of propagation of the signal source itself or some proxi-mediator.
The simplest formulation of a propagation is a linear term a linear term in time and thus
   $$ \text{abs}( D(\vec{o}, \vec{o}^{\dagger}) - I * T(t, t^{\dagger}) ) \leq K $$, where $I$ is some inertia and $K$ is some absolute limit  

Holding different sets for $I$ and $K$ for different modes of propagation is key. Combining this modeling of propagation to a limited vicinity, 
thus combine it with the limitations of the first paragraph is very good idea because in almost all real-life the further a propagation lasts, 
the more uncertain one becomes. If a post-ex modeling of the signal source requires it, even more complex terms can be introduced. 

While the above are just a simple motivation the underlying physical and mathematical properties of the Signal generation process can be very complex.
However, the first step will always be to decompose the different modes of propagation and then tighten parameters until the performance is satisfactory.

### Relation to real-life scenarios

To give a practical example, the progenitor algorithm IceHive was conceived to identify those Hits which where caused by a neutrino
particle undergoing interaction in or in the vicinity of the detector. In the case of the interaction type for neutrinos converting into a super-luminous
muon, the muon would traverse the detector volume at approximately light-speed. At its trajectorial tip the muon sends out light particles, photons, 
at a specific angle. Together with photons which where emitted at previous points in time, this forms a light front in the shape of a hollow 
arrow head moving through the detector volume, the so-called _Cherenkov cone_.

Emitted photons are additionally subject to scattering and diffusion processes in the detection volume ice. This leads to deflection and absorption, 
which modifies the otherwise sharply defined morphology of the Cherenkov-cone in the physical medium and effectively limits its reach.   

The photons, however, would only be detected, if they would hit one of the Photomultiplier tubes in the deployed instrumentation, which then could happen
either by them riding on the forefront of the Cherenkov cone (_direct hit_), or them undergoing one or multiple scattering processes delaying them until they eventually would be deflected
and hitting one of the instruments (_delayed hit_). Factually, as the instrumentation was downwards facing, photons emitted with a downward trajectory had to be 
deflected first in order for any chance of detection.

Now, when composing a Connector for this problem one first has to disentangle particle propagation from photon propagation and diffusion.
Particle propagation, which happens at light-speed, would govern the causal connection of those _direct hits_ close to the tip of the arrow head and little unknowns. Thus, a connector
would have $I$ set to light-speed $c$ and $K$ very restrictive. Photon propagation, happening at a different characteristic speed $c_n$, which is the light-speed in medium ($R_{\text{ice}} \approx 1.3)
can because of the uncertainty of stochastic scattering processed not be so restrictive. Also as absorption effectively causes the process to have limited reach. A natural choice in a connector would thus be:
$I$ set to $c_n = c/ $R_{\text{ice}}$, $K$ set fairly loose, and  $D_{\text{max}}$ set to something indicating the reach of photons, aka one absorption length in ice.  

### Domains and Modifiers

While construction of Connectors from modeling principles or physical laws is a good starting point for the general behavior of things, it was found that real-life applications
come with their own challenges. For example there might be different domains present in the underlying fabric that governs the generation process of the blibs in the first place.
These domains will be seen in the blibs and post-ex knowledge through the fact that blibs on some ordinates are more or less likely to connect with other blibs. This means that one 
set of Connector parameters might not be suitable for all domains. 

...
