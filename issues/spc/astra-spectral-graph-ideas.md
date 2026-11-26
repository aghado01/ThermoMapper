# so this paper is kind of interesting D:\aghado01\bibliotecha\compendia\clustering\houdayer_2001\houdayer_2001_cluster_mc_2d_spin_glasses.md . I want to understand it better in relation to SPC. Obviously its different, but i wonder if there's a 2D variant of SPC that could be developed inspired by this

Yes. I see two ideas worth developing. One is a **2D SPC readout that tells you where a cluster boundary is well determined and where it can move**. The other is an **exact Potts version of Houdayer’s Monte Carlo move**. I’d pursue the readout first, because ThermoMapper already retains the information needed to try it.

## What Houdayer’s clusters actually are

In ordinary SPC, nearby data points have positive Potts couplings. At an intermediate temperature, points within a dense group can remain strongly correlated while different groups fluctuate independently. Swendsen–Wang samples this model by forming random bonds and recoloring the resulting components. SPC infers the data clusters from correlations accumulated over many draws. [Blatt, Wiseman & Domany](https://arxiv.org/abs/cond-mat/9702072)

Houdayer puts **two independent equilibrium configurations, \(A\) and \(B\), on the same interaction graph at the same temperature**. At each site he records \(r_i=s_i^A s_i^B\). A value of \(-1\) means the replicas disagree. He picks a connected component of those disagreements and swaps the two replicas’ spins throughout it. Inside the component, the replicas exchange their energy contributions. At its boundary, the outside spin is identical in both replicas, so the two boundary contributions also just trade places. The sum \(H(A)+H(B)\) is conserved, and the move is accepted with probability one. Other updates supply ergodicity. [Houdayer, §§2.1–2.2](https://arxiv.org/abs/cond-mat/0101116)

**Two dimensions enter through the geometry of disagreement.** The energy argument works on any graph. The move is useful when a disagreement component is large enough to rearrange a region yet small enough to leave other disagreements behind. If almost all disagreements form one component, swapping it nearly exchanges the two entire replicas. The nearest-neighbor square lattice was favorable for Houdayer’s spin glass. A dense neighbor graph built from points in \(\mathbb R^2\) need not share that property. [Houdayer, §2.3](https://arxiv.org/abs/cond-mat/0101116) · [Zhu, Ochoa & Katzgraber](https://doi.org/10.1103/PhysRevLett.115.077201)

## A 2D SPC variant that reads boundary geometry

The most direct bridge is an identity on any Ising edge \(ij\):

\[
r_i r_j=(s_i^A s_j^A)(s_i^B s_j^B).
\]

In words, **the edge crosses a boundary of Houdayer’s overlap field exactly when one replica draws a domain wall there and the other does not**. Overlay the two boundary drawings and erase every stroke they share. What remains outlines their disagreement. This construction also appears in the planar XOR-Ising literature. [Wilson, *XOR-Ising Loops and the Gaussian Free Field*](https://arxiv.org/abs/1102.3782)

For SPC, I’d transfer that operation to the **Fortuin–Kasteleyn (FK) partitions** that Swendsen–Wang already produces. For every neighboring pair, ask whether its endpoints belong to the same FK component in each replica. This comparison survives arbitrary renaming of Potts colors. ThermoMapper’s `LinkOverlap` already averages those edgewise comparisons into one number, and the sampler can retain individual FK partitions. The proposed extension is to **keep the locations of those edges on a planar graph and trace which ones form a boundary together in a single draw**. [LinkOverlap.cs](D:/aghado01/ThermoMapper/src/graphs/observables/LinkOverlap.cs:7) · [SwendsenWang.cs](D:/aghado01/ThermoMapper/src/clustering/graphical/spc/runtime/core/sampler/SwendsenWang.cs:425)

Imagine two dense lobes joined by a narrow neck. Across repeated draws at one temperature, three outcomes would mean different things:

- Both replicas repeatedly cut across the same part of the neck. The two regions and the location of their boundary are reproducible.
- Both usually separate the lobes, but the cut shifts from one end of the neck to the other. The two regions are reproducible, while ownership of the intervening strip is ambiguous.
- A comparable number of edges disagree, scattered throughout the lobes. The interiors themselves are breaking up.

A single overlap score can give the latter two cases the same value. Even a heat map of disagreement frequency has a precise limitation. If an edge is cut with probability \(p_e\), two independent draws disagree there with probability \(2p_e(1-p_e)\). The heat map can therefore be computed from ordinary SPC marginals. **The additional information is whether whole stretches of boundary move together.** That is what makes the planar version worth developing. Spatial SPC and replica-based Potts image segmentation both have precedents. The specific question here is what the geometry of paired thermal FK boundaries adds to the usual SPC readout. [Von Ferber & Wörgötter](https://arxiv.org/abs/cond-mat/0008013) · [Hu, Ronhovde & Nussinov](https://arxiv.org/abs/1106.5793)

## An exact Potts version of the move

A literal transplant runs into a problem at large \(q\). At infinite temperature, independent 20-color replicas disagree at 95% of sites. Even on a square grid, growing through every disagreeing neighbor tends to produce a nearly whole-replica swap.

The Potts interaction suggests a narrower rule. At each disagreeing site, record its unordered pair of colors \(\{A_i,B_i\}\). **Connect two disagreeing neighbors only if their color pairs intersect.** Choose a disagreeing seed uniformly and swap the replicas on its connected component.

For example, a site carrying \(\{\text{red},\text{blue}\}\) can be separated from a neighbor carrying \(\{\text{green},\text{yellow}\}\) at zero cost. No orientation of either pair makes that edge monochromatic. A neighbor where both replicas agree is also safe to leave outside. These are all the possible boundary cases, so the summed Potts energy is conserved. The unordered pairs survive the swap, which makes the reverse move equally probable. For \(q=2\), every disagreeing site carries the same pair, and this reduces exactly to Houdayer’s rule.

At \(q=20\) and infinite temperature, a given neighbor now has an **18.5%** chance of joining from a disagreeing site. I also checked all 65,536 pairs of four-color configurations on a weighted \(2\times2\) square. All 196,608 eligible seeded swaps conserved the summed energy and preserved the reverse component. That establishes a small exact check. Whether these swaps improve sampling over ordinary Swendsen–Wang at SPC temperatures is an open performance question.

**My first experiment would be the two-lobe graph with a neck of adjustable width.** Across a temperature sweep, measure how often the two lobe cores separate, where the separating cut crosses the neck, and whether each core remains internally connected. Put those curves beside magnetization and ordinary edge co-membership. The result I’d look for is a temperature interval where SPC confidently identifies **two regions** while assigning a measurable spatial uncertainty to **where one ends and the other begins**. That would give 2D SPC a useful output even if the replica exchange offers no speedup.

# would the functional of temperature, like susceptibility, be a 1d curve here or would some kind of surface crop up here conceptually

**Ordinary SPC susceptibility would still be a one-dimensional curve, \(\chi(T)\).** On a fixed 2D graph, each temperature gives one variance of the global magnetization. Houdayer’s two replicas share that temperature, so they still give you only one thermal axis. What the plane adds is the ability to ask *where* the fluctuations occur and *which parts fluctuate together*.

For the two-lobe example, I’d look at two plots side by side:

| Plot | What it tells you |
|---|---|
| \(P_{\mathrm{split}}(T)\), the probability that the two lobe cores belong to distinct FK clusters | A **curve** showing at which temperatures the lobes separate. |
| \(p(s,T)\), the distribution of boundary position \(s\) along the neck, among draws with one separating interface | A **surface** showing how precisely the split can be located at each temperature. |

Imagine that \(P_{\mathrm{split}}(T)\) stays near one across a temperature interval. A thin ridge in \(p(s,T)\) means the cut repeatedly lands in the same place. A ridge that broadens as \(T\) rises means the lobes remain distinct while the boundary becomes mobile. Two ridges mean the system favors two competing cut locations. **All three could give nearly the same split-probability curve.** On a general planar dataset, the corresponding object is a boundary map \(p(x,y\mid T)\) at each temperature.

There’s also a susceptibility specific to Houdayer’s two-replica idea. Let \(a_e=1\) when the replicas agree on whether edge \(e\)’s endpoints belong to the same FK cluster, and let \(Q\) be the average of \(a_e\) over all edges. In units with \(k_B=1\), an overlap susceptibility is

\[
\chi_Q(T)=\frac{|E|}{T}\operatorname{Var}_T(Q)
=\frac{1}{T|E|}\sum_{e,f}\operatorname{Cov}_T(a_e,a_f).
\]

That is still **one curve**, but the second expression shows exactly what it compresses. A stretch of boundary whose edges change agreement together contributes through many covariance terms. Keeping those terms by location or by edge separation \(r\) gives a spatial map or a correlation surface \(C(r,T)\). If you wanted a second *thermodynamic control*, you could introduce a coupling \(\epsilon\) that rewards replica agreement and study \(\langle Q\rangle(T,\epsilon)\). Then \(\chi_Q(T)\) is the slope of that surface in the \(\epsilon\) direction at zero coupling. [Franz & Parisi on coupled replicas](https://www.sciencedirect.com/science/article/pii/S037843719800315X)

For SPC, **boundary position versus temperature** is the surface I’d explore first. It answers a clustering question that a susceptibility peak leaves open: *over what temperature range do we know that there are two groups, and how precisely do we know where one ends?*

# i guess what im getting at is if there is a 2D surface that can be explored via the SW simulations such that we might identify peaks in 2D instead of 1D such that we could resolve different features of the system and do the clustering at different locations on F(x,y) where x would probably be susceptibility and y something related to the new second dimension somehow. we can always also incorporate new quantities, i have several things built already but its not like i can't add new features or enhancements

Yes. **You can use Swendsen–Wang draws to build a two-dimensional landscape in which different peaks correspond to different ways of clustering the same data, even at the same temperature.** The second axis I’d investigate is *which boundaries move together*. That gives you a way to distinguish partitions that susceptibility alone maps to the same value.

### A surface you can cluster from

At a fixed temperature \(T\), each retained SW draw gives an FK partition \(P\). Put each draw at a point \((X(P),Y(P))\).

For **\(X\)**, ThermoMapper’s FK susceptibility has a natural per-draw contribution,
\[
X(P)=\frac{1}{N}\sum_{C\in P}|C|^2.
\]
It is the size of the cluster containing a uniformly chosen site, averaged over sites in that draw. Its thermal average is \(\chi_{\rm FK}(T)\). A left–right split and a top–bottom split into equal halves have *exactly* the same \(X\). If you specifically want the Blatt magnetization susceptibility, I’d use magnetization \(m(P)\) from the draw’s spin configuration as the coordinate and compute its variance over draws. [FK susceptibility](D:/aghado01/ThermoMapper/src/graphs/models/potts/observables/Susceptibility.cs:5) · [Magnetization susceptibility](D:/aghado01/ThermoMapper/src/graphs/models/potts/observables/MagnetizationSusceptibility.cs:14)

For **\(Y\)**, the example below uses agreement with a left–right reference split minus agreement with a top–bottom reference split. Select the two occupied cells at \(X=2\). They have identical susceptibility contributions and opposite boundary geometry. The probabilities come from exact enumeration of the four-site Potts model. These two cells are equally probable alternatives within that column. The more populated cells elsewhere show why a geometrically distinct partition and a dominant peak are separate findings.

**For real data, I’d learn \(Y\) from replica disagreement.** Give each partition a vector \(b(P)\), with one entry per edge recording whether its endpoints fall in different FK clusters. Compare independent replicas at the same temperature and with similar \(X\). Which sets of edges repeatedly change together between those draws? The leading eigenvector \(v\) of their within-\(X\) boundary covariance gives one candidate coordinate, \(Y(P)=v^\top b(P)\). In the square example we supplied the horizontal-versus-vertical contrast by hand. Here the data supply the contrast. This construction also works on an ordinary data graph with no planar embedding.

The height of the surface is the observed probability \(P_T(X,Y)\). Its peaks are commonly visited partition families. To **cluster at a particular peak**, take the draws in its basin \(B\) and compute
\[
A^{(B)}_{ij}=\Pr_T\!\left(i\text{ and }j\text{ belong to the same FK cluster}\mid (X,Y)\in B\right).
\]
Now each peak has its own co-membership matrix and can yield its own consensus clustering. The test is whether independently sampled draws reproduce the peaks **and** yield distinct conditional partitions. A large variance along \(Y\) alone can also come from one broad cloud. [An example of reconstructing a joint landscape from Monte Carlo draws](https://www-wales.ch.cam.ac.uk/pdf/JCP.110.6896.1999.pdf)

### If you want the peaks themselves to be susceptibility peaks

There’s a second construction that more literally generalizes the current search for peaks of \(\chi(T)\). Take the learned edge contrast \(v_e\) and introduce a second control \(h\) through positive couplings \(J_e(h)=J_e\exp(hv_e)\). Positive and negative \(h\) favor opposite sides of the structural contrast. Ordinary SW then samples each point in the plane, and the surface height is **\(\chi(T,h)\)**. At \(h=0\) you recover the original graph. A ridge that splits as \(h\) varies would give you distinct locations at which to extract and compare clusterings.

I’d start with **\(P_T(X,Y)\)** for your question. It asks whether the *original system already visits several distinct clusterings* that the one-dimensional curve hides. The \(\chi(T,h)\) surface then asks a sharper follow-up: *which of those structures becomes stable when you selectively strengthen the edges that distinguish it?*




The spectral indexing paper suggests a capability beyond giving clusters consistent names: **fix a region of the graph and ask how it comes apart as temperature rises.** I tried that on the saved Iris sweep. It exposed a distinction the susceptibility curve and the ranked cluster sizes both leave open.

### What the spectral cut showed on Iris

At \(T=0.04712\), one SPC cluster contains 83 flowers. At the next measured temperature, \(T=0.04992\), those same flowers form three clusters of 42, 25, and 16. I took the archived coupling graph on the **83 parent members**, ordered them by its Fiedler vector, and split the ordering at its median. This borrows one step from Roque et al.’s recursive indexing method. I then froze the two sides, A and B, and looked up the later SPC memberships. Species labels played no role. [Spectral indexing paper, §IV](https://arxiv.org/abs/2611.21238) · [Iris reference measurements](D:/aghado01/ThermoMapper/issues/spc-BARS/thermal-profile-refinement-design.md:9)

| Later SPC cluster | Flowers on side A | Flowers on side B |
|---|---:|---:|
| 42 flowers | 42 | 0 |
| 25 flowers | 0 | 25 |
| 16 flowers | 0 | 16 |

The parent graph already contained a direction that separated the 42-flower daughter from both others. The three daughter memberships account for **87.7% of the variation along that spectral coordinate**. Randomly assigning the same numbers of flowers to three groups would account for 2.4% on average. This is a retrospective comparison on one graph shared by both methods. It establishes geometric agreement on this event. A predictive test would freeze the candidate regions before examining later temperatures and score them on an independent sweep. [Reproducible calculation](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-partition-density/iris-parent-spectral-cut.R)

Holding A and B fixed lets us follow three quantities across the sweep: the fraction of pairs clustered together **within A**, **within B**, and **across A and B**.

![Pairwise cluster membership within and between two fixed spectral halves of the Iris parent across temperature](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-partition-density/iris-parent-pair-curves.png)

At the warm magnetization-fluctuation peak, \(T=0.04447\), **all three fractions are still 1**. At \(T=0.04992\), across-side membership falls to zero. A remains wholly together. Within B, only 51.2% of pairs remain together because B has already divided into the groups of 25 and 16. That pattern persists through \(T=0.05938\). So the three-way split has a spatial description: **one side separates intact while the other side also splits internally.** A single peak location cannot tell you that. These measurements come from the pooled SPC partition at each temperature. [Saved memberships](D:/aghado01/ThermoMapper/artifacts/spc-slice4-tests/qualified/bwd1997-iris-profile/20261124T164345.667Z/analysis/20261124T164402.411Z-1690d65d/memberships.csv)

### How this connects the other papers

**Houdayer gives your original 2D landscape idea a concrete pair of axes.** For each retained FK partition at a *fixed* temperature, let \(x\) be the fraction of across-side pairs still connected, and \(y\) the average of the two within-side fractions. A joined parent lands at \((1,1)\). Two intact, separated sides land at \((0,1)\). Fragmentation within either side moves the point downward. The distribution of draws on that plane could distinguish two competing, individually coherent partitions from gradual disintegration, even when their thermal averages look alike. Houdayer’s contribution here is the idea of locating disagreement between replicas. The proposed coordinates use FK memberships and survive arbitrary Potts color relabeling. The figure above traces pooled cuts; measuring the **joint distribution** takes draw-level memberships or a dedicated accumulator. [Houdayer](https://arxiv.org/abs/cond-mat/0101116) · [SPC retention design](D:/aghado01/ThermoMapper/issues/spc/sw-retention-brief.md)

**Murua and Wicker give you a second *control* axis.** Freeze the reference regions on the observations and evaluate that same separation measurement over \((T,\text{bandwidth})\). Then you can ask whether the 42-flower branch recurs across a substantial bandwidth range, whether its separation temperature shifts, and whether the 25/16 split disappears first. That would turn your existing kernel and bandwidth options into an experiment about **which branch depends on which modeling choice**. Stable node IDs allow the comparison even as coupling strengths change. [Murua and Wicker, *The Conditional-Potts Clustering Model*](D:/aghado01/bibliotecha/compendia/clustering/murua_wicker_2014/murua_wicker_2014_conditional_potts_clustering.md)

**The lemmas paper and Barbu–Zhu suggest two ways to investigate an ambiguous branch.** Cazenave’s graph invariants can describe the *shape* of competing memberships. A six-node path and a six-node star with equal edge couplings have identical Potts energy curves, yet the Randić–diameter bound distinguishes their support graphs. Barbu and Zhu supply a different capability: score how well a whole region is explained by a model. For your distribution-valued nodes, that opens a question like “do these neighboring histograms admit a common generative explanation?” You could first score partitions already visited by SPC. Giving that score weight in the sampling target would define a new clustering model. [Cazenave](https://arxiv.org/abs/2611.03879) · [Exact path/star example](D:/aghado01/ThermoMapper/issues/spc/partition-landscapes-discussion.md:56) · [Barbu and Zhu](https://pubmed.ncbi.nlm.nih.gov/16119263/)

For your automated clustering goal, I’d pursue the **branch-specific thermal curves** first. They let you ask whether there is a temperature interval where a candidate group has separated from its neighbors *and still holds together internally*. Different groups can satisfy those conditions over different intervals. On Iris, the fixed spectral cut located one boundary exactly, and the within-B curve immediately showed why stopping at that binary cut would miss another division. That is a concrete role for spectral indexing in SPC: give the thermal evidence an address, then let the measurements determine how much structure survives there.

Yes. Your original intuition was about **giving a cluster a name you can use to find it again**. I used the indexing paper’s first spectral cut to study the Iris split. The indexing idea goes further: it could let you query an entire SPC sweep by *which observations you mean*, even as cluster ranks, labels, and boundaries change.

**Roque et al.** assign binary addresses to quantization centroids. They recursively bisect an affinity graph using the Fiedler ordering. Every early bit identifies a broad region, and later bits distinguish observations within it. For SPC, I’d build that reference tree once on the observations, fix its branch orientations, and save it. A prefix such as `01` would then denote the same set of observations at every temperature, after a BARS refinement, or across bandwidth runs on those same observations. [Roque et al., §IV](https://arxiv.org/abs/2611.21238)

The important extension is that **a thermal cluster can have an exact address even when it crosses the spectral cuts**. Give each observation a leaf. To name a cluster, list the largest tree regions it contains in full. For example, `00* ∪ 10*` names all observations in those two regions. This representation always exists because individual leaves are available. A cluster that aligns with the graph geometry may need only one or two prefixes. One that cuts across many branches may need a longer list. Whether spectral indexing gives shorter, more informative descriptions than another tree is itself testable.

### What that buys you on Iris

I queried all **451 saved temperatures** for the 42-flower daughter we discussed. It happens to occupy one complete side of the frozen spectral cut on its 83-flower parent, so within that parent we can call it **A**. Following A gives a more precise account than following “cluster 2.” [Spectral-cut calculation](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-partition-density/iris-parent-spectral-cut.R) · [Archived memberships](D:/aghado01/ThermoMapper/artifacts/spc-slice4-tests/qualified/bwd1997-iris-profile/20261124T164345.667Z/analysis/20261124T164402.411Z-1690d65d/memberships.csv)

| Temperature | What the index finds |
|---|---|
| 0.04712 | All 42 members of A are inside the 83-flower parent. A has yet to appear as a separate cluster. |
| 0.04992, 0.05290, 0.05604 | Exactly A appears as the second-largest cluster. |
| 0.05938 | Exactly the same 42 flowers are now the largest cluster. |
| 0.07063 | The closest cluster contains 39 of A’s 42 flowers and no outsiders. Its Jaccard overlap with A is \(39/42=0.929\). |

That gives you three scientifically different answers to “is this cluster still there?” At the cold end, **its members are together inside a larger group**. Over four measured temperatures, **it is recovered exactly**. Later, **a smaller core survives**. You can retrieve all three from memberships without choosing a universal threshold for cluster identity. A split or merger can likewise retain links to every contributing group.

There’s also a direct role for the index when the archive gets large. Suppose two clusters have counts \(c_b\) and \(d_b\) in each reference region \(b\) at a given depth. Their overlap can be at most \(\sum_b \min(c_b,d_b)\). If that bound is already too low for the query, you can skip the candidate. Descending the tree tightens the bound until the overlap is exact. **Any partition tree gives the guarantee. The empirical question is how early a spectral tree can answer queries about real SPC clusters.**

Two other meanings of *index* matter in this collection. **Zeger and Gersho’s pseudo-Gray coding**, cited by Roque, assigns codes to reduce the cost of confusing one quantized object with another. That suggests an alternative SPC objective if you later want similar membership patterns to receive similar short codes. **The Double Entropy Fit Index**, the other “index” in your folder, scores how well a proposed partition fits the graph. It could help decide *which* candidate to retain once a membership query has retrieved several. [Zeger and Gersho](https://doi.org/10.1109/26.64657) · [Double Entropy Fit Index](https://arxiv.org/abs/2611.23523)

The capability I’d want in your pipeline is a query like **“show me where this group first resolves, where it recurs exactly, and where it starts losing members.”** The indexing paper supplies a persistent way to refer to *this group*. The sweep supplies the evidence for what happens to it. That works even when you insert temperatures later, and it gives BARS a specific branch whose transition you might want to resolve more closely.

**Landsat gives us a concrete example of why a cluster needs an identity across temperatures.** I replayed the saved SPC measurements and found a red-soil group that was hard to recognize at the same temperature across seeds. One temperature step warmer, nearly the same observations reappeared. That group then split into two daughters whose memberships were remarkably consistent across all three seeds. The daughters also differed across all four satellite bands. [Replay report and method](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/review-state.md)

### The hierarchy BWD actually reported

BWD describe four transitions. Cotton separates first. The remaining branch divides into red soil and a group containing the other four terrain classes. Red soil then divides in two, although the reference labels call both daughters simply *red soil*. Finally, the other branch resolves into grey soil, very damp grey soil, damp grey soil, and vegetation stubble. By that fourth transition, cotton and the red-soil branch have already lost coherence. **No single horizontal cut through temperature can recover their reported hierarchy.** BWD specifically ask what distinguishes the two red-soil groups. [BWD, §5.5 and Figures 9–10](D:/aghado01/bibliotecha/compendia/clustering/blatt_wiseman_domany_1997/blatt_wiseman_domany_1997_data_clustering_granular_magnet.md:1218)

### What happened to red soil in your saved sweep

I used the existing five-neighbor Gaussian graph on 6,435 observations, with \(q=20\), 65 measured temperatures, and three simulation seeds. I reconstructed all 195 partitions from the saved edge measurements and checked their counts against the archived summaries. I used the terrain labels to locate a red-soil reference group on the first seed. On the other two seeds I searched by **observation IDs alone**, then checked the labels afterward. [Source experiment](D:/aghado01/ThermoMapper/issues/spc/bayesian-clustering-design.md:223) · [Replay code](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/landsat-branch-retrieval.R)

| Temperature | What the memberships show |
|---|---|
| **0.07912** | The reference seed has a 916-point cluster that is 98% red soil. On the other seeds, its closest matches are absorbed into groups of 3,344 and 3,289 points. |
| **0.08473** | One measured step warmer, the other seeds yield cores of 801 and 810 points, both entirely red soil. Their Jaccard overlaps with the original 916-point group are **0.874 and 0.884**. |
| **0.09716** | All three cores first meet the same two-daughter split criterion here. The reference daughters have **387 and 273** members. Their counterparts have **382 and 271**, then **376 and 278**. All are red soil. Daughter-by-daughter Jaccard overlap is **0.972–0.987**. |

The split check required each daughter to retain at least 20% of its parent core, both together to retain at least 70%, and at least 80% of each daughter’s members to come from that parent. This is evidence for a reproducible subdivision of a red-soil **core** on this graph. BWD did not publish member IDs that would let us establish that theirs were the same two groups. [Split checks](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/landsat-red-core-split.csv) · [Matched daughters](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/landsat-red-daughters.csv)

There’s a direct answer to BWD’s question for *this* pair. The median central-pixel readings in bands 1–4 were **(53, 79, 96, 79)** for one daughter and **(67, 111, 120, 97)** for the other. Their middle 50% ranges were disjoint in every band. The difference also appeared when averaging over the nine-pixel neighborhood. One group is brighter across all four bands. That gives us a specific experiment: remove each patch’s overall brightness and see whether its *relative band profile* still supports the split. The current data establish a radiometric distinction; the physical cause remains open. [Band profiles](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/landsat-red-band-profiles.csv) · [UCI band layout](https://archive.ics.uci.edu/dataset/146/statlog%2Blandsat%2Bsatellite)

### Where the hierarchy remains unresolved

Cotton produced an identical **389-member core** on all three seeds at \(T=0.02471\). It was 96% cotton and covered 53% of the cotton observations. Vegetation stubble behaved very differently. Its best single-cluster match on the reference seed contained 5,825 observations and was only 11% stubble. The closest candidate for BWD’s four-terrain parent also contained the entire retrieved red core. **These runs support the cotton core and red subdivision. They leave the four-way soil branch unresolved.** [Per-class results](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/landsat-branch-retrieval.csv)

![Six Landsat terrain classes reach their best single-cluster matches at different temperatures](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/landsat-class-temperature.png)

This changes what I’d ask of the automated method. **The spectral index** can give a candidate branch a fixed address so it can be retrieved after a temperature shift or a rank change. I used exact node IDs here, so the Landsat result gives us a benchmark against which to test that index. **BARS** could then refine the interval where that particular parent releases its daughters. **Replica disagreement** could tell us whether an uncertain interval contains competing partitions or a consistently eroding core.

The remaining decision is how to assemble a partition. Allowing each terrain its own temperature raised mean class Jaccard on the two check seeds from **0.192 to 0.289** and **0.195 to 0.296**, but the retrieved sets claimed thousands of observations more than once. That’s the gap Landsat exposes in a way Iris doesn’t: finding good branches at different temperatures is feasible, and choosing **which overlapping branches can coexist in the final answer** is a distinct inference problem. [Full analysis](D:/aghado01/ThermoMapper/artifacts/mdnav/spc-landsat/review-state.md)
