Fixes confirmed landed: ligatures, hyphen splits, stranded equation numbers, first-page blocks and split headings are all clean on re-check. Starting the dive now with outlines of the seven chapters.

Chapters 14, 11 and 8 are read and noted. Now chapter 2 (constraint sets and sampling), then a skim of 3, 5 and 15 before I write up.

The codex is good enough to dive, and I read it against the audio line. Chapter 14 is the closest published thing to your teacher sketch, and it stops short in three places that are each one of your own ideas. Chapters 11, 8 and 2 supply the causal, history and adequacy pieces around it.

## Chapter 14 (Murphy and Godsill)

What the text gives:

- **Model:** the signal is a sum of Gabor atoms, each with an on/off indicator (14.3), and the coefficients get a heavy-tailed prior (14.16–14.19).
- **Indicator priors, in increasing structure:** independent on/off (14.20–14.25), a two-state chain along time or along frequency (14.26–14.27), and a four-neighbour lattice model (14.28). The authors name the lattice model as Ising and call its coupling J an inverse temperature.
- **Data term:** the odds that an atom is on are the neighbours' prior odds times a factor that depends on how well the atom explains the residual left by all other active atoms (14.44, with 14.37–14.38).
- **Fitting:** one-atom-at-a-time sampling over the whole signal. The chain's transition probabilities are learnt per frequency band (14.51–14.56). J and the bias K are fixed by hand, because the normalising constant depends on them (end of 14.6.1).
- **Evidence:** one 3-second music clip with synthetic noise. Table 14.1 has the lattice prior at 17.9 dB with 8% of atoms on, against 17.7 dB with 30% on for the unstructured prior with learnt rate. So structure buys the same quality with about a quarter of the atoms, on one clip and with no speech.

Where it stops, in my reading and not in the text:

- **Two states, not groups.** It separates structured energy from noise. Nothing in it says which active atoms belong together.
- **One temperature, constant couplings.** Their J = 0.5 sits just on the ordered side of the square-lattice critical value (about 0.44). With constant couplings a temperature sweep has a single transition, so your sweep needs data-dependent links to show a hierarchy of groupings.
- **Lattice neighbours only.** Links along frequency carry common onset and links along time carry continuity, but the harmonics of one voice are not lattice neighbours. Grouping a voice needs long-range links, and the chapter says other connectivity is possible without offering any.
- **No same-source likelihood.** The data term scores presence. The edge weight is where such a likelihood would plug in, and that is still your open question.
- **Batch.** Because the Gabor frame is redundant, the data term also couples overlapping atoms, so cluster moves would be exact only for the prior part.

## Chapter 11 (Vaswani and Lu)

This is the causal counterpart: estimate the current sparse vector from the current measurement and the previous estimate only.

- "The active set changes slowly" becomes recovery given a known set with a few misses (onsets) and extras (offsets).
- The noise-free requirement falls from independence of 2|N| columns to |N| + misses + extras (section 11.4.2). That is an exact sense in which history reduces what must be measured: by how little changed, not by how much is active.
- A Kalman filter on the current active set, followed by a sparse step on its residual, handles slowly changing values (Algorithm 3).
- The stability theorem is stated only qualitatively. Its key condition is that the worst-case detection delay is shorter than the gap between changes; the constants are in their reference [15], which the codex does not hold.
- The guarantees assume near-isometric measurement matrices, which a redundant Gabor frame is not, so they do not transfer as they stand.

## Chapter 8 (Aravkin, Burke, Pillonetto)

- It covers smoothing only; online use is explicitly left out (8.1).
- The whole-trajectory estimate is one least-squares problem with a block-tridiagonal matrix (8.6–8.9). Robust losses, state constraints and a sparsity penalty all keep that structure (8.5, 8.4, 8.81).
- Section 8.2.5 shows that the forward pass of the solve is the filter and the back-substitution is the smoother.
- The sparse section has theory and no experiments.

My reading: the back-substitution correction is exactly what the future adds to the present. That makes it a candidate for a future worth teaching, since a teacher may smooth while a student must filter.

## Chapters 2 and 3

- **Adequacy of a representation (ch2):** an operator is adequate on a signal family when it does not shrink differences between members (2.16). Decoding error is then at most twice the noise divided by the lower constant (Lemma 2), and the argument holds for nonlinear operators.
- **Model error is explicit (ch2):** the convergence theorem's error has a separate term for the distance of the true signal from the model family (2.43).
- **A real limit (ch2):** with a nonlinear operator, the squared-error objective is convex on sums of the family only if the operator is affine there (Lemma 7).
- **Overlapping blocks (ch2):** structured supports with overlapping blocks are flagged as the hard case, and harmonic stacks are that case.
- **Noise law fixes the misfit (ch3):** Table 3.1 pairs exponential noise with the Itakura–Saito distance, which is the pairing for power spectrograms. Recovery of which elements are active is named as open (3.4).

## Candidate exact questions

These are candidates only; I started no brief.

1. **Chain memory:** in the two-state chain seen through noise, how fast does the forecast stop depending on observations more than k steps back? This may overlap your reliability-threshold result.
2. **What the future adds:** the smoother-minus-filter correction in the linear chain, as a finite identity from 8.2.5.
3. **Change, not size:** the column-count statement from 11.4.2, with the failure case where the change is as large as the active set.
4. **Adequacy:** Lemma 2 of chapter 2 in a general metric setting, with the failure case of a zero lower constant.

## Coverage and residue

- **Read closely:** chapter 14 sections 14.3–14.8.
- **Read in core sections:** chapter 11 (11.3–11.5, 11.6.3), chapter 8 (8.1, 8.2.2–8.2.3, 8.6–8.7) and five subsections of chapter 2.
- **Read in part:** two units each of chapters 3, 5 and 15. Chapter 15 is supervised phone classification and chapter 5 is tensor factorisation; neither looked central.
- **Not read:** 14.1–14.2, 11.6.1–11.6.2, 11.7, most of 8.3–8.5 and chapter 2's sections 2.4 and 2.6.5.

Seven anchored notes (N001–N007) are in the mdnav journal under the codex's `.doc-dive` folder.

I'm checking the candidates against the existing Lean files and briefs in the repo; several look partly covered already, including memory depth, lower-constant stability, and a generalized Swendsen–Wang brief.

Yes to both. Checked against what the repo already proves, there are two Lean lines worth doing, one cheap one, and one that is probably covered. I compared against your existing Lean by theorem names only, so "new" means I saw nothing by name that covers it.

## Lean work

**1. Forgetting and latency in a hidden chain (new, the main one).** Your memory-depth files treat the memory of the observed process, and the reliability slice treats a fallible cue. Neither covers a hidden on/off state seen through noise, which is chapter 14's chain prior.

- **Truncation rate.** For a two-state hidden chain, the forecast from the last k observations and the forecast from the full history differ in log-odds by at most Δ·τ^(k−1), for every observation sequence and every likelihood.
  - Δ = |log(p00·p11 / (p01·p10))|
  - τ = |√(p00·p11) − √(p01·p10)| / (√(p00·p11) + √(p01·p10))
  - Failure case: a zero transition probability gives τ = 1, so no uniform rate.
  - τ is never smaller than the chain's own mixing rate p00 + p11 − 1, so data can make history matter more than the prior alone says, up to τ.
  - With the values in Figure 14.6 (p00 = 0.95, p11 = 0.5): τ ≈ 0.63, and ten blocks of history pin the forecast to within about 0.05 in log-odds.
- **Latency.** For the scalar linear-Gaussian chain in steady state, the smoother's backward gain equals the filter's closed-loop pole. So the value of L steps of lookahead saturates at the same geometric rate at which the past is forgotten.

Both statements are my derivations, not Carmi's; I checked the algebra here but nothing is formalised. They give exact small-model answers to two of your open questions (what truncating history costs, and prediction under latency), in quantities chapter 14 already learns per frequency band (14.51–14.56).

**2. Grouping without labels across a weak link (new, belongs with your generalized Swendsen–Wang brief).** Section 1 of that brief asks for the partition prior and its treatment of the number of groups. The smallest exact case, in the random-cluster model:

- Two fragments joined by a single link are grouped with probability p/(p + q(1−p)), whatever sits on either side.
- With k parallel links it is (1−(1−p)^k) / ((1−(1−p)^k) + q(1−p)^k).

So redundantly linked fragments stay grouped at temperatures where singly linked ones split. A temperature window that separates groups exists only when links are unequal, which is the exact form of my point that constant couplings give no hierarchy. This is standard random-cluster material from memory; check it against Grimmett before a brief.

**3. Change, not size (new, cheap).** Chapter 11's counting statement: with a known set that has a few misses and extras, unique recovery needs independence of |N| + misses + extras columns, with a tightness witness. Pure finite linear algebra.

**4. Decoding from a lower constant (probably covered).** Chapter 2's Lemma 2 looks like a corollary of what `MeasuredStability` and `IsometryCondition` already hold. Read those before adding anything.

I also checked (14.44) by hand and it is correct as printed. It needs no proof; it would enter your enumeration fixture as the declared likelihood for presence, which that brief asks for.

## Reading

In priority order; citations marked "from memory" need verifying before you fetch.

1. **Wolfe, Godsill and Ng 2004** (JRSS B, with discussion). Chapter 14's base model, including the appendices it defers to. Fetch.
2. **Grimmett, in your codex.** The coupling of spins and bonds, conditional edge probabilities, and the Swendsen–Wang section. This grounds item 2.
3. **Barbu and Zhu 2005.** Your brief already cites it and notes that a local conversion would give line anchors. Convert it. Higdon 1998 on partial decoupling is the simpler ancestor (from memory).
4. **Bishop chapter 13, in your codex.** Forward–backward, Kalman and smoother definitions for item 1. For the forgetting literature itself: Atar and Zeitouni 1997, and Le Gland and Mevel 2000 (both from memory).
5. **Murphy's 2013 thesis** (chapter 14's reference 18), for the marginalised sampler and more data, if it is obtainable.
6. **Vaswani 2010** (chapter 11's references 15 and 22), only if item 3 grows. They hold the constants behind the stability theorem.
7. **Unread Carmi sections:** 8.2.5, 8.5.2, 11.6.1–11.6.2 and 2.3.1.5. Chapter 12 (time-varying sparse signals) is the one unconverted chapter on the same theme as chapter 11.

The reading that would address the gap in chapter 14, a likelihood for "same source" on the links, is not in Carmi. Neighbourhood-structured shrinkage on the time-frequency plane (Kowalski and Torrésani; Siedenburg and Dörfler; both from memory) is the nearest cheap deterministic cousin.

I'd start with item 1, then item 2. Say the word and I'll draft statement briefs for them; I have started nothing.