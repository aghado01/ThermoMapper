Journal Article

# Martingale posterior distributions

Edwin Fong ,   Edwin Fong

The Alan Turing Institute

,

London

,

UK

Department of Statistics, University of Oxford

,

Oxford

,

UK

Search for other works by this author on:

[Oxford Academic](/jrsssb/search-results?f_Authors=Edwin+Fong)

[Google Scholar](http://scholar.google.com/scholar?q=author:%22Fong Edwin%22)

Chris Holmes ,   Chris Holmes

The Alan Turing Institute

,

London

,

UK

Department of Statistics, University of Oxford

,

Oxford

,

UK

*Address for correspondence:* Chris Holmes, Department of Statistics, University of Oxford, 24-29 St Giles', Oxford OX2 3LB, UK. Email: [cholmes@stats.ox.ac.uk](mailto:cholmes@stats.ox.ac.uk)

Search for other works by this author on:

[Oxford Academic](/jrsssb/search-results?f_Authors=Chris+Holmes)

[Google Scholar](http://scholar.google.com/scholar?q=author:%22Holmes Chris%22)

Stephen G Walker  Stephen G Walker

Department of Statistics and Data Sciences, University of Texas

,

Austin

,

United States

Search for other works by this author on:

[Oxford Academic](/jrsssb/search-results?f_Authors=Stephen+G+Walker)

[Google Scholar](http://scholar.google.com/scholar?q=author:%22Walker Stephen G%22)

Read before The Royal Statistical Society at a meeting organized by the Research Section on Monday, 12 December 2022, Dr Maria De Lorio in the Chair.

**Conflict of interest:** None declared.

Author Notes

*Journal of the Royal Statistical Society Series B: Statistical Methodology*, Volume 85, Issue 5, November 2023, Pages 1357–1391, [https://doi.org/10.1093/jrsssb/qkad005](https://doi.org/10.1093/jrsssb/qkad005)

Published:

02 February 2024

Article history

Received:

29 March 2021

Revision received:

14 February 2022

Accepted:

18 February 2022

Published:

02 February 2024

## Abstract

The prior distribution is the usual starting point for Bayesian uncertainty. In this paper, we present a different perspective that focuses on missing observations as the source of statistical uncertainty, with the parameter of interest being known precisely given the entire population. We argue that the foundation of Bayesian inference is to assign a distribution on missing observations conditional on what has been observed. In the i.i.d. setting with an observed sample of size *n*, the Bayesian would thus assign a predictive distribution on the missing *Y**n*+1:∞ conditional on *Y*1:*n*, which then induces a distribution on the parameter. We utilize Doob’s theorem, which relies on martingales, to show that choosing the Bayesian predictive distribution returns the conventional posterior as the distribution of the parameter. Taking this as our cue, we relax the predictive machine, avoiding the need for the predictive to be derived solely from the usual prior to posterior to predictive density formula. We introduce the *martingale posterior distribution*, which returns Bayesian uncertainty on any statistic via the direct specification of the joint predictive. To that end, we introduce new predictive methodologies for multivariate density estimation, regression and classification that build upon recent work on bivariate copulas.

Bayesian uncertainty, copula, martingale, predictive inference

Issue Section:

[Discussion Paper](/jrsssb/search-results?f_TocHeadingTitleList=Discussion+Paper)

Collection:  [RSS Publications](/rsspublications)

## 1 Introduction

Statistical uncertainty in a parameter of interest arises due to missing observations. If a complete population is observed, then the parameter of interest can be assumed to be known precisely. In this paper, we argue that the Bayesian accounts for this uncertainty by constructing a distribution on the missing observations conditional on what has been observed. This, in turn, induces a distribution on the parameter given the observed data, which we will see is the posterior distribution. In this work, we will describe and generalize this framework in detail for the case where the observations are independent and identically distributed (i.i.d.), and we will also briefly consider other data structures.

In the i.i.d. case, given Y1:n∼iidF0⁠, where *F*0 is the unknown true sampling distribution, the missing observations are the remaining *Y**n*+1:∞, and as such we focus our modelling efforts directly on the predictive density

p(yn+1:∞∣y1:n).

(1.1)

Here, the construction of the predictive density is for parameter inference and not for forecasting future observations as is more usual. For inference, we assume that the object of interest is fully defined once all the observations have been viewed, which we write as *θ*∞ = *θ*(*Y*1:∞). It is clear then that ([1.1](#M0001)) induces a distribution on *θ*∞, and we call this scheme of imputing *Y**n*+1:∞ and computing *θ*∞ as *predictive resampling*. A key observation is that *Y*1:∞ will always contain the observed *Y*1:*n* = *y*1:*n* as the predictive Bayesian considers the observed sample to be fixed, in contrast to the frequentist consideration of other possible values of *Y*1:*n*.

For i.i.d. observations, the traditional Bayesian approach is to elicit a prior density *π*(*θ*) and sampling density *f**θ*(*y*), derive the posterior *π*(*θ* | *y*1:*n*), then compute the predictive density through

p(y∣y1:n)=∫fθ(y)π(θ∣y1:n)dθ.

(1.2)

A concise summary of our approach is the following: while de Finetti (1937) provided a representation of Bayesian inference, which relies on exchangeability and the prior distribution, we will introduce a framework based on the results of Doob (1949), which relies solely, in the i.i.d. case, on the predictive distribution. We will see that this framework based on Doob’s results is more flexible and the mathematical requirement amounts to the construction of a martingale—it is this flexibility we exploit in this paper. In fact, through Doob’s theorem, we will see that predictive resampling, as described above, is identical to posterior sampling when using ([1.2](#M0002)) as the predictive and *θ* indexes the sampling density, in which case *θ*∞ ∼ *π*(*θ* | *y*1:*n*). Denoting by *p*(*y*) the prior predictive, this connection is illustrated below for the traditional Bayesian case:

fθ(y),π(θ)⟶Bayes′ruleπ(θ∣y1:n)⟶∫fθ(y)π(θ∣y1:n)dθposteriorpredictivep(y∣y1:n)π(θ∣y1:n)⟵Yn+1:∞∼p(⋅∣y1:n)Doob′stheoremp(y∣y1:n)⟵predictiveupdatep(y)

However, the traditional Bayesian focus on the prior on *θ* makes no appeal to the underlying cause of the uncertainty, that is, the unobserved part of the study population *Y**n*+1:∞. Furthermore, the traditional prior-to-posterior computation is becoming increasingly strained as model complexity and data sizes grow. In our work, we advocate the predictive resampling strategy—given *y*1:*n*, our starting point is directly the predictive model ([1.1](#M0001)) and the target statistic of interest *θ*∞, noting now that *θ*∞ is no longer restricted to indexing the sampling density. We relax de Finetti’s assumption of exchangeability, but we must now take care to construct ([1.1](#M0001)) so that *θ**N* is indeed convergent to some *θ*∞, where *θ**N* = *θ*(*Y*1:*N*) can be viewed as an estimator. We highlight here that we use *n* and *N* for the size of the observed dataset and the imputed population, respectively. In the spirit of Doob, we rely heavily on martingales, which also aid in ensuring that expectations of limits coincide with fixed quantities seen at the sample of size *n*. This can be regarded as a predictive coherency condition, and we designate the distribution of *θ*∞ as the *martingale posterior*. Our choice of ([1.1](#M0001)) will be density estimators based on recent ideas in the literature, specifically the *conditionally identically distributed* (c.i.d.) sequence of Berti et al. (2004) and bivariate copula update of Hahn et al. (2018).

We now discuss why one would want to go through the route of obtaining the martingale posterior via the induced distribution of *θ*∞ from ([1.1](#M0001)) rather than the traditional likelihood-prior construction. Firstly, predictive models are probabilistic statements on observables, which removes the need to elicit subjective probability distributions on parameters that may have no real-world interpretations and only index the sampling density. Secondly, the martingale posterior establishes a direct connection between prediction and statistical inference, opening up the possibility of using modern probabilistic predictive methods for inference (Breiman, 2001) and transparently acknowledges the source of statistical uncertainty as the missing *Y**n*+1:∞. Thirdly, working directly with predictive distributions is highly practical. For an elicited 1-step ahead predictive, we can predictively resample by carrying out the recursive update

{p(y∣y1:N−1),yN}↦p(y∣y1:N)

to sample *Y**n*+1:*N* for a large enough *N* such that *θ**N* has effectively converged to a sample from the martingale posterior, or *N* matches a known finite study population size. In complex scenarios such as multivariate density estimation and regression, we introduce new copula-based methodologies where our computations remain exact, GPU-friendly and parallelizable, returning us Bayesian uncertainty without any reliance on Markov chain Monte Carlo (MCMC). Finally, a predictive approach more clearly delineates the core similarities and differences between Bayesian and frequentist uncertainty.

We will focus on the i.i.d. data setting in this work, which corresponds to exchangeable traditional Bayesian models. In this setting, the martingale posterior can indeed be regarded as a generalization of the traditional Bayesian model, as the class of c.i.d. models is more general and contains the class of exchangeable models which we will see in Section [3.2](#qkad005-s2.2). In more complex data structures beyond i.i.d. data, such as those encountered in hierarchical modelling or time series, our framework would still apply. In this case, the missing observations we require may no longer be *Y**n*+1:∞, and model elicitation would no longer only involve a sequence of predictive distributions. For example, a simple hierarchical setting is the observation process *Y**i* ∼ *p*(*y**i* | *θ**i*), where *θ**i* is itself drawn from an unknown *G*0 and we may be interested in some functional *γ*(*G*0). Here, we only observe *Y*1:*n* = *y*1:*n*, so the missing observations of interest are now the unobserved random effects *θ*1:∞. We can thus seek to impute *θ*1:*n* ∼ *p*(*θ*1:*n* | *y*1:*n*) from the data, followed by the missing remainder *θ**n*+1:∞ ∼ *p*(*θ**n*+1:∞ | *θ*1:*n*). Computing *γ*(*θ*1:∞) would then return us a posterior sample. For the remainder of the paper, we will focus only on the i.i.d. case and leave the details of non-i.i.d. settings for future work.

In Section [2](#qkad005-s1), we formally investigate the connection between predictive and posterior inference and introduce a predictive framework for inference and the resulting martingale posterior. We then utilize the bootstrap as a canonical example to distinctly compare Bayesian and frequentist uncertainty. We postpone the discussion of related work until Section [2.5](#qkad005-s1.5) in order to provide context beforehand. In Section [3](#qkad005-s2), we discuss predictive coherence conditions for martingale posteriors, utilizing c.i.d. sequences. In Section [4](#qkad005-s3), we revisit the bivariate copula methodology of Hahn et al. (2018) for univariate density estimation and extend it to obtain the martingale posterior. We then generalize this copula-based method to multivariate density estimation, regression and classification. Section [5](#qkad005-s4) then provides a thorough demonstration of the above methods through examples. In Section [6](#qkad005-s5), we discuss some theoretical properties of the martingale posterior with the copula-based methodology. Finally, we discuss our results in Section [7](#qkad005-s6).

## 2 A predictive framework for inference

### 2.1 Doob’s theorem and Bayesian uncertainty

Uncertainty quantification lies at the core of statistical inference, and Bayesian inference is one framework for handling uncertainty in a formal manner. The Bayesian begins with the random variables (Θ, *Y*1, *Y*2, …), where (*Y*1, *Y*2, …) are the observables of interest, and Θ is the parameter which indexes the sampling density fθ(y)⁠. We assume throughout that the appropriate densities exist. For i.i.d. data, the Bayesian elicits a joint probability model for the observables and parameter with joint density

p(θ,y1:N)=π(θ)∏i=1Nfθ(yi)

(2.1)

for each *N*. Here, the density *π*(*θ*) represents prior knowledge about the parameter which generates the observations, and under a subjectivist point of view, Π(A)=∫Aπ(θ)dθ represents the subjective probability that the generating parameter value Θ lies in the set *A*. Marginalizing out Θ gives the joint density of the observables,

p(y1:N)=∫∏i=1Nfθ(yi)dΠ(θ).

(2.2)

De Finetti, however, argued that the direct likelihood-prior interpretation of the Bayesian model was insufficient, as Θ is of a ‘metaphysical’ nature and probability statements should only be on observables (Bernardo & Smith, 2009). This then motivated the notion of exchangeability of the infinite sequence (*Y*1, *Y*2, …), where the joint probability *P* of the finite sequence of observables *Y*1:*N* = (*Y*1, …, *Y**N*) is invariant to the ordering of *Y**i* for all *N*. Through de Finetti’s representation theorem (de Finetti, 1937) and extensions thereof (e.g., Hewitt & Savage, 1955), the assumption of exchangeability induces the likelihood-prior form of the joint density in ([2.2](#M0004)) (where Π may not have a density), which motivates such a specification of the Bayesian model. The representation theorem, however, is only part of the story. As alluded to in Section [1](#qkad005-s0), the source of statistical uncertainty is the lack of the infinite dataset *Y**n*+1:∞ with which we could pin down any quantity of interest precisely. Bayesian uncertainty through the lens of the prior is still opaque in this regard, even with the aforementioned representation theorem.

The key to understanding the source of uncertainty lies in the predictive imputation of observables, for which we require a result from Doob. Doob (1949) established consistency of the Bayesian method when the observations are distributed according to ([2.2](#M0004)). For this result, we require that the model is identifiable, that is Fθ≠Fθ′ whenever *θ* ≠ *θ*′, where Fθ is the cumulative distribution function of fθ⁠. Let us assume that data has yet to be observed, so the missing observations are *Y*1:∞. Following the discussion in Section [1](#qkad005-s0), one can regard ([2.2](#M0004)) as the joint predictive density on the missing population and can estimate the parameter indexing the sampling density as a function of the imputed *Y*1:*N*. An appropriate and intuitive point estimate for the Bayesian is the posterior mean, which we write as

θ¯N=E\[Θ∣Y1:N\].

We now use a secondary result of Doob (1949) to confirm that the prior uncertainty in Θ arises from the predictive uncertainty in *Y*1:∞.

#### Doob, 1949

Theorem 1

Assume Θ is in a linear space with *E*\[|Θ|\] < ∞, and (Θ, *Y*1, *Y*2, …) is distributed according to ([2.1](#M0003)), so Θ ∼ Π. Under identifiability and measurability conditions on Fθ⁠, we have

θ¯N→Θa.s.

For the above result, the key is to rely on θ¯N being a martingale, that is

E\[θ¯N∣Y1:N−1\]=θ¯N−1

almost surely. Doob’s martingale convergence theorem then ensures that θ¯N converges to a limit almost surely. The identifiability condition ensures that the parameter is recoverable from the infinite sample so that the limit of θ¯N is indeed Θ. For Θ in more general metric spaces, consistency results with general notions of posterior expectations are provided in Ghosal and van der Vaart (2017, Theorem 6.8). As an aside, we highlight that Doob (1949) provided a more general result: the Bayesian posterior distribution converges weakly to the Dirac measure *δ*Θ almost surely for Π-almost every Θ as *N* → ∞. The technical details of a more general version of this result can be found in Ghosal and van der Vaart (2017, Theorem 6.9). In the Bayesian nonparametric (BNP) case where Θ is a probability density function, we have a nonparametric extension of the above results (Lijoi et al., 2004).

Returning to the task at hand, we can summarize the above by considering two distinct methods of sampling Θ from the prior Π before seeing any data. The first is to draw Θ ∼ Π directly, which is the opaque view of the inherently random parameter that we are trying to shed light on. The second, which inspires the remainder of our paper, begins with sequentially imputing the unseen observables *Y*1, *Y*2, *Y*3… from the sequence of predictive densities

Y1∼p(⋅),Y2∼p(⋅∣y1),Y3∼p(⋅∣y2,y1),…

until we have the complete information *Y*1:∞ in the limit. Given this random infinite dataset, the limiting point estimate θ¯∞=limN→∞θ¯N⁠, that is the posterior mean computed on the entire dataset, is in fact distributed according to Π. This equivalence highlights the fact that *a priori* uncertainty in Θ is a consequence of the uncertainty in *Y*1:∞, and the function θ¯ provides a means to precisely recover our quantity of interest when all information is made available to us.

Of course, such an interpretation is equally valid *a posteriori*, that is after we have observed *Y*1:*n* = *y*1:*n*. Here, sampling Θ ∼ Π(· | *y*1:*n*) is equivalent to sampling *Y**n*+1:∞ conditional on *y*1:*n* and computing θ¯∞ as if we have observed the infinite dataset, noting that *Y*1:*n* = *y*1:*n* is now fixed. This can be seen by simply substituting the prior *π* in ([2.1](#M0003)), ([2.2](#M0004)) and Theorem 1 with the posterior *π*(· | *y*1:*n*). In conclusion, Doob’s result highlights that the Bayesian seeks to simulate what is needed to pin down the parameter but is missing from reality, that is *Y**n*+1:∞ in the i.i.d. case, and we find this to be a compelling justification for the Bayesian approach.

We now conclude this section with a concrete demonstration of the equivalence between posterior sampling and the forward sampling of *Y**n*+1:∞ through a simple normal model with unknown mean based on an example from Hahn (2015).

Example 1

Let fθ(y)=N(y∣θ,1)⁠, with π(θ)=N(θ∣0,1)⁠. Given an observed dataset *y*1:*n*, the tractable posterior density takes on the form π(θ∣y1:n)=N(θ∣θ¯n,σ¯n2) where

θ¯n=∑i=1nyin+1,σ¯n2=1n+1.

The posterior predictive density then takes on the form p(y∣y1:n)=N(y∣θ¯n,1+σ¯n2)⁠. For observed data, we generated y1:n∼iidfθ(y) for *n* = 10 with *θ* = 2, giving θ¯n=1.84⁠.

We can plot the independent sample paths for the posterior mean, θ¯n+1:N⁠, as we recursively forward sample *Y**n*+1:*N*, where *N* = *n* + 1000 in this example. In Figure 1, we see that the sample paths of θ¯n+i each converge to a random Θ as *i* increases, with the density of θ¯N very close to the analytic posterior. From Doob’s consistency theorem, we know this is exact for *N* → ∞.

### 2.2 The methodological approach

Through Doob’s result in Theorem 1, we have demonstrated the predictive view of Bayesian inference as a means to understand how the posterior uncertainty in Θ arises from the missing information *Y**n*+1:∞. The predictive view of Bayesian inference partitions posterior sampling into two distinct tasks. The first is the simulation of *Y**n*+1:∞ through the sequence of 1-step ahead predictive distributions to assess the uncertainty that arises from the missing observables. The second is the recovery of the parameter of interest Θ from the simulated complete information, which is facilitated by the limiting posterior mean point estimate θ¯∞⁠. The uncertainty in Θ then flows from the uncertainty in *Y**n*+1:∞. Inspired by this, we will now demonstrate the practical importance of this interpretation by introducing a predictive framework for inference built exactly on these two tasks. This framework eliminates the need for the usual likelihood-prior construction of the Bayesian model, and as such generalizes the traditional Bayesian posterior to the martingale posterior.

#### 2.2.1 Sampling the missing data

For the predictive Bayesian, the role of the posterior *π*(*θ* | *y*1:*n*) is to aid in the updating of the predictive density, p(⋅∣y1:N−1)↦p(⋅∣y1:N) after observing *Y**N*, and the likelihood and prior can be viewed as merely intermediate tools to construct the sequence of predictives (Roberts, 1965). To obviate the need of a likelihood-prior specification, our proposal is to specify the sequence of 1-step ahead predictive densities {*p*(· | *y*1:*N*)}*N*≥*n* directly, which implies a joint density through the factorization

p(yn+1:N∣y1:n)=∏i=n+1Np(yi∣y1:i−1).

(2.3)

However, we must take care in our elicitation of {*p*(· | *y*1:*N*)}*N*≥*n* to ensure the existence of the limit *θ*∞. As this is technical, we defer a formal discussion of this choice and the conditions required to Section [3](#qkad005-s2). For now, we point out that a sufficient condition is for the 1-step ahead predictive densities to satisfy a martingale condition similar to that of Doob, with details given in Section [3.2](#qkad005-s2.2). It may seem that constructing this sequence will incur too much complexity, but we will show this is in fact feasible and desirable. One key idea is to utilize a general sequential updating procedure whereby given an observed *Y**N* = *y**N*, we have a direct and tractable iterative update {p(⋅∣y1:N−1),yN}↦p(⋅∣y1:N).

#### 2.2.2 Recovering the quantity of interest

We now discuss the second task: given a sample *Y**n*+1:∞, we require a procedure to recover the quantity of interest. In a traditional parametric Bayesian model, the quantity of interest is usually the unknown parameter *θ* that indexes the sampling density, and as shown by Doob, the limiting posterior mean θ¯∞ serves this purpose. A more general framework is the decision task discussed in Bissiri et al. (2016), where the aim is to minimize a functional of an unknown distribution function *F*0 from which samples *Y*1:*n* are i.i.d.. For some loss function ℓ(*θ*, *y*), the quantity of interest *θ* is now defined as

θ0=argminθ∫ℓ(θ,y)dF0(y).

(2.4)

More details can be found, for example, in Huber (2004) and Bissiri et al. (2016). Typical examples are ℓ(*θ*, *y*) = |*θ* − *y*| for the median, ℓ(*θ*, *y*) = (*θ* − *y*)2 for the mean, and ℓ(θ,y)=−logfθ(y) for the Kullback–Leibler minimizer between some parametric density fθ and the sampling density *f*0. The choice of the negative log-likelihood is also interesting as it allows us to target the parameters of a parametric model without the assumption that the model is well-specified (Bissiri et al., 2016; Walker, 2013). While misspecification under our framework is still an open question, the Bayesian bootstrap has particularly desirable theoretical and practical properties under misspecification (Fong et al., 2019; Lyddon et al., 2018, 2019). We will also consider more general forms of *θ*0, e.g., the density of *F*0.

Working now in the space of probability distributions, the traditional Bayesian approach would be to elicit a prior on *F*, perhaps nonparametric, and derive the posterior Π(d*F* | *y*1:*n*). Here, *F* represents the Bayesian’s subjective belief in the unknown true *F*0. A posterior sample of *θ* is then obtained as follows: draw *F* ∼ Π(d*F* | *y*1:*n*) and compute the *θ* minimizing ∫ℓ(θ,y)dF(y)⁠. For our generalization beyond the likelihood-prior construction, we do not have a posterior mean nor a posterior *F* and thus require an alternative to recover the quantity of interest given a sample of *Y**n*+1:∞ conditioned on *y*1:*n*. Our proposal is to construct the random limiting empirical distribution function

𝟙𝟙F∞(y)=limN→∞1N{∑i=1n1(yi≤y)+∑i=n+1N1(Yi≤y)}

and take *θ* to minimize ∫ℓ(θ,y)dF∞(y)⁠. Here, our *F*∞ takes the place of the posterior draw of *F*, and its existence will rely on the martingale condition as mentioned above. We can write *θ*∞, *θ*(*F*∞) or *θ*(*Y*1:∞) interchangeably for the parameter of interest computed from the completed information. If we specify *p*(· | *y*1:*n*) through the usual likelihood-prior construction, then sampling *F* from the posterior, in fact, yields the same random distribution function as *F*∞ almost surely; this theoretical justification for the limiting empirical distribution function *F*∞ is in [Online Supplementary Material, Appendix C.2](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

### 2.3 The martingale posterior

Our framework for predictive inference is summarized as follows. Suppose we observe *Y*1:*n* i.i.d. from some unknown *F*0 and are interested in the *θ*0 defined by ([2.4](#M0006)). We specify a sequence of predictive densities {*p*(· | *y*1:*n*)}*n*≥0 which satisfies the martingale condition to be discussed in Section [3.2](#qkad005-s2.2) and implies a joint distribution through ([2.3](#M0005)). We then impute an infinite future dataset through

Yn+1∼p(⋅∣y1:n),Yn+2∼p(⋅∣y1:n+1),…,YN∼p(⋅∣y1:N−1)

for *N* → ∞. Given the infinite random dataset *Y**n*+1:∞ and the corresponding empirical distribution function *F*∞, we compute *θ*∞ = *θ*(*F*∞). We designate the distribution of *θ*∞ as the martingale posterior, where we use the notation Π∞ for comparability to traditional Bayes.

#### Martingale posterior

Definition 1

The martingale posterior distribution is defined as

𝟙Π∞(θ∞∈A∣y1:n)=∫1{θ(F∞)∈A}dΠ(F∞∣y1:n),

(2.5)

for measurable set *A*, which is a subset of the parameter space.

Drawing samples of *θ*∞ from the martingale posterior involves repeating the above simulation procedure given above. We refer to this Monte Carlo scheme as predictive resampling, which has strong connections with the Bayesian bootstrap of Rubin (1981), as we will see in Section [2.4](#qkad005-s1.4). In practice, however, we may be unable to simulate *N* → ∞, or the study population may be of finite size *N*. In this case, we can instead impute *Y**n*+1:*N* for finite *N*, giving us the analogous empirical distribution function *F**N* and parameter *θ**N* = *θ*(*F**N*) or *θ*(*Y*1:*N*).

#### Finite martingale posterior

Definition 2

The finite martingale posterior is similarly defined as

𝟙ΠN(θN∈A∣y1:n)=∫1{θ(y1:N)∈A}p(yn+1:N∣y1:n)dyn+1:N.

In the finite form, the role of the two constituent elements, *p*(*y**n*+1:*N* | *y*1:*n*) and *θ*(*y*1:*N*), is even clearer. For infinite populations, we also highlight that the value of *θ**N* varies around *θ*∞, but this may be negligible for sufficiently large *N*. If the population is actually finite and of size *N*, then *θ**N* would be the actual target and thus not an approximation. Finally, we reiterate that the martingale posterior ([2.5](#M0007)) is equivalent to the traditional Bayesian posterior when using ([1.2](#M0002)) as the predictive. A summary of the notation and an illustration of the imputation scheme is provided, respectively, in [Online Supplementary Material, Appendices A and B](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

### 2.4 The Bayesian bootstrap

The resemblance of the martingale posterior to a bootstrap estimator should not have gone unnoticed, as both involve repeated sampling of observables followed by computing estimates from the sampled dataset. The Bayesian bootstrap of Rubin (1981) is often described as the Bayesian version of the frequentist bootstrap. After observing *y*1:*n*, one draws a random distribution function from the posterior through

𝟙w1:n∼Dirichlet(1,…,1),F(y)=∑i=1nwi1(yi≤y).

A posterior sample of the statistic of interest can then be computed as *θ*(*F*). One interpretation of the Dirichlet weights is to generate uncertainty through the randomization of the objective function (Jin et al., 2001; Newton et al., 2020; Newton & Raftery, 1994; Ng & Newton, 2022). Closer to our perspective are the connections to BNP inference, which have been explored in much detail within the literature as it is the non-informative limit of a posterior Dirichlet process (Ghosal & van der Vaart, 2017; Lo, 1987; Muliere & Secchi, 1996). Recent work has exploited the computational advantages of the Bayesian bootstrap for scalable nonparametric inference; see Saarela et al. (2015), Lyddon et al. (2018), Fong et al. (2019), Newton et al. (2020), Knoblauch and Vomfell (2020), and Nie and Ročková (2023).

#### 2.4.1 The empirical predictive

Within the framework of martingale posteriors, the Bayesian bootstrap has a particularly elegant interpretation that follows from the equivalence to the Pólya urn scheme (Blackwell & MacQueen, 1973; Lo, 1988). The Bayesian bootstrap is equivalent to the martingale posterior if we define our sequence of predictive probability distribution functions to be the sequence of empirical distribution functions, that is

𝟙P(Yn+1≤y∣y1:n)=Fn(y)=1n∑i=1n1(yi≤y).

(2.6)

This is easy to see as sampling *Y**n*+1 ∼ *F**n*(*y*) amounts to drawing with replacement 1 of *n* colours with probability 1/*n* from the urn, and updating to *F**n*+1(*y*) is equivalent to reinforcing the urn, that is

𝟙Fn+1(y)=nn+1Fn(y)+1n+11(yn+1≤y).

Continuing on to ∞, the proportions of colours converge in distribution to the Dirichlet distribution. Interestingly, this choice of predictive implies an exchangeable future sequence from the connection to the Dirichlet process. The atomic support of the predictive is however slightly problematic if *F*0 is continuous, as any new observations from *F*0 will be assigned a predictive probability of zero; we will introduce a methodology that remedies this in Section [4](#qkad005-s3). Generalizations to other atomic predictives can, for example, be found in Zabell (1982) and Muliere et al. (2000).

One can consider the empirical distribution function as the simplest nonparametric predictive for i.i.d. data and can thus regard the Bayesian bootstrap as the simplest BNP model. The uncertainty from the Bayesian bootstrap arises not from the random weights, but from the sequence of empirical predictive distributions. We resample with replacement, treating each resampled point as a new observed datum; this fundamental observation is our motivation for the term predictive resampling.

#### 2.4.2 Comparison to the frequentist bootstrap

Throughout this section, we have assumed the existence of an underlying *F*0 from which *Y*1:*n* are i.i.d., which, in turn, implies the existence of an unknown true *θ*0 much like the frequentist. This has some connections to frequentist consistency under our framework, which we discuss in Section [6.3](#qkad005-s5.3). The posterior random variable *θ*∞ then represents our subjective uncertainty in *θ*0 after observing *Y*1:*n* = *y*1:*n*. The Bayesian bootstrap and Efron’s bootstrap (Efron, 1979) are then ideal vessels for the contrasting of Bayesian and frequentist uncertainty. Both methods are nonparametric and begin by constructing the empirical predictive *F**n* as in ([2.6](#M0008)) from the atoms of *y*1:*n* as an estimate of *F*0, and both involve resampling. The key difference lies in how the resampling is carried out.

The frequentist draws a dataset of size *n* i.i.d. from *F**n*, which we write as Y1:n\* with corresponding empirical distribution function Fn\*⁠, and computes θ(Fn\*) as a random sample of the estimator. The Bayesian, on the other hand, draws an infinite future dataset *Y**n*+1:∞ through predictive resampling and computes *θ*(*F*∞) as a random sample of the estimand, where *F*∞ is the limiting empirical distribution function of {*y*1:*n*, *Y**n*+1:∞}, noting again that the Bayesian holds *y*1:*n* fixed. This is summarized in Algorithms 1 and 2. Notably, the specification in both bootstraps are equivalent: it is merely the elicitation of *F**n*(*y*), which entirely characterizes both types of uncertainty.

### 2.5 Related work

There have been many others that shared de Finetti’s view on the emphasis on observables for inference. The work of Dawid (1984, 1992a, 1992b) on prequential statistics, a portmanteau of probability/predictive and sequential, is one such example. In his work, Dawid focuses on the importance of forecasting and introduces a statistical methodology that assigns predictive probabilities and assesses these methods on their agreement with the observed data. In particular, Dawid (1984) recommends eliciting a sequence of 1-step ahead predictive distributions as we do but motivates this by arguing that forecasting is the main statistical task. As pointed out in Section [1](#qkad005-s0), this is in contrast to our case where parameter inference is the main task of interest and the sequence of predictives is mainly a convenient tool to construct the joint predictive on future observations. We will see in Section [3.2](#qkad005-s2.2) that stricter conditions are required on this sequence of predictives for inference. Another strong proponent of the predictive approach is the work of Geisser: he believed that the prediction of observables was of much greater importance than the estimation of parameters, which he described as ‘artificial constructs’ (Geisser, 1975). His emphasis is on the predictive motivated cross-validation (Geisser, 1974; Stone, 1974), which is now popular for Bayesian model evaluation (Gelman et al., 2014; Vehtari & Lampinen, 2002). Works such as Dawid (1985) and Lauritzen (1988) also consider parameters as functions of the infinite sequence of observations using the notion of repetitive structures. Finally, the work of Rubin on both the potential outcomes model (Rubin, 1974) and multiple imputation (Rubin, 2004) highlights the idea of inference via imputation.

An early application of what is essentially finite predictive resampling and martingale posteriors is Bayesian inference for finite populations, first discussed in Roberts (1965) and Ericson (1969) and later by Geisser (1982, 1983). A finite population Bayesian bootstrap is described in Lo (1988), in which a finite Pólya urn is used to simulate from the posterior. The ‘Pólya posterior’ of Ghosh and Meeden (1997) uses the same approach following an admissibility argument. These methods have applications in survey sampling or the interim monitoring of clinical trials (Saville et al., 2014).

There have been recent exciting directions of work that investigate the predictive view of BNP. Fortini et al. (2000) investigate under what conditions parametric models arise from the sequence of predictives using the concept of predictive sufficiency and derive conditions such that the joint distribution is exchangeable. Fortini and Petrone (2012, 2014) discuss the construction of a range of popular exchangeable BNP priors through a sequence of predictive distributions, motivated through a predictive de Finetti’s representation theorem (Fortini & Petrone, 2012, Theorem 2). Berti et al. (2020) then generalize the nonparametric approach to c.i.d. sequences; we will later see that c.i.d. sequences, as introduced in Berti et al. (2004), play a crucial role in our work. However, the previously described methods are mostly constrained to the discrete case. Hahn (2015) and Hahn et al. (2018) construct c.i.d. models through a predictive sequence for univariate density estimation, respectively, utilizing the kernel density estimator and the bivariate copula. Hahn (2015) also discusses the connection of Bayesian uncertainty and prediction with a weaker argument and gives a similar example to our Example 1. Predictive resampling is then used to sample nonparametric densities from a finite martingale posterior; however, Hahn (2015) instead specifies the predictive distribution *P**N* for large *N* and works backwards to find the sequence of predictives. Fortini and Petrone (2020) analyse the predictive recursion algorithm of Newton et al. (1998) and the implied underlying quasi-Bayesian model. In their work, they carry out predictive resampling to simulate from the prior law of the mixing distribution in an example and obtain its asymptotic distribution under the c.i.d. model, that is, an asymptotic approximation to the martingale posterior. An interesting aside is the recent work of Waudby-Smith and Ramdas (2023) which utilizes adaptive betting with martingale conditions for the purpose of constructing frequentist confidence intervals. We aim to unify these related strands of research under a single framework.

## 3 Predictive resampling for martingale posteriors

For the martingale posterior, we now embark on the task of eliciting the general 1-step ahead predictive distributions, with the traditional Bayesian posterior predictive as a special case. For notational convenience, we write the sequence of predictive probability distribution functions estimated after observing *Y*1:*i* = *y*1:*i* as

Pi(y):=P(Yi+1≤y∣y1:i),i∈{1,2,…}

(3.1)

which may have corresponding density functions *p**i*(*y*). The subscript indicates the length of the conditioning sequence, and there may be a *P*0(*y*) as some initial choice. For a general sequence of predictives, where exchangeability no longer necessarily holds, we instead define our joint distribution on *y*1:*N* through this sequence of 1-step ahead predictives and the chain rule as in ([2.3](#M0005)). The Ionescu-Tulcea theorem (Kallenberg, 1997, Theorem 5.17) guarantees the existence of such a joint distribution as we take *N* → ∞, which has been pointed out by works such as Dawid (1984), Fortini and Petrone (2012), and Berti et al. (2020).

Beyond the traditional Bayesian posterior predictive, there is good justification for specifying the model with 1-step ahead predictives, instead of, say *m*-step ahead. It is simple to interpret and estimate a 1-step ahead predictive as the decision-maker’s best estimate of the unknown sampling distribution function *F*0, and methods such as maximum likelihood estimation already do this. Finally, we will see that a 1-step update of the predictive allows for the enforcing of the c.i.d. condition for predictive coherence.

While the prescription of ([3.1](#M0009)) remains a subjective task, we find it to be no more subjective than the selection of a sampling density. There is no longer a need to elicit subjective distributions on parameters which merely index the sampling distribution with no physical meaning, which has been described as ‘intrinsic’ (Dawid, 1985). In nonparametric inference, we also do not need to elicit priors directly on the space of probability distributions, which can be cumbersome. The uncertainty arises simply from the elicitation of ([3.1](#M0009)). It is clear that we can still use external information and subjective judgement not provided by the data *y*1:*n* in this construction.

### 3.1 A practical algorithm for uncertainty

Given the model specification ([3.1](#M0009)), suppose we wish to undertake inference on a statistic of interest *θ*(*F*0), defined through a loss function ℓ(*θ*, *y*) as in ([2.4](#M0006)). We can obtain finite martingale posterior samples through predictive resampling given in Algorithm 3, noting the similarity to the Bayesian bootstrap algorithm.

In summary, we run a forward simulation starting at *P**n*(*y*) by consecutively sampling from the 1-step ahead predictives and updating as we go. For large *N*, we now have a random dataset {*y*1:*n*, *Y**n*+1:*N*} from which we can compute the empirical distribution function *F**N*(*y*) and statistic of interest *θ*(*F**N*). In particular, when the sequence of predictives takes on the form ([1.2](#M0002)), combined with the self-information loss, −log *f**θ*(*y*), is this procedure equivalent to traditional Bayesian inference.

The empirical distribution is atomic, which may be problematic if the object of interest *θ*0 requires the limiting *F*∞ to be continuous, for example, if *θ*0 is the probability density of *F*0 or a tail probability. In this case, we can instead compute *θ*(*P**N*), where *P**N* is the random predictive distribution function conditioned on {*y*1:*n*, *Y**n*+1:*N*}, which would typically be continuous. We can regard *P**N* as the finite approximation to the limiting predictive distribution function *P*∞ := lim*N*→∞*P**N*, which serves the same purpose as the limiting empirical *F*∞ in Section [2.2.2](#qkad005-s1.2.2). In fact, *P*∞ and *F*∞ coincide for traditional Bayesian models, and even for the more general c.i.d. sequence of predictives that we will consider shortly. We discuss this in [Online Supplementary Material, Appendix C](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA), borrowing results from Doob (1949), Berti et al. (2004), and Lijoi et al. (2004).

Some experimental and theoretical guidance for selecting a sufficiently large *N* to estimate *P*∞ is given in Sections [5](#qkad005-s4) and [6](#qkad005-s5). However, it is also interesting to consider a finite population, where the *F*0 of interest is indeed the empirical distribution function of a population of size *N*, as discussed in Sections [2.3](#qkad005-s1.3) and [2.5](#qkad005-s1.5). In this case, truncating predictive resampling at *N* indeed returns the correct uncertainty in any parameter of interest *θ*(*Y*1:*N*) of the finite population.

### 3.2 Predictive coherence and conditionally identically distributed sequences

The notion of coherence in one’s belief on the parameter *θ* is key to the subjective Bayesian, where coherence may be defined in a decision-theoretic sense (Bernardo & Smith, 2009, Chapter 2.3) or through Dutch book arguments (e.g., Heath & Sudderth, 1978). Extensions of coherence to forecasting are given in Lane and Sudderth (1984), Berti et al. (1998), and more examples of coherence in general can be found in Robins and Wasserman (2000), Eaton and Freedman (2004). More recently, the notion of coherence of belief updating was introduced in Bissiri et al. (2016), where a belief update on a statistic of interest *θ* is coherent if the update is equivalent whether computed sequentially with *y*1 followed by *y*2 or with {*y*1, *y*2} in tandem through an additive loss condition. In bypassing the traditional likelihood-prior construction, we must forsake the usual coherence of belief updating and exchangeability. Instead, we specify conditions for a valid martingale posterior entirely in terms of the predictive distribution function, which we term *predictive coherence*.

Suppose we observe *Y*1:*n* i.i.d. from some *F*0 and construct *P**n*(*y*) as in ([3.1](#M0009)). We can then view the predictive machine *P**n*(*y*) as the best estimate of the unknown distribution function *F*0 from which the data arose, incorporating all observed data and any possible subjective knowledge. The first minimal condition is that the sequence of predictive distribution functions *P**n*+1(*y*), *P**n*+2(*y*)… converges to a random distribution function. Secondly, we would ensure that predictive resampling does not introduce any new information or bias, as *P**n* is already our best summary of the observed *y*1:*n*, and the procedure should merely return uncertainty. Formally, we write these conditions, respectively, as follows:

#### Existence

Condition 1

The sequence *P**n*+1(*y*), *P**n*+2(*y*), … converges to a random *P*∞(*y*) almost surely for each y∈R⁠, where *P*∞ is a random probability distribution function.

#### Unbiasedness

Condition 2

The posterior expectation of the random distribution function satisfies

E\[P∞(y)∣y1:n\]=Pn(y)

almost surely for each y∈R⁠.

Under Condition 1, *P*∞ is defined through the sequence of predictives, and we can thus treat *P*∞ directly as the random distribution function without the need for an underlying Bayes’ rule representation. This, in turn, gives us the posterior uncertainty in any statistic *θ*(*P*∞). Condition 2 is stricter and implies that *P**n* is our best estimate of *F*0 and is equal to the posterior mean.

Fortunately, Conditions 1 and 2 are satisfied if the sequence *Y**n*+1, *Y**n*+2, … is *conditionally identically distributed* (c.i.d.), as introduced and studied in Berti et al. (2004). Many useful properties of c.i.d. sequences have been shown in their work, which we now summarize. The sequence *Y**n*+1, *Y**n*+2, … is c.i.d if we have

P(Yi+k≤y∣y1:i)=Pi(y),∀k>0

almost surely for each y∈R⁠. This states that conditional on *y*1:*i*, any future data points will be identically distributed according to the predictive *P**i*. This predictive invariance is particularly natural as a minimal predictive coherence condition and serves as an analogue to de Finetti’s exchangeability assumption in the predictive framework. In fact, as shown in Kallenberg (1988), the c.i.d. condition is a weakening of exchangeability, and Berti et al. (2004) also show that c.i.d. sequences are asymptotically exchangeable, which we state formally in Theorem 3 in Section [6.1](#qkad005-s5.1).

An equivalent formulation of c.i.d. sequences which connects closely to the predictive coherency conditions is that *P**i*(*y*) is a martingale for *i* ∈ {*n* + 1, *n* + 2, …}, that is

E\[Pi(y)∣y1:i−1\]≡∫Pi(y)dPi−1(yi)=Pi−1(y)

(3.2)

almost surely for each y∈R⁠, noting that *P**i* depends on *y**i* as in ([3.1](#M0009)). Relying again on Doob’s martingale convergence theorem (Doob, 1953), the sequence *P**n*(*y*), *P**n*+1(*y*), … converges to *P*∞(*y*) almost surely for each y∈R⁠, and *P*∞ can be shown to be a random probability distribution function (Berti et al., 2004); we state this formally in Theorem 4 in Section [6.1](#qkad005-s5.1). In this case, we also designate the distribution of *P*∞ as the martingale posterior when we do not specify *θ*∞. Condition 2 is then satisfied as the sequence *P**n*+1(*y*), *P**n*+2(*y*), … is uniformly integrable. Furthermore, we are guaranteed the existence of the limiting empirical distribution function *F*∞ as required in Section [2.2.2](#qkad005-s1.2.2), and in fact *F*∞(*y*) = *P*∞(*y*) almost surely so the interchangeability of *θ*(*F*∞) and *θ*(*P*∞) is justified. This equivalence, as well as the convergence of *θ*(*Y*1:*N*) with *N* for a certain class of parameters, is discussed in [Online Supplementary Material, Appendix C.1](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA). Although not explored here, connections of the c.i.d. property to other notions of coherence, such as those given at the start of this subsection, would be interesting to investigate especially given the absence of the prior distribution.

Although the above predictive coherence conditions are for a valid martingale posterior, we still need to specify a sequence of predictive distributions. Clearly, the traditional Bayesian posterior predictive satisfies the above conditions, but in the interest of computational expediency or the desire to bypass the likelihood-prior construction, we may wish to consider more general predictive machines. The remainder of this paper will consider recursive predictive densities using bivariate copulas.

## 4 Recursive predictives with bivariate copulas

In this section, we focus primarily on the elicitation of the sequence of predictives ([3.1](#M0009)) in the continuous case, where *p**i*(*y*) is the density of *P**i*(*y*) in ([3.1](#M0009)). Analogous predictives are derivable for the discrete case, and these are obtained in Berti et al. (2020). In particular, we investigate the prescription of this sequence of predictives through a recursive manner, that is for *i* ∈ {0, 1, …}

pi+1(y)=ψi+1ρ{pi(y),yi+1}

where ψiρ is a sequence of update functions, possibly parameterized by a hyperparameter *ρ*. In this case, we require an initial guess *p*0(*y*) for our recursion, which plays the role of a prior guess on *f*0. A recursive update of this form is not necessary for a martingale posterior, but it allows for simple satisfaction of conditions for predictive coherence, as discussed in Section [3.2](#qkad005-s2.2), and computations for predictive resampling will also be significantly easier. Furthermore, when one is only interested in estimating *p**n*(*y*), recursive updates may have computational advantages as one does not need to explicitly estimate the posterior.

Recursive updates have previously been motivated as a fast alternative to MCMC in Dirichlet process mixture models (DPMM). The predictive recursion algorithm was first introduced by Newton et al. (1998), which estimates the mixing distribution through a recursive update, and its properties have been studied in detail in the literature; see Martin (2021) for a thorough review. One interesting property shown in Fortini and Petrone (2020) is that the sequence of observables in Newton’s algorithm is c.i.d.; however, the computation of the predictive densities is intractable and requires numerical integration, so we will not discuss this method further here. Direct recursive updates for the predictive density were then introduced in Hahn (2015), Hahn et al. (2018), Berti et al. (2020), all of which satisfy the c.i.d. condition. The bivariate copula method of Hahn et al. (2018) is particularly tractable and well motivated, and we will now build on this method in this section.

### 4.1 Bivariate copula update

To satisfy the c.i.d. condition required for predictive coherence, we can extend the martingale condition to hold for the sequence of densities *p**n*, *p**n*+1, … such that for *i* ∈ {*n* + 1, *n* + 2, …}

E\[pi(y)∣y1:i−1\]≡∫pi(y)pi−1(yi)dyi=pi−1(y)

(4.1)

for each y∈R⁠, assuming the expectations exist. We highlight again that *p**i* depends on *y**i* as it is the density of ([3.1](#M0009)). The above is a sufficient condition for ([3.2](#M0010)) to hold, so our sequence is c.i.d. and the existence and unbiasedness conditions are satisfied giving us a valid martingale posterior. In fact, the martingale convergence theorem shows that *p**i*(*y*) → *p*∞(*y*) almost surely for each y∈R⁠, but more assumptions are needed to show that *p*∞ is the density of *P*∞(*y*); we explore this in Theorem 5 in Section [6.1](#qkad005-s5.1).

One particular tractable form of update rule ψiρ that satisfies ([3.2](#M0010)) is the bivariate copula (Nelsen, 2007) update interpretation of Bayesian inference first introduced in Hahn et al. (2018) for univariate data. A bivariate copula is a bivariate cumulative distribution function *C*:\[0, 1\]2 → \[0, 1\] with uniform marginal distributions, and in the cases, we consider it will have a probability density function c:\[0,1\]2→R⁠. The bivariate copula can be regarded as characterizing the dependence between two random variables independent of their marginals, which can be seen through Sklar’s theorem in the bivariate case.

#### Sklar (1959)

Theorem 2

For a bivariate cumulative distribution function *F*(*y*1, *y*2) with continuous marginals *F*1(*y*1), *F*2(*y*2), there exists a unique bivariate copula *C* such that

F(y1,y2)=C{F1(y1),F2(y2)}.

Furthermore, if *F* has a density *f* with marginal densities *f*1, *f*2, we can write

f(y1,y2)=c{F1(y1),F2(y2)}f1(y1)f2(y2)

where *c* is the density of *C*.

This holds for higher dimensions, but we state it for *d* = 2 as this is what we will be working with. From this, we can see that the bivariate copula can model the dependence structure between consecutive predictive densities, and thus we have the following corollary, with the proof given in [Online Supplementary Material, Appendix D.1](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

Corollary 1

The sequence of conditional densities *p*0, *p*1, … satisfies the martingale condition ([4.1](#M0011)) if and only if there exists a unique sequence of bivariate copula densities *c*1, *c*2, … such that

pi+1(y)=ci+1{Pi(y),Pi(yi+1)}pi(y)

(4.2)

for *i* ∈ {0, 1, …} and *P**i* is the distribution function of *p**i*.

In the univariate case, we can thus elicit a c.i.d. model through a sequence of copulas, that is we have ([4.2](#M0012)) as our update function ψi+1ρ⁠. We highlight that *c**i*+1 is the bivariate copula density that models the dependence between {*Y**i*+1, *Y**i*+2} conditioned on *Y*1:*i*. Although the sequence *c**i*+1 can technically depend arbitrarily on *y*1:*i* (and the sample size *i* + 1) without violating the martingale condition, we will later constrain this dependence. As all exchangeable Bayesian models are c.i.d., there exists a unique sequence of copulas which may or may not be tractable that characterize the model (Hahn et al., 2018). This sequence takes on exactly the form

pi+1(y)=∫fθ(y)fθ(yi+1)π(θ∣y1:i)dθpi(y)pi(yi+1)⏟ci+1{Pi(y),Pi(yi+1)}pi(y).

(4.3)

The copula density arises following Theorem 2 as the numerator in ([4.3](#M0013)) is the joint density *p**i*(*y*, *y**i*+1) with marginal densities *p**i*(*y*) and *p**i*(*y**i*+1). Instead of specifying the sampling distribution and prior, we will now consider the specification of the sequence of copulas *c**i* directly. The form for *c**i* inspired by the DPMM is particularly attractive and serves well as the canonical extension of the Bayesian bootstrap predictive to continuous random variables. In the remainder of this section, we will first review the method of Hahn et al. (2018) for univariate density estimation and extend the methodology to include predictive resampling and hyperparameter selection. We then introduce analogous copula updates for more advanced data settings, including multivariate density estimation, regression and classification.

### 4.2 Univariate case

Tractable forms of this sequence of copulas in Bayesian models are investigated in Hahn et al. (2018), which correspond to conjugate priors. The update of particular interest is that of the DPMM (Escobar & West, 1995) of the particular form

fG(y)=∫N(y∣θ,1)dG(θ),G∼DP(a,G0),G0=N(θ∣0,τ−1),

where *a* > 0 is the scalar precision parameter that we set to *a* = 1. The model is nonparametric, making it a strong candidate for a predictive update, but only the copula update for *i* = 0 is tractable. Inspired by this first update step, Hahn et al. (2018) suggest that the general update to compute the density *p**i*(*y*) after observing *y*1:*i* for *i* ∈ {0, …, *n* − 1} takes on the form

pi+1(y)=(1−αi+1)pi(y)+αi+1cρ{Pi(y),Pi(yi+1)}pi(y)Pi+1(y)=(1−αi+1)Pi(y)+αi+1Hρ{Pi(y),Pi(yi+1)}

(4.4)

where *P**i*(*y*) is the distribution function of *p**i*(*y*). Here cρ(u,v) is the bivariate Gaussian copula density and Hρ(u,v) is the conditional Gaussian copula of the forms:

cρ(u,v)=N2{Φ−1(u),Φ−1(v)∣0,1,ρ}N{Φ−1(u)∣0,1}N{Φ−1(v)∣0,1},Hρ(u,v)=Φ{Φ−1(u)−ρΦ−1(v)1−ρ2}

(4.5)

where Φ−1 is the standard inverse normal distribution function and N2 is the standard bivariate density with correlation *ρ* ∈ (0, 1). The role of *ρ* as a bandwidth will be explored shortly. The update ([4.4](#M0014)) is then a mixture of the independent copula density and the Gaussian copula density, and the sequence αi=O(i−1) ensures the update approaches the independent copula as *i* → ∞. Although asymptotic independence is not necessary for the martingale condition, this property holds for Bayesian sequences of copulas (Hahn et al., 2018) and is indeed important for frequentist consistency when estimating *p**n* as we will see in Section [6.3](#qkad005-s5.3). We will see the specific suggested form of *α**i* at the end of this section.

Note the similarity of the update in ([4.4](#M0014)) to the generalized Pólya urn for the Dirichlet process, which for *c* = 1 has the update 𝟙Pi+1(y)=(1−αi+1)Pi(y)+αi+11(yi+1≤y)⁠. We can thus interpret ([4.4](#M0014)) as a smooth generalization of the Bayesian bootstrap update for continuous distributions. One can also interpret ([4.4](#M0014)) as a Bayesian kernel density estimate (KDE) that satisfies the c.i.d. condition, as the regular KDE cannot satisfy this condition (West, 1991). The update can be visualized in Figure 2, where for convenience we write *u**i* = *P**i*(*y*), *v**i* = *P**i*(*y**i*+1). The Gaussian copula kernel cρ(ui,vi)pi(y) is a data-dependent kernel roughly centred at *y**i*+1, as shown in the left. The kernel becomes sharper as *ρ* increases, and we recover the Bayesian bootstrap in the limit of *ρ* → 1 (with *α**i* = 1/*i*). The update is then a mixture of *p**i*(*y*) and the copula kernel, which gives us *p**i*+1(*y*) in the right panel.

The recursive update was first introduced to compute *p**n*(*y*), but properties of the update make it a highly suitable candidate for predictive resampling. Firstly, by Corollary 1, this update is guaranteed to provide a c.i.d. sequence and hence satisfy the existence and unbiasedness conditions. Secondly, the update of the predictive distribution is online and does not require an expensive recomputation of the predictive distribution at each step. Finally, the predictive resampling update is particularly computationally elegant as *y**i*+1 ∼ *P**i*(*y*) implies that Pi(yi+1)∼U\[0,1\]⁠, so all that is required is the simulation of uniform random variables. The forward sampling step then involves simulating Vi∼U\[0,1\] and computing

pi+1(y)=\[1−αi+1+αi+1cρ{Pi(y),Vi}\]pi(y)Pi+1(y)=(1−αi+1)Pi(y)+αi+1Hρ{Pi(y),Vi}

iterated over *i* ∈ {*n*, …, *N*}, which gives us a random *p**N*(*y*) at the end. There is no need to actually sample *Y**i*+1 ∼ *P**i*(*y*), which is possible but is more computationally expensive. In Section [6](#qkad005-s5), we will see that this update form allows easy analysis of the theoretical properties of predictive resampling.

The bandwidth *ρ* controls the smoothness of the density estimate, which we can set in a data-dependent manner, as we show in Section [4.5.2](#qkad005-s3.5.2). On the other hand, the sequence *α**i* is responsible for the uncertainty as we will see in Section [6](#qkad005-s5), so extra care must be taken when eliciting this. Hahn et al. (2018) suggest the form *α**i* = (*i* + 1)−1 inspired from the stick-breaking process of the posterior DP as in the Bayesian bootstrap, which works well for estimating *p**n*(*y*) but we find this performs poorly when predictive resampling, giving too little uncertainty. This was also observed in Fortini and Petrone (2020) in the case of Newton’s recursive method. However, it should be observed that the posterior over the mixing distribution *G* is actually a mixture of DPs, that is

\[G∣θ1:n,y1:n\]∼DP(a+n,aG0+∑i=1nδθia+n),\[θ1:n∣y1:n\]∼π(θ1:n∣y1:n)

where *π*(*θ*1:*n* | *y*1:*n*) is intractable. As shown in [Online Supplementary Material, Appendix E.1.1](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA), we only require the simplifying assumption of π(θ1:n∣y1:n)=∏i=1nG0(θi)⁠, which corresponds to each datum belonging to its own cluster in a similar spirit to the KDE. This then returns us the same copula update as ([4.4](#M0014)) with

αi=(2−1i)1i+1.

(4.6)

Intuitively, the additional mixing over *θ*1:*n* results in the inflated value compared to *α**i* = (*i* + 1)−1. Note this is still O(i−1)⁠, matches with initial update step for *i* = 1, and works much better in practice as it approaches 0 more slowly. We use this sequence for the remainder of the copula methods.

### 4.3 Multivariate case

In this section, we extend the univariate method to multivariate data y∈Rd⁠, allowing us to both learn *p**n*(**y**) recursively and retain the c.i.d. sequence so we can predictively resample to obtain uncertainty. Even without predictive resampling, a general multivariate density estimator *p**n*(**y**) is of interest, as the KDE is known to perform poorly in high dimensions; see Wang and Scott (2019) for a review. Computation for the multivariate DPMM (Escobar & West, 1995; MacEachern, 1994; Neal, 2000) may scale poorly as the number of dimensions grows. Variational inference (VI) is a quicker approximation, as demonstrated in Blei and Jordan (2006), but there is a strong dependence on the optimization procedure, which may impair performance in high dimensions. A copula method for bivariate data is suggested in the appendix of Hahn et al. (2018), but it does not scale well with dimensionality and is not c.i.d.. A recursive method for multivariate density estimation is introduced in Cappello and Walker (2018), but numerical integration on a grid is still required, which scales exponentially with *d*, or a Monte Carlo scheme is required. Fortini and Petrone (2020) propose a multivariate extension of Newton’s recursive method, but it also requires an approximate Monte Carlo scheme to evaluate the predictive density.

Extending the above argument in Corollary 1 to multivariate data is not as straightforward, as we would like to factorize the joint density into *p**i*(**y**, **y***i*+1) = *k*(**y**, **y***i*+1)*p**i*(**y**)*p**i*(**y***i*+1), which does not have the copula interpretation like in the 2-dimensional case. Furthermore, building high-dimensional copulas are a difficult task, and bivariate copulas are good building blocks for higher dimensional dependency (Aas et al., 2009; Bedford & Cooke, 2001; Joe & Xu, 1996).

#### 4.3.1 Factorized kernel

With the above in mind, we now consider the first step update of a multivariate DPMM below

fG(y)=∫∏j=1dN(yj∣θj,1)dG(θ),G∼DP(a,G0),G0(θ)=∏j=1dN(θj∣0,τ−1)

where *y**j* is the *j*th dimension of **y**, and likewise for *θ**j*. Note the factorized normal kernel and independent priors for each *θ**j*. From this, we see that we can factorize p0(y)=∏j=1dp0(yj)⁠. It is shown in [Online Supplementary Material, Appendix E.1.2](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA) that the first update step takes on the form

p1(y)=\[1−α1+α1∏j=1dcρ{P0(yj),P0(y1j)}\]p0(y)

where yij is the *j*th dimension of the *i*th data point. However, naively using this update for *i* > 1 will result in the sequence *p**i*(**y**) no longer satisfying the martingale condition in ([4.1](#M0011)), and we also find that it performs poorly empirically. A simple but key extension allows us to retain the c.i.d. sequence:

pi+1(y)={1−αi+1+αi+1∏j=1dcρ(uij,vij)}pi(y)

(4.7)

where

uij=Pi(yj∣y1:j−1),vij=Pi(yi+1j∣yi+11:j−1).

The input to the bivariate normal copula is now the *conditional* cumulative distribution function at **y** and **y***i*+1 for a particular dimension ordering, and this change ensures many desirable properties. Firstly, we can verify that the martingale condition ([4.1](#M0011)) now holds through a multivariate change of variables from **y***i*+1 to vi1:d⁠, so the c.i.d. condition is satisfied. By marginalizing *y**d*, *y**d*−1, …, *y**k*+1 in descending order, we also have that the marginals for a single ordering of dimensions has the same update

pi+1(y1:k)={1−αi+1+αi+1∏j=1kcρ(uij,vij)}pi(y1:k).

(4.8)

From this, we can update the conditional distribution functions via

ui+1k={(1−αi+1)uik+αi+1Hρ(uik,vik)∏j=1k−1cρ(uij,vij)}pi(y1:k−1)pi+1(y1:k−1)

(4.9)

and likewise for vi+1k⁠. As a result, all terms in the update ([4.7](#M0017)) can be computed tractably, with no need for numerical integration or approximations, allowing us to extend this method to any number of dimensions as computation complexity is linear in *d*. Notably, we must specify an ordering of the dimensions of **y**, which at first may seem undesirable. However, it is not an assumption on dependence, and the only implication is that the subset of ordered marginal distributions continue to satisfy ([4.8](#M0018)), which is a sort of marginal coherence. Interestingly, the form of ([4.8](#M0018)) suggests that *p**i*(*y*1:*k*) depends only on the first *k* dimensions of **y**1:*i*. Practically, we find the dimension ordering makes little difference, and we recommend selecting the ordering such that any conditional or marginal distributions of interest remain tractable. In [Online Supplementary Material, Appendix E.1.3](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA), we provide an extension to the above for mixed-type data.

Predictive resampling again takes on a simple form due to the nature of the update ([4.7](#M0017)). We can imagine drawing each dimension of **Y** ∼ *P**i*(· ) in a sequential nature, that is

\[Y1\]∼Pi(y1),\[Y2∣y1\]∼Pi(y2∣y1),…,\[Yd∣y1:d−1\]∼Pi(yd∣y1:d−1).

(4.10)

Letting Vij denote *P**i*(*Y**j* | *Y*1:*j*−1), we then have that Vij∼iidU\[0,1\] for *j* = {1, …, *d*}, which we can substitute into ([4.7](#M0017)) and ([4.9](#M0019)), similar to the univariate case. Predictive resampling again only requires sampling *d* independent uniform random variables for each forward step and computing the update.

### 4.4 Regression

We now consider extending the copula method and predictive resampling to the regression setting, where we have univariate yi∈R (which can be easily extended to multivariate) with corresponding covariates xi∈X⁠, where, for example, X=Rd⁠. We will later also consider binary regression, where *y**i* ∈ {0, 1}. One assumption is that the covariates are random, where we write {yi,xi}∼iidf0(y,x)⁠, and we are interested in *f*0(*y**i* | **x***i*). We term this the ‘joint method’, as we infer the full joint *f*0(*y**i*, **x***i*) from which the conditional then follows. Examples of this are Müller et al. (1996), Shahbaba and Neal (2009), and Hannah et al. (2011), where the prior on *f*0(*y**i*, **x***i*) is a DPMM. The second type of assumption, which we call the ‘conditional method’, is the more common framework. Here we assume that **x**1:*n* are fixed design points and the randomness arises from the response *y*1:*n*, so we infer a family of conditional densities {fx(y):x∈X}⁠. The most common framework is the additional assumption of yi=g(xi)+ϵi⁠, where ϵi are independent zero-mean noise, and a prior on the mean function *g* is assumed, e.g., a Gaussian process (Rasmussen, 2003). Alternatively, one can elicit a prior on {fx(y):x∈X} directly, for example, with mixture models based on the dependent Dirichlet process (MacEachern, 1999). We recommend Wade (2013), Wade et al. (2014), and Quintana et al. (2022) for thorough reviews.

#### 4.4.1 Joint method

The joint method follows easily from the multivariate: we first estimate the joint predictive density *p**i*+1(*y*, **x**), then compute the conditional *p**i*+1(*y* | **x**) = *p**i*+1(*y*, **x**)/*p**i*+1(**x**). Utilizing ([4.8](#M0018)), we have the tractable update for the conditional density

pi+1(y∣x)=pi(y∣x){1−αi+1+αi+1cρy(qi,ri)∏j=1dcρx(uij,vij)}{1−αi+1+αi+1∏j=1dcρ(uij,vij)}

(4.11)

where

qi=Pi(y∣x),ri=Pi(yi+1∣xi+1)uij=Pi(xj∣x1:j−1),vij=Pi(xi+1j∣xi+11:j−1).

(4.12)

Here, we can have separate bandwidths for *y* and **x**, and even one for each dimension of **x**. The updates for qi+1,ri+1,ui+1j,vi+1j are the same as in ([4.9](#M0019)), and again all terms are tractable. Predictive resampling, in this case, requires simulating both {*Y*, **X**} ∼ *P**i*(*y*, **x**) just like in ([4.10](#M0020)).

#### 4.4.2 Conditional method

When **x** is high-dimensional, it may be cumbersome to model *p**n*(**x**) when we are only interested in the conditional density. The conditional method models *p*(*y* | **x**) directly, and we turn to the dependent Dirichlet process (DDP) and its extensions for inspiration. In particular, consider the general covariate-dependent stick-breaking mixture model

fGx(y)=∫N(y∣θ,1)dGx(θ),Gx=∑k=1∞wk(x)δθk\*

where *w**k*(**x**) follows an **x**-dependent stick-breaking process, and θk\*∼iidN(θ∣0,τ−1)⁠. A full derivation is provided in [Online Supplementary Material, Appendix E.2.2](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA). We can show that the update step of the predictive takes the form

pi+1(y∣x)={1−αi+1(x,xi+1)+αi+1(x,xi+1)cρy(qi,ri)}pi(y∣x)

(4.13)

where α1(x,x′)=∑k=1∞E\[wk(x)wk(x′)\]⁠, *ρ**y* = 1/(1 + *τ*) and *q**i*, *r**i* are as in ([4.12](#M0022)). The term *α*1(**x**, **x**′) is tractable for some choices of the construction of *w**k*(**x**), e.g., the kernel stick-breaking process (Dunson & Park, 2008). Unfortunately, this does not provide guidance on how to generalize to *α**i*(**x**, **x**′). Instead, we turn to the joint copula method in the previous section for inspiration, which can be written as ([4.13](#M0023)) with

αi(x,x′)=αi∏j=1dcρx(ui−1j,vi−1j)1−αi+αi∏j=1dcρx(ui−1j,vi−1j).

This form of *α**i*(**x**, **x**′) can be viewed as a distance measure between **x** and **x**′ that is dependent on *P**n*(**x**) which is updated in parallel. To avoid modelling *P**n*(**x**), we can simplify the above and consider the following as a distance function directly:

αi(x,x′)=αi∏j=1dcρxj{Φ(xj),Φ(x′j)}1−αi+αi∏j=1dcρxj{Φ(xj),Φ(x′j)}

(4.14)

which is equivalent to the joint method but leaving *P**n*(**x**) = *P*0(**x**) without updating, providing us an increase in computational speed. This form requires **x**1:*n* to be standardized for good performance, and we find that specifying independent bandwidths for each dimension in **x** works well. This method is similar to the normalized covariate-dependent weights of Antoniano-Villalobos et al. (2014).

If **x**1:*n* is indeed a subsequence of a deterministic sequence of design points **x**1, **x**2, …, then predictive resampling simply involves selecting **x***i* for *i* > *n* from this sequence and drawing \[*Y**i*+1 | **x***i*+1\] ∼ *P**i*(*y* | **x***i*+1). If **X**1:*n* is actually random and we have chosen the conditional approach simply for convenience, then we can draw the future **X***n*+1:*N* from the sequence of empirical predictives as in the Bayesian bootstrap. We have, however, noticed some numerical sensitivity to this choice of *P**n*(**x**) in the uncertainty in *p**n*(*y* | **x**) for **x** far from the observed dataset; this is illustrated in [Online Supplementary Material, Appendices G.5 and G.6](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA). Once again, conditional on **X***i*+1 = **x***i*+1, we have that Pi(Yi+1∣xi+1)∼U\[0,1\]⁠, so predictive resampling only consists of simulating independent uniform random variables and updating. An example of using the Bayesian bootstrap for the covariates is provided in [Online Supplementary Material, Appendix G.6](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

#### 4.4.3 Classification

For classification, both the joint and conditional approach generalize easily to when *y**i* ∈ {0, 1}. To this end, we can derive the copula update for a beta-Bernoulli mixture. As shown in [Online Supplementary Material, Appendix E.3](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA), this gives

dρy{qi,ri}={1−ρy+ρyqi∧riqiriify=yi+11−ρy+ρyqi−{qi∧(1−ri)}qiriify≠yi+1

where *q**i* = *p**i*(*y* | **x**), *r**i* = *p**i*(*y**i*+1 | **x***i*+1) and *ρ**y* ∈ (0, 1). We can simply replace the bivariate Gaussian copula density cρy(qi,ri) in ([4.11](#M0021)) and ([4.13](#M0023)) with dρy(ui,vi)⁠. One can check that *q**i* is indeed a martingale when predictive resampling, and forward sampling can be done directly as drawing binary *Y**n*+1 from the Bernoulli predictive is straightforward. Unfortunately, we do not have the useful property of Pi(yi+1)∼U\[0,1\] in the discrete case, so predictive resampling beyond the Bayesian bootstrap for **X***n*+1:*N* is computationally expensive at O(N2)⁠, or approximation via a grid is required. The Bayesian bootstrap for **X***n*+1:*N* is still feasible as we only need to compute *p**N*(*y* | **x**) at the observed **x**1:*n*. An example of this method is provided in [Online Supplementary Material, Appendix G.5](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

### 4.5 Practical considerations

In this section, we discuss some practical considerations. Further details, such as those regarding sampling and optimization, are given in [Online Supplementary Material, Appendix F](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

#### 4.5.1 Initial density

For the copula methods, we require an initial guess *p*0(**y**) to begin our recursive updates, which can contain prior information. As it is a statement on observables, it is easier to elicit than a traditional Bayesian prior. In practice, we recommend standardizing each variable in the data y1:nj to have mean 0 and variance 1 and using the default initialization N(yj∣0,1) for each dimension in an empirical Bayes fashion. For discrete variables, a suitable default choice is the uniform distribution over the classes. Finally, in the regression case, we can include prior information on the regression function, e.g., p0(y∣x)=N(y∣βTx,1)⁠. However, p0(y∣x)=N(y∣0,1) tends to work well as a default choice.

#### 4.5.2 Hyperparameters

As we recommend the fixed form of *α**i* in ([4.6](#M0016)), the only hyperparameter in the copula update is the constant *ρ* which parameterizes the bivariate normal copula in ([4.5](#M0015)). While Hahn et al. (2018) suggest a default choice for *ρ*, we prefer a data-driven approach. Fortunately, there is an obvious method to select *ρ* using the prequential log score of Dawid (1984), that is to maximize ∑i=1nlogpi−1(yi) for density estimation or ∑i=1nlogpi−1(yi∣xi) for regression, which is related to a cross-validation metric (Fong & Holmes, 2020; Gneiting & Raftery, 2007). This fits nicely into our simulative framework, as *ρ* is selected on how well the sequence of predictives forecasts consecutive data points, which then informs us on the future predictives for predictive resampling. We can also specify a separate *ρ**j* for each dimension, which corresponds to differing length scales for the update from each conditional distribution. For optimization, gradients with respect to *ρ* can be computed quickly using automatic differentiation.

#### 4.5.3 Permutations

Due to our relaxation of exchangeability in Section [3.2](#qkad005-s2.2), one downside to the copula update and c.i.d. sequences, in general, is the dependence of *p**n* on the permutation of *y*1:*n* when there is no natural ordering of the data. For permutation invariance, we can average *p**n* and the corresponding prequential log-likelihood over *M* random permutations of *y*1:*n*. We find in practice that *M* = 10 is sufficient, which is computationally feasible for moderate *n* due to the speed of the copula update, and the method is also parallelizable over permutations. For predictive resampling, we then begin with the permutation averaged *p**n* and forward sample with the copula update. From asymptotic exchangeability in Theorem 3 in Section [6.1](#qkad005-s5.1), averaging over permutations is not required for forward sampling provided *N* is chosen to be sufficiently large. Theoretical properties of permutation averaging are explored in Tokdar et al. (2009), Dixit and Martin (2019), which we do not consider here.

#### 4.5.4 Computational complexity

For computing *p**n*(**y**) in the multivariate copula method, there is an overhead of first computing vij for *j* ∈ {1, …, *d*}, *i* ∈ {0, …, *n* − 1} using ([4.9](#M0019)), which requires O(n2d) operations, followed by O(nd) operations to compute *p**n*(**y**) at a single **y** (which is then parallelizable). After computing *p**n*(**y**), predictive resampling *N* future observables requires O(Nd) for each sample of *p**N*(**y**); this is fully parallelizable across test points and posterior samples. Interestingly, we first compute *p**n*(**y**) and only predictively resample after if uncertainty is desired, allowing for large computational savings if we are only interested in prediction. The regression methods have a similar computational cost.

## 5 Illustrations

In this section, we demonstrate the martingale posteriors induced by the copula methods of the previous section. Code for all experiments is available online at [https://github.com/edfong/MP](https://github.com/edfong/MP). We will demonstrate the copula method on examples where *θ*0 is the density itself or the loss function induces a simple parameter, e.g., quantiles. However, any *θ*0 of interest (as in Section [2.2.2](#qkad005-s1.2.2)) can technically be computed directly from the density or from *y*1:*n* and samples of *Y**n*+1:∞, although this may require a high-dimensional grid or relatively expensive sampling. As a result, for cases with complex loss functions that do not rely on the smoothness of *F*∞ (e.g., a parametric log-likelihood), we recommend the Bayesian bootstrap instead as a computationally efficient predictive resampling approach. For examples regarding the Bayesian bootstrap, we refer the reader to the references in Section [2.4](#qkad005-s1.4), and we qualitatively compare the Bayesian bootstrap and the copula methods in Section [7](#qkad005-s6).

For all examples, we follow the recommendations of Section [4.5](#qkad005-s3.5) for *P*0 and averaging over permutations. We will demonstrate the monitoring of convergence to *P*∞, but we set *N* = *n* + 5000 as a standard default for the number of forward samples, where *n* is the size of the dataset. All copula examples are implemented in JAX (Frostig et al., 2018), which is a Python package popular in the machine learning community. JAX is ideal for our copula updates: its just-in-time compilation facilitates a dramatic speed-up for our iterative updates especially on a GPU, and its efficient automatic differentiation allows for quick hyperparameter selection. Note that the first execution of code induces an overhead compilation time of between 10–20 s for all examples. We carry out all copula experiments on an Azure NC6 Virtual Machine, which has a one-half Tesla K80 GPU card. The copula methods consist of many parallel simple computations on a matrix of density values, which is very suitable for a GPU, unlike traditional MCMC. The DPMM with MCMC examples are implemented in the dirichletprocess package (Ross & Markwick, 2018), which utilizes Gibbs sampling. Other benchmarks are implemented in sklearn (Pedregosa et al., 2011). Unless otherwise stated, default hyperparameter values are set for baselines. As the baseline packages are designed for CPU usage, we run them on a 2.6 GHz 6-Core Intel Core i7-8850H CPU. Further details can be found in [Online Supplementary Material, Appendix G.2](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

### 5.1 Density estimation

#### 5.1.1 Univariate Gaussian mixture model

We begin by demonstrating the validity of the martingale posterior uncertainty returned from predictive resampling by comparing to a traditional DPMM in a simulated example, where the true density is known. We also discuss the monitoring of convergence of predictive resampling. For the data, we simulate *n* = 50 and *n* = 200 samples from a Gaussian mixture model:

f0(y)=0.8N(y∣−2,1)+0.2N(y∣2,1).

For all plots, we compute the copula predictive *p**n*(*y*) on an even grid of size 160. Figures 3 and 4 show the martingale posterior density using the copula method for *n* = 50 and *n* = 200, respectively, compared to the traditional DPMM of Escobar and West (1995) with MCMC. We draw *B* = 1000 samples for both methods. We see that the resulting uncertainty and posterior means are comparable between the copula and DPMM, and the uncertainty decreases as *n* increases. The true density is largely contained within the 95% credible intervals.

For predictive resampling with the copula method, we judge convergence by considering the *L*1 distance between the forward sampled *p**N* and initial *p**n*. This is demonstrated in Figure 5 for a single forward sample for *n* = 50. On the left, we have a numerical estimate of ‖pN−pn‖1 which converges to a constant, and likewise for ‖PN−Pn‖1 on the right, where ‖⋅‖1 is the *L*1 norm and is computed on the grid. We see in this example that *N* = *n* + 5000 is sufficiently large for *p**N* to approximate *p*∞. When we are not plotting on a grid and instead predicting over some test set, we may instead monitor

1ntest∑i=1ntest|pN(yi)−pn(yi)|.

Optimization of the prequential log-likelihood gives us the optimal hyperparameter *ρ* = 0.77 and 0.78 for *n* = 50 and 200, respectively. The prequential log-likelihood is returned easily from the copula method, allowing for easy hyperparameter selection. However, computing the marginal likelihood for the DPMM is non-trivial, and thus setting the hyperparameters of the priors in a data-driven way, that is empirical Bayes, remains a difficult task. Here, we select the DPMM hyperparameters to match the smoothness of the posterior mean of the copula method for comparability of the uncertainty.

#### 5.1.2 Univariate galaxy dataset

We now demonstrate the martingale posterior sampling of a parameter of interest that requires a smooth density, through predictive resampling and the computation of *θ*(*P**N*). We analyse the classic ‘galaxy’ dataset (Roeder, 1990), thereby extending the example of Hahn et al. (2018) to the predictive resampling framework. The dataset consists of *n* = 82 velocity measurements of galaxies in the Corona Borealis region. For all plots, we compute *p*(*y*) on an even grid of size 200, and unnormalize after the copula method so that the scale of *y* is in km/s.

Figure 6 compares predictive resampling with the copula method for *B* = 1000 posterior samples of *p**N*, where the selected bandwidth is *ρ* = 0.93. The bandwidth for KDE was computed through 10-fold cross-validation, and DPMM hyperparameters are set to the suggested values in West (1991). The 95% credible intervals and posterior mean of the copula approach are comparable with that of the DPMM. Excluding compilation times, the optimization for *ρ* and computation of *p**n*(*y*) on the grid of size 200 took 0.5 s, and predictive resampling took 2 s. In comparison, DPMM with MCMC took 25 s for the same number of samples (*B* = 1000), where the samples are not independent; the plots for MCMC are thus produced with *B* = 2000. Given this random density, we can also compute the statistics of interest *θ* directly from the grid of density values. Martingale posterior samples of the number of modes and 10% quantiles of the random density are shown in Figure 7, with comparison to the DPMM. Here the copula method tends to prefer 4 modes, whereas the DPMM prefers 5.

#### 5.1.3 Bivariate air quality dataset

We demonstrate the martingale posterior for bivariate data using the method of Section [4.3.1](#qkad005-s3.3.1), which has large computational gains over posterior sampling with DPMM when the density is of interest, where the latter is expensive due to dimensionality. For this, we look at the ‘airquality’ dataset (Chambers, 2018) from DPpackage. The dataset consists of daily ozone and solar radiation measurements in New York, with *n* = 111 completed data points. For all plots, we compute *p**n*(**y**) on a grid of size 25 × 25.

We fit the multivariate copula method of Section [4.3.1](#qkad005-s3.3.1) with one bandwidth per dimension, and optimizing the prequential log-likelihood returns *ρ* = \[0.47, 0.82\]. Predictive resampling *B* = 1000 martingale posterior samples returns us the martingale posterior mean and standard deviation of the bivariate density as shown in Figure 8. Again excluding compilation times, the optimization for *ρ* and computation of *p**n*(*y*) on the grid of size 625 took 1 s, and predictive resampling took 10 s in total. For comparison, the DPMM with MCMC required 4 min for the same number of samples. Further details and comparisons to the DPMM are given in [Online Supplementary Material, Appendix G.4](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

Figure 9 plots a martingale posterior sample of the density, with the corresponding *L*1 distance convergence plot. We see that *N* = 5000 is again sufficient, which suggests a dimension independent convergence rate of *P**N* → *P*∞. This is justified in the theory in Section [6](#qkad005-s5).

#### 5.1.4 Multivariate UCI datasets

In this section, we demonstrate the multivariate copula method of Section [4.3.1](#qkad005-s3.3.1) as a highly effective density estimator compared to the usual DPMM, as we do not need to deal with the posterior sampling or integration over high-dimensional parameters. We demonstrate on multivariate datasets from the UCI Machine Learning Repository (Asuncion & Newman, 2007). To prevent misleadingly high-density values, we remove non-numerical variables and one variable from any pairs with Pearson correlation coefficient greater than 0.98 (e.g., see Tang et al., 2012). We compare to the KDE, DPMM and multivariate Gaussian and evaluate the methods with a 50-50 test-train split and average the test log-likelihoods over 10 random splits.

For the copula method, we use a single value of *ρ* for all dimensions for a fair comparison to the KDE. We find that having distinct *ρ*1:*d* slightly improves predictive performance at the cost of higher optimization times. For the KDE, we use a single scalar bandwidth set through 10-fold cross-validation. For the DPMM, we set the Gaussian kernel to have diagonal covariance matrices and use VI (Blei & Jordan, 2006). Using a full covariance matrix kernel is unreliable likely due to local optima for VI, and MCMC is too computationally expensive for large *d*. For the multivariate Gaussian, we use the empirical mean and covariance.

As shown in Table 1, the performance is significantly better on test data for these datasets. The better performance than the KDE is likely due to the regularizing effect of *p*0(**y**), which is important here as *n* is only of moderate size. The DPMM (VI) likely performs poorly as the diagonal covariance cannot capture dependent structure, and the number of variational parameters is still high so optimization is difficult. We provide a more detailed analysis of the degradation in performance with the dimensionality of the DPMM with VI in [Online Supplementary Material, Appendix G.7](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA), where the copula method remains robust to dimensionality.

Overall, the run-times for the copula method, KDE and DPMM (VI) are similar, all of which are orders of magnitude faster than the DPMM with MCMC. For a single train-test split, the slowest example of the above (Breast cancer) for the copula method required less than 4 s in total to optimize *ρ*, while computing the overhead vij and predicting on the test data required less than 100ms. For the same example, the KDE and DPMM (VI) required around 1.5 and 6 s respectively.

### 5.2 Regression and classification

#### 5.2.1 Regression in LIDAR dataset

We now demonstrate the joint copula regression method of Section [4.4.1](#qkad005-s3.4.1) on a non-linear heteroscedastic regression example, where the copula method performs well off-the-shelf. We use the LIDAR dataset from Wasserman (2006), which consists of *n* = 221 observations of the distance travelled by the light and the log ratio of intensity of the measured light from the two lasers; the latter is the dependent variable. For the plots below, we evaluate the conditional density on a *y*, *x* grid of 200 × 40 points.

For the copula method, we optimize the prequential conditional log-likelihood over the *M* = 10 permutations and get *ρ**y* = 0.90, *ρ**x* = 0.83. The *predictive* mean and 95% central interval of *p**n*(*y* | *x*) are shown in Figure 10, compared to the DPMM, and we observe that the copula methods handle the nonlinearity better. The optimization, fitting and prediction on the grid took under 4 s for the copula method, compared to 5 min for the DPMM with MCMC for the same number of samples.

In Figure 11, we see martingale posterior samples of *p**N*(*y* | *x* = 0) for the copula method compared to the DPMM. For reference, predictive resampling the *B* = 1000 martingale posterior samples on the *y* grid for a single *x* took under 3 s. One can see in Figure 11 that there is more posterior uncertainty in the density *p**N*(*y* | *x* = 0) for the copula methods, as the DPMM has a simpler mean function (weighted sum of linear). Convergence of the conditional density under predictive resampling is now dependent on the value of *x*. Figure 13b shows the *L*1 distances as before for *x* = 0; however, we find that more forward samples are needed for *x* far from the data. Figure 12 then shows martingale posterior samples of *p**N*(*y* | *x* = −3) where *x* is far from the data, and we see that both the copula and DPMM methods have larger uncertainty as expected. However, predictive resampling for the conditional copula method of Section [4.4.2](#qkad005-s3.4.2) does not always demonstrate this desirable behaviour for outlying *x*; the joint and conditional methods are compared in [Online Supplementary Material, Appendix G.6](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA) and this undesirable behaviour is also noted in [Online Supplementary Material, Appendix G.5](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

One may also be interested in the uncertainty in a point estimate for the function which we write as *θ**x*, in this case, the conditional median. In Figure 13a, we plot the martingale posterior mean and 95% credible interval of the conditional median of *P**N*(*y* | *x*), where we see the uncertainty increasing with *x* . Here we predictively resample on a *y*, *x* grid of size 40 × 40 and compute the median numerically; this took 12 s for *B* = 1000 samples.

#### 5.2.2 Multivariate covariates in UCI datasets

We now demonstrate the conditional copula method for prediction in the regression and classification setting with multivariate covariates, which is of particular interest to the machine learning community. For high-dimensional covariates, the conditional copula method performs better than the joint method, both in terms of computational speed and test log-likelihood. This is likely due to the dominance of estimating *P**n*(**x**) in high dimensions, which disrupts the estimate of *P**n*(*y* | **x**).

Similar to the multivariate density estimation, we demonstrate the regression and classification conditional copula methods on UCI datasets with scalar *y* and multivariate **x**. Again, we evaluate the methods with 10 random 50-50 test-train splits and evaluate the average test conditional log-likelihoods. We convert categorical variables into dummy variables and report the preprocessed covariate dimensionality in Table 2. We compare to Bayesian linear regression and Gaussian processes (GP) with a single length scale RBF kernel as baselines for regression, and similarly to logistic regression and GPs with the logistic link and Laplace approximation for classification. We use the Laplace approximation as it is available off-the-shelf in sklearn, and we found that independent kernel length scales (ARD) performed worse due to overfitting given *n* is moderate. For the conditional copula method, we have distinct bandwidths *ρ*1:*d* for each covariate, which we optimize through the prequential log-likelihood over *M* = 10 permutations.

In Table 2, we see the test log-likelihoods, where the copula method is competitive with the GP, though, in general, we find that the GP provides a better estimate for the mean function for regression. Again, optimization took the most time due to the *d* bandwidths, taking on average 30 s per fold for the slowest example (‘Statlog’). The time for actual fitting and prediction on the test set was under 120 ms per fold for all examples. The GP on the slowest examples required around 20 s per fold for the marginal likelihood optimizations, but computation time scales as O(n3)⁠.

## 6 Theory

In this section, we provide a theoretical analysis of the martingale posteriors and predictive resampling using the copula update introduced in Section [4](#qkad005-s3). We utilize the theory of c.i.d. sequences from the works of Berti et al. (2004, 2013). We then show frequentist consistency (with little *n*) under relatively weak conditions for the multivariate copula update by extending the proof of Hahn et al. (2018), and we discuss its implications. All proofs are deferred to [Online Supplementary Material, Appendix D](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA).

### 6.1 Martingale posteriors for copula density estimation

We first analyse the properties under predictive resampling of the multivariate copula recursive update for the martingale posterior. We write *P**i*(**y**) as the joint cumulative distribution function of the density *p**i*(**y**) with update ([4.7](#M0017)), and consider predictive resampling starting at *p**n*(**y**) such that **Y***i*+1 ∼ *P**i*(**y**) for *i* = *n*, *n* + 1…, *N*. As before, *n* corresponds to the number of observed data points, whereas *N* − *n* corresponds to the number of forward samples drawn from predictive resampling. The first two results follow directly from the c.i.d. property of the sequence.

#### Berti et al. (2004, Theorem 2.5)

Theorem 3

The sequence **Y***N*+1, **Y***N*+2, … is asymptotically exchangeable, that is

(YN+1,YN+2,…)→d(Z1,Z2,…)

for *N* → ∞, where (**Z**1, **Z**2, …) is exchangeable.

The above justifies that we may not need to average over permutations for sufficiently large *N* when predictive resampling.

As mentioned in Section [3.2](#qkad005-s2.2), we would like *P**N*(**y**) → *P*∞(**y**) at each y∈Rd⁠, which indeed holds for predictive resampling here from the c.i.d. sequence:

#### Berti et al., 2004, Lemmas 2.1, 2.4

Theorem 4

There exists a random probability measure *P*∞ such that *P**N* converges weakly to *P*∞ almost surely.

Specifically for the univariate case of the copula update above, we can strengthen this to convergence in total variation, which also implies that the limiting predictive *P*∞ is continuous, following from an interesting result in Berti et al. (2013).

Theorem 5

For y∈R⁠, suppose the sequence of probability measures *P**N* has density function *p**N*(*y*) and cumulative distribution function *P**N*(*y*) satisfying the updates ([4.4](#M0014)). Let us assume that the initial *P**n*(*y*) is continuous and its density satisfies

∫Kpn2(y)dy<∞

for all *K*, where *K* is a compact subset of R with finite Lebesgue measure. For the sequence

αi=(2−1i)1i+1,

let us assume further that ρ<1/3⁠. We then have

- *P*∞ is absolutely continuous with respect to the Lebesgue measure almost surely, with density *p*∞.
- *P**N* converges in total variation to *P*∞ almost surely, that is

  limN→∞∫|pN(y)−p∞(y)|dy=0a.s.

The assumptions hold if *p**n*(*y*) is continuous. From this, we are justified in using *p**N*(*y*) as an approximate sample of the martingale posterior *p*∞(*y*). We conjecture that the choice of ρ<1/3 can be relaxed, and empirically it seems the case. Furthermore, this restriction on *ρ* is not needed if *α**i* = (*i* + 1)−1. Unfortunately, we have been unable to extend Theorem 5 to the multivariate copula update, as the update for *P*(*y**j* | *y*1:*j*−1) is not as easy to bound. We also conjecture that the *L*1 convergence holds true in the multivariate case, and again the empirical results suggest so.

We can also quantify to some degree the convergence rate to *P*∞ as we predictively resample. We have the following result from a variant of the Azuma-Hoeffding inequality from McDiarmid (1998).

Proposition 1

For *M* > *N* and any ϵ≥0⁠, the cumulative distribution function *P**N*(**y**) of the density in ([4.7](#M0017)) satisfies

supyP(|PM(y)−PN(y)|≥ϵ)≤2exp(−ϵ22ϵαN+13+12∑i=N+1Mαi2).

Taking the limit (superior) as *M* → ∞ of the above gives insight into the quality of the approximation of *P*∞ when we truncate the predictive resampling at *P**N*. For our choice of *α**i* from ([4.6](#M0016)), we have ∑i=N+1∞αi2=O(N−1)⁠, so the limiting probability of a difference greater than ϵ decreases roughly at rate exp(−ϵ2cN) for some constant *c*. Notably, this rate is independent from the dimensionality *d* and instead depends only on the sequence *α**i*. Furthermore, we have some notion of posterior contraction in Proposition 1 if we instead consider *N* as the number of observed data points and *M* as the number of forward samples.

### 6.2 Martingale posteriors for conditional copula regression

For the regression case, where y∈R⁠, x∈Rd⁠, we analyse the update given in ([4.13](#M0023)) and ([4.14](#M0024)). Assuming we have observed *y*1:*n*, **x**1:*n*, we draw the sequence **X***n*+1:∞ from the Bayesian bootstrap with **x**1:*n*. While this is no longer the traditional c.i.d. setup, we still have that *P**N*(*y* | **x**) is a martingale under predictive resampling, so we have that *P**N*(*y* | **x**) converges pointwise for each **x** almost surely. Fortunately, Berti et al. (2006, Theorem 2.2) assure that the martingale posterior *P*∞(*y* | **x**) exists.

Theorem 6

For each x∈Rd⁠, there exists a random probability measure *P*∞(· | **x**) such that *P**N*(· | **x**) converges weakly to *P*∞(· | **x**) almost surely.

We also have the appropriate extension to Proposition 1 below.

Proposition 2

For *M* > *N* and any ϵ≥0⁠, the cumulative distribution function *P**N*(*y* | **x**) of the density in ([4.13](#M0023)) satisfies

supyP(|PM(y∣x)−PN(y∣x)|≥ϵ)≤2exp(−ϵ24ϵCαN+13+2C2∑i=N+1Mαi2)

for each x∈Rd⁠, where *C* depends only on *ρ* and **x**.

It can be shown that *C* increases as **x** moves from the origin. Assuming *x*1:*n* is standardized, this implies that the number of forward samples needed for convergence may increase as **x** shifts away from the data. The above results can also be easily extended to the classification scenario.

### 6.3 Frequentist consistency of copula density estimation

To simulate from the martingale posterior given **Y**1:*n*, we start with the density *p**n* computed from ([4.7](#M0017)), so we would like to verify that it is indeed an appropriate predictive density. In this section, we thus concern ourselves with the frequentist notion of consistency, that is we look at the properties of the density estimate *p**n* assuming **Y**1:*n* is i.i.d. from some probability distribution with density function *f*0 as we take *n* → ∞. It should be noted that this is distinct from the Doob-type asymptotics of predictive resampling in the previous sections where we take *N* → ∞.

The frequentist consistency of the univariate copula method was first discussed in Hahn et al. (2018) based on the ‘almost supermartingale’ of Robbins and Siegmund (1971). We will now extend the result to the multivariate copula method, of which the univariate method is a special case. The full proof can be found in [Online Supplementary Material, Appendix D.6](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA). Instead of the Kullback–Leibler divergence, we work with the squared Hellinger distance between probability density functions *p*1 and *p*2 on y∈Rd⁠, defined as H2(p1,p2):=1−∫p1(y)p2(y)dy⁠. We then have the main result.

Theorem 7

For Y1:n∼iidf0⁠, suppose the sequence of densities *p**n*(**y**) satisfies the updates in ([4.7](#M0017)). Assume that *ρ* ∈ (0, 1), *α**i* = *a*(*i* + 1)−1 where *a* < 2/5, and there exists *B* < ∞ such that *f*0(**y**)/*p*0(**y**) ≤ *B* for all y∈Rd⁠. We then have that *p**n* is Hellinger consistent at *f*0, that is

limn→∞H2(pn,f0)=0a.s.

Intuitively, the update ([4.7](#M0017)) can be regarded as a stochastic gradient descent in the space of probability density functions, where *α**i*+1 is the step-size. As is standard in stochastic optimization (Kushner & Yin, 2003), consistency of the copula method relies delicately on the decay of the sequence *α**i*, which ensures we approach the independent copula at the correct rate. A similar condition is, for example, discussed in Tokdar et al. (2009) for Newton’s algorithm. On the one hand, we require ∑i=1∞αi=∞ to ensure that the initialization *p*0 is forgotten. On the other hand, we require the sequence *α**i* to decay sufficiently quickly to 0, that is ∑i=1∞αi2<∞⁠, for information to accumulate correctly. The requirement on *a* also ensures the information in later terms decay properly. Notably, the condition on *a* < 2/5 is different to the suggestion for predictive resampling, so a different choice of *α**n* may be more suitable when consistency is of primary interest. The second assumption is a regularity condition on the tails of the initial *p*0 being heavier than *f*0, which motivates a heavy-tailed initial density as also suggested by Hahn et al. (2018). Interestingly, the bounded condition on *f*0/*p*0 is the only requirement on *f*0 for consistency, which follows from the nonparametric update. However, unlike the KDE there are no conditions on the bandwidth *ρ*, which likely follows from the data dependence of the copula kernel.

There are a number of unanswered questions when compared to the consistency of traditional Bayes. The first is whether the martingale posterior converges weakly to the Dirac measure at *F*0, as we have only shown Hellinger consistency of the posterior mean measure of *P*∞. We believe this is likely to be positive, as there is a notion of posterior contraction as in Proposition 1. A related inquiry is the rate of convergence of *p**n*, or the martingale posterior on *p*∞, to the true *f*0. The second and more ambitious question is whether the above approach provides a general method to prove consistency for other copula models. For the multivariate copula method, we only require the weak tail condition on *f*0, but the proof relies heavily on the nonparametric nature of the update. It is still unclear what the conditions would be if the copula sequence corresponded to a parametric Bayesian model, such as the examples given in Hahn et al. (2018). In the absence of the prior under the predictive view, a question of interest is whether an analogue to the Kullback–Leibler property of the traditional Bayesian prior (e.g., Ghosal & van der Vaart, 2017, Definition 6.15) exists, which would highlight a predictive notion of model misspecification.

## 7 Discussion

We see that Bayesian uncertainty, at its core, is concerned with the missing observations required to know any statistic of interest precisely. In the i.i.d. case, this is *Y**n*+1:∞, and our task is to obtain the joint distribution *p*(*y**n*+1:∞ | *y*1:*n*), which is simplified through the factorization into a sequence of 1-step ahead predictive densities. One open question is whether there are more general methods to elicit this joint beyond the likelihood-prior construction and the prequential factorization. For the more general data setting, the Bayesian would be tasked with eliciting *p*(*y*mis | *y*obs), where the missing observations *y*mis would be specific to the setting and statistic of interest. We highlight that *y*mis must be sufficiently large to compute the statistic precisely, unlike in multiple imputation (Rubin, 2004) where the imputed data is often finite and for computational convenience. For future work, identifying *y*mis and extending the methodology in more complex data settings such as time series or hierarchical data is of primary interest.

In terms of practical methodology, it is worth comparing when one would prefer to use the Bayesian bootstrap versus the copula methods. When the data is high-dimensional but a low-dimensional statistic is of interest, the copula methods may not be suitable, as computing the density on a grid or sampling the data directly is required. Fortunately, the Bayesian bootstrap shines in this setting. On the other hand, the discreteness of the Bayesian bootstrap makes it unsuitable for when smoothness is required, for example, when the density is directly of interest, or in regression where we rely on smoothness with *x*. In these settings, the copula methods are highly suitable. Together, the predictive framework allows us to cover a wide variety of settings with practical advantages over the traditional Bayesian approach.

We believe our framework offers an interesting insight into the interplay between Bayesian and frequentist approaches. As we have seen through the lens of the Bayesian bootstrap, Bayesians and frequentists are concerned with *Y**n*+1:∞ and *Y*1:*n*, respectively. Analysis of the frequentist asymptotic properties of martingale posteriors also offers new challenges, as we must work with the predictive distribution directly, and it is unclear if the methods used in our paper generalize to other copula models. For generalizations of our martingale posterior framework, imputing aspects of the population instead of the entire population directly may also help bridge the gap between Bayesian and frequentist methods. In the hierarchical example in Section [1](#qkad005-s0), we can in fact treat *θ**i* as the mean of population *i* from which we observe a single sample *y**i*. We would thus be imputing the means of observation populations (i.e., the random effects) instead of the entire population of observables directly. This interpretation would align well with our philosophy of only imputing what one would need to carry out the statistical task.

## Acknowledgments

The authors are grateful for the detailed comments of three referees and the Associate Editor on the previous version of the paper. The authors also thank Sahra Ghalebikesabi, Brieuc Lehmann, Geoff Nicholls, George Nicholson and Judith Rousseau for their helpful comments.

## Supplementary material

[Supplementary material](https://oup.silverchair-cdn.com/oup/backfile/Content_public/Journal/jrsssb/85/5/10.1093_jrsssb_qkad005/2/qkad005_supplementary_data.pdf?Expires=1798062289&Signature=GsQfUUZj5L0qK6Cu29t3UHuQi~F821fSqJ75HJbcx6AKkUJ~qo0AW8O3RUPoWUbi9CVUtnqZ3f3meoDqEGphqg2yU-Gu1szJQSSK0LIVoN~hJUzH07MEomu5KsrWg367ODd~MCW7vbLO0tSdhd7hYNebJE7~KqN5X0aNLPlaLhfIQr1ACg-j5dKiZOahLuUKlY2QqjB1QW4mtNy5zMmUQfEwkZQdJSiAAmZnWOUpydLMqHY7MhOFBO6mm2XwxX6iY43FDMPKjm-3hMdhRB28G-ty6nkYwYU5-7SgCRYdHVmPJI6ThmTEiflV7vwbtrusfjEhVaoaci1~a0Ub6wAXgw__&Key-Pair-Id=APKAIE5G5CRDK6RD3PGA) is available at *Journal of the Royal Statistical Society: Series B* online.

## Funding

E.F. was funded by The Alan Turing Institute Doctoral Studentship under the EPSRC grant EP/N510129/1. C.H. is supported by The Alan Turing Institute, the Health Data Research, UK, the Li Ka Shing Foundation, the Medical Research Council, and the U.K. Engineering and Physical Sciences Research Council.

## Data availability

The data underlying this article are available in the UCI Machine Learning Repository (Asuncion & Newman, 2007), at \[[https://archive.ics.uci.edu/ml](https://archive.ics.uci.edu/ml)\]. The other datasets were derived from sources in the public domain:

- ‘galaxy’ from the MASS package (Roeder, 1990) \[[https://stat.ethz.ch/R-manual/R-devel/library/MASS/html/galaxies.html](https://stat.ethz.ch/R-manual/R-devel/library/MASS/html/galaxies.html)\]
- ‘airquality’ from the DPpackage (Chambers, 2018) \[[https://rdrr.io/cran/DPpackage/](https://rdrr.io/cran/DPpackage/)\]
- ‘LIDAR’ from the book (Wasserman, 2006) \[[https://www.stat.cmu.edu/˜larry/all-of-nonpar/=data/lidar.dat](https://www.stat.cmu.edu/˜larry/all-of-nonpar/=data/lidar.dat)\]