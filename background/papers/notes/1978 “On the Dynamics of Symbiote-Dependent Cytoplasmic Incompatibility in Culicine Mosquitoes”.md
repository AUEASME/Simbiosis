## Abstract

> Equilibrium prevalence rates are also predicted.

What is an equilibrium prevalence rate?

> It is pointed out that an incompatibility between carrier males and noncarrier females allows the maintenance of detrimental, i.e., parasitic, infectious agents within a population by maternal inheritance alone.

## Introduction

**Cytoplasmic incompatibility**: "a functional incompatibility between a cytoplasmic milieu (mainly maternally inherited) and some introduced (thus typically of male origin) chromosomal or extra-chromosomal factor"

Cytoplasmic incompatibility in mosquitoes is caused by **_Wolbachia_** agents. #Wolbachia is not thought to transfer vertically in nature (so it is totally dependent on hereditary transmission). _Wolbachia_ blurs the line between parasite and organelle, living _within_ host cells.

> The major contribution to our understanding of the dynamics of such systems has been made by Caspari and Watson in theoretical studies on cytoplasmic sterility in mosquitoes ([Caspari and Watson, 1959](https://doi.org/10.1111/j.1558-5646.1959.tb03045.x)).

May be worth a read.

> The most important of these are: (1) the recognition that incompatibility among _C. pipiens_ #mosquitoes is due to the presence of rickettsial agents, _Wolbachia pipientis_, within certain cells of the hosts (Yen and Barr, 1973); (2) the discovery that, in reciprocal crosses between infected and uninfected strains, it is only the uninfected female × infected male cross which is incompatible (Yen and Barr, 1973); and (3) the recognition that males may lose their incompatibility with increasing age (Singh et al., 1976; Subbarao et al., 1977).

## The Cytoplasmic Incompatibility Phenomenon in _Culex pipiens_

Most mosquitoes are infected with _Wolbachia_, which is mostly found in the cytoplasm of gonadal tissue. It is "reasonable" to assume a spermatocyte might happen to inherit no _Wolbachia_ from the cell that divided to form it.

> …it appears that most mature ova produced by infected females do contain large numbers of the symbiotes. In males, on the other hand, although most early spermatocytes of infected individuals contain _Wolbachia_, the symbiotes appear to be absent from the mature spermatids. It is probable that the _Wolbachia_ are lost by a sorting-out process early in spermiogenesis…

Good to know! Need to add that to our simulations.

The mechanism by which _Wolbachia_ is lost is unknown. Older males may also just be "partially incompatible." Perhaps the density of _Wolbachia_ decreases through successive cell divisions. Perhaps the sperm reproduce faster than _Wolbachia_ does?

Crosses between mosquitoes of different populations may be incompatible even if both parents are infected. Different "strains" of _Wolbachia_ have arisen in different populations.

## Model for the Maintenance of _Wolbachia pipientis_

Parameters of the quantitative analysis of the vertical transmission model include:

1. _B<sub>a</sub>_: The prevalence rate of _W. pipientis_ infections within a mating population of adult _C. pipiens_ mosquitoes, similar among male and females, and high in the wild.
2. _d_ (originally _r_): Maternal vertical transmission rate (the proportion infected among the ova produced by infected females), high in the wild.
3. _w_: Paternal gamete "affection" rate (the proportion affected among sperm produced by infected males). It is thought that mature sperm do not actually carry _Wolbachia_, but that the "crucial factor" in the incompatibility is whether or not a spermatid was infected up to a certain stage in its maturation.
4. _α_: Relative fertility rate (the relative number of successful zygotes produced by an infected individual as compared to an uninfected individual).
5. _β_: Relative survival rate (from hatching to reproductive maturity of infected as compared with uninfected individuals).

$B_aα$ = $(1 - B_a + B_aα)$, where $B_a$ is the proportion of the females in a population which are infected. The proportion of ova which carry the agent can be calculated by $B_aαd$ = $(1 - B_a + B_aα)$. $d$ can be replaced by $w$ to make the same calculation for sperm "affected" at the critical stage.

The proportion infected among all viable progeny can be defined as:

$$
\frac{B_aαd(1 - B_a + B_aα)}{B_aαd(1 - B_a + B_aα) + (1 - B_a + B_aα - B_aαw)(1 - B_a + B_aα - B_aαd)}
$$

$B'_a$, the prevalence rate among adults of the next ($F_1$) generation, can be defined by the following formula (note the addition of $\beta$, the differential survival between infected and uninfected individuals):

$$
B'_a = \frac{\beta B_aαd(1 - B_a + B_aα)}{\beta B_aαd(1 - B_a + B_aα) + (1 - B_a + B_aα - B_aαw)(1 - B_a + B_aα - B_aαd)}
$$

## Implications for the Dynamics of Cytoplasmic Incompatibility

Values of $\alpha = 1$, $\beta = 1$, $d = 0.9$, and $w = 0.5$ result in a stable equilibrium prevalence rate of $B_a = 0.85$. Below $B_a = 0.26$, the prevalence rate decreases towards zero.

Certain values can result in a maintained population of agents that have a limited detrimental effect upon their hosts ($\alpha \beta < 1$).

## Discussion

Limiting $d = 1$ and $w = 1$ may not be correct, due to the loss of incompatibility in older infected males.

> The maternal rate _d_ may be only slightly less than unity, e.g., 0.999, but the paternal rate _w_ is probably appreciably less than this.

> …selection against uninfected females is dependent upon the frequency of infected males in the population.
