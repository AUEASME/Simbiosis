## Abstract

Bacteria commonly contain "addiction" gene complexes that code for both a **toxin** and **antitoxin**. Cells carrying these remain healthy, but segregational loss in daughter cells can cause death. TA complexes can spread on plasmids. For these complexes to evolve, at least one half must offer a direct advantage in some environment encountered by the plasmid. Non-transitive "rock-paper-scissors" dynamics are a feature of intragenomic conflict mediated by TA complexes.

## 1. Introduction

Toxins typically have longer half-lives than their own antitoxins. TA complexes definitely have a metabolic cost for the host cell, so it is a question how they evolved in the first place.

Some research has concluded that plasmid-level competition will not select for TA complexes unless they also carry alleles that benefit the host, and therefore, TA complexes are probably artefacts of gene transfer.

> We show that, given the local establishment of a plasmid-borne antitoxin gene, the full addiction complex can evolve under local competition, but that this remains unstable with respect to host resistance (i.e. chromosomal #TA-systems) against the toxin.

## 2. Model and Results

The dynamics of wild-type hosts, where the starting population of plasmid-free hosts is $N_f$, the density of plasmids that do not carry a toxin or antitoxin is $n_i$, the probability of a cell lineage losing a plasmid at cell division is $s$, the cost of the plasmid on the host is $x$, the population growth is logistic ($a - \mu N$, where $a$ is the _per capita_ growth rate, $\mu$ is the density-dependent death rate, and $N$ is the population size), and the rate of horizontal transfer of plasmids through conjugation is $\beta$, can be defined by:

$$
\frac{\mathrm{d}n_\mathrm{F}}{\mathrm{d}t} = n_\mathrm{F}(a - \mu N - \beta n_\mathrm{I}) + asn_\mathrm{I}
$$

$$
\frac{\mathrm{d}n_\mathrm{I}}{\mathrm{d}t} = n_\mathrm{I}(a(1 - s) - \mu N + \beta n_\mathrm{F} - x)
$$

> …if the rate of horizontal transfer outweighs the costs borne by the plasmid (in terms of the cost of the plasmid carriage $x$ and the overall rate of segregational loss $as$), a plasmid will be able to invade.

Beneficial plasmids can invade without conjugation.

### (a) Full addition complex

$c$ denotes the metabolic cost of the TA complex on the host. The plasmid is lost through segregation at rate $as$, at which point the antitoxin degrades quickly, leaving only the toxin. $r$ ($0 \leq r \leq 1$) denotes the scale of replacement following cell death due to the toxin (PSK). If $r = 1$, the replacement for a dead cell will always be addicted (local replacement), if $r = 0$, the dead cell is replaced by a random member of the population proportional to the frequency of that cell type in the population (global replacement). In this model, cells cannot be infected by null _and_ TA plasmids.

As long as $r > \frac{c}{as}$, the addiction plasmid will outcompete and be immune to invasion from null plasmids. High-segregation rates and low cost of addiction will favor the evolution of a TA complex. _as_ rates are _very_ low.

### (b) Separating the complex

> …the evolution of TA systems represents a 'chicken-egg' paradox: without the antitoxin, the toxin cannot evolve, but the antitoxin has no use in a context lacking the toxin. We therefore now assume that the complex is made up of two separable genes…

> …either the T or A gene alone must offer a direct advantage in some but not all of the environments encountered by an evolving plasmid population, thus breaking the deadlock between two individually costly genes.

An antitoxin gene might confer antibiotic or bacteriocin resistance to the cell hosting the plasmid. The antitoxin _must_ confer some benefit in order to outcompete the null plasmid.

> Plasmids that encode resistance determinants in response to a locally present toxin may then co-opt expression of the toxin, permitting the TA encoding plasmid to invade benign environments lacking resistance…

### (c) Host resistance to the toxin

Transposition from plasmid to chromosome may allow a host cell to become naturally immune to the toxin, as has been observed in some bacteria carrying the TA system chromosomally. These individuals would be able to survive losing the plasmid through segregation.

### (d) Numerical simulation of full dynamics

> These non-transitive interactions are closely akin to three-strain models of bacteriocin production in bacteria, where killer (TA), resistant (antitoxin only) and sensitive (neither) can cycle and potentially coexist in spatially structured populations.

A bacteriocin, according to Barnby-Smith 1992, is a compound that has bactericidal effects against a limited range of bacteria closely related to the producer. Bacteria must evolve these to dominate in their own niches, then others will evolve resistances to them to remain competitive, and finally a third population will acquire both for their own safety. The toxin, therefore, is likely the egg, no?

Addiction complexes are unstable on long time-scales.

### (e) Co-infection and segregational partitioning

Under equal partitioning, if a cell has two distinct plasmids, each daughter cell get one of them. If a cell has a TA plasmid and a null plasmid, for example, the daughter cell with only the null plasmid will die, as it still carries some of the toxin.

But then how does the plasmid proliferate? How often do plasmids get replicated? _How_ do they get replicated?

## 3. Discussion

> …a key way that these costs can be mitigated is if, once a cell dies as a result of the complex, it is more likely to be replaced by a cell carrying the same complex.

In an "anti-toxin first" scenario, as this paper proposes, a TA system can evolve when the A gene provides some _environmental_ advantage to the host, such as resistance to a toxin produced by a competitor. The T gene is then "recruited" to extend the local advantage of the partner A gene.

A "toxin-first" route may also be possible, if we assume the toxin is _not_ harmful in all contexts. Some compounds may be toxic in some environments, but beneficial in others.

> …conditionally expressed proteins that transport nitrogenous compounds when preferred sources of nitrogen are limiting can be both adaptive and either deleterious or lethal depending on the environment. In a nitrogen-limiting environment in which amino acids may be prevalent, an amino acid transporter is adaptive. However, in the same environment with toxic amino acid analogues, expression of the transporter may be deleterious or lethal. Similarly, transporters can suppress the effects of mutations in biosynthetic pathways, being adaptive when the essential metabolite cannot be made, but deleterious when a toxic analogue is also present. In both cases, toxicity is an environment-dependent side-effect of an otherwise adaptive trait.

Both scenarios rely on environmental heterogeneity.

> …plasmid-carried TA complexes have been found to be associated with microbial public good production (secreted proteins), and can be viewed as a mechanism to enforce costly cooperative behaviors.

While A genes can be absorbed into the host chromosome, if that gene confers an additional cost, it will likely be lost once segregation leads to sufficient decline of the TA plasmid population.
