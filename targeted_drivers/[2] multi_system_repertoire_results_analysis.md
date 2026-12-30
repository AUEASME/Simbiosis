## Main conclusion

This broad default Q2 run shows that **multi-system carriage is overwhelmingly determined by the starting repertoire, not by new systems being assembled during the run**. The model readily maintains multiple intact systems when they are present initially, but mutation, duplication and recombination mostly generate lineage-level variation rather than increasing the number of distinct intact systems carried by each host.

## Key results

- **Infection established successfully:** 192 runs, **99.48% fixation**, mean final prevalence **98.87%**.
- **Multi-system carriage persisted at the starting level:**
  - Mean intact modules per host: **2.003**
  - Mean distinct intact systems per host: **1.988**
  - Mean multi-system host fraction: **66.25%**
  - Runs containing any multi-system host: **73.96%**
- **Starting toxin–antitoxin pairs strongly controlled the outcome:**
  - Starting with **1 pair**: 1.003 distinct systems/host, only **0.33%** multi-system hosts
  - Starting with **2 pairs**: 1.986 distinct systems/host, **98.44%** multi-system hosts
  - Starting with **3 pairs**: 2.973 distinct systems/host, **100%** multi-system hosts
- **Extra copies did not become extra systems.** Starting with 1 versus 2 module copies gave almost identical outcomes:
  - Distinct systems/host: **1.979 vs 1.996**
  - Multi-system hosts: **66.67% vs 65.84%**
- **Mutation increased sequence diversity, not system multiplicity.** Raising mutation from `0` to `0.001` increased final distinct toxin variants from **2.14 to 3.76**, but distinct systems per host stayed essentially unchanged (**2.000 vs 1.975**) and multi-system host fraction did not increase (**66.7% vs 65.8%**).
- **Duplication and recombination generated many events but little change in host-level multiplicity:**
  - Duplication `0` vs `0.001`: mean duplication events **0 vs 100.6**, but distinct systems/host **1.981 vs 1.995** and multi-system hosts **65.7% vs 66.8%**.
  - Recombination `0` vs `0.001`: mean recombination events **0 vs 48**, yet distinct systems/host **2.005 vs 1.970** and multi-system hosts **66.8% vs 65.7%**.
- **Metabolic cost had little effect** at `0` vs `0.02`: multi-system hosts remained **65.7% vs 66.8%**. This is partly because the default grid has **zero deletion, CI-loss and antitoxin-loss rates**, so there is no mechanism for hosts to shed systems once present.
- **All extant modules were functional and intact:** rescue-only, orphan-toxin, pseudogene, deletion and CI-loss counts were all zero; mean module activity was **1.0**.
- Although runs registered an average of **1,821 intact modules across lineage history**, final per-host carriage remained around **2 modules/system-equivalents**; many lineage changes did not become stably represented as additional distinct systems in individual hosts.

## Interpretation for Q2

The data support a clear distinction between **sequence/repertoire variation** and **host-level multi-system coexistence**:

1. Multiple distinct systems can be maintained easily if they are already present.
2. Mutation and recombination generate toxin variants and lineage diversity, but at the rates tested they do not substantially create additional stable multi-system carriers.
3. Gene duplication increases copy number/events but does not necessarily create new distinct TA systems.
4. Testing whether multiple systems can arise and persist without selection will require enabling the loss/turnover axes—especially module deletion, CI loss, antitoxin loss, and perhaps post-fixation observation—so that selection has something to act against and persistence is not guaranteed by the absence of deletion.
