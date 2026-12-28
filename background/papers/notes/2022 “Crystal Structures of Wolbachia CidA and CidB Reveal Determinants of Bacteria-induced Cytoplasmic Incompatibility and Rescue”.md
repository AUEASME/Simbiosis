## Abstract

The molecular mechanisms of incompatibility patterns "remain elusive." This project used X-ray crystallography and AlphaFold to analyze CI factors. Modifying these factors with interface residues from other variants allows them to bind with those other variants, supporting the TA model of CI. Sequence divergence in these proteins affects their pairwise interactions and results in complex CI patterns.

## Introduction

_Wolbachia_ can distort host sex ratios, somehow, but CI is their main method of perpetuation. Reproductive isolation of infected populations is caused by bidirectional incompatibility resulting from multiple strains.

It has been proposed that _Wolbachia_ modifies sperm during spermatogenesis, and rescue occurs in the infected egg. The _cifA_ and _cifB_ genes that cause this are coevolving, and have diverged into five different clades (I - V). _Wolbachia_-specific _cif_ genes are called _cid_.

## Results

CidA<sup><em>w</em>Mel</sup> is largely composed of alpha-helices, though some sections are disordered and cannot be modelled, dividing the protein into an N-terminal domain and a C-terminal domain. The C domain folds into a twisted set of six HEAT repeats (motif that mediates protein-protein interactions).

AlphaFold-Multimer supplemented with 200ns molecular dynamics simulations found the most stable binding conformation between CidA and CidB. Many hydrogen bonds and salt bridges split between three binding interfaces are predicted to maintain this conformation. Interface III involves the aforementioned HEAT repeats.

Chimeric _cif_ proteins can weakly bind with the cognates they were built from, apparently. _Sometimes_ these chimeras could even bind with constituent cognates at comparable levels to the original variants, but this only seemed to be the case for one trial. This probably results in the inconsistent rates of CI seen in other works?

Uncharged residues on certain binding interfaces may also cause reduced binding between non-cognate toxin-antidote pairs. Residues with "charge complementarity" may prevent the formation of the salt bridges seen holding toxins and antidotes together in the MD simulations.
