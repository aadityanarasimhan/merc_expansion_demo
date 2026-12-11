# Fastsimcoal

The provided file [fastsimcoal.html](fastsimcoal.html) is an html document containing details (est and tpl files) for all the tested models. 

## A brief description of the notebook:

This notebook describes the analysis of several demographic scenarios of the colonization of Western Europe by Mercurialis annua after the last glacial maximum. 

We analyzed two sets of populations : Tel-Aviv, Rhodes-Island, lausanne, Oxford and Tel-Aviv, Rhodes-Island, Prague and Kassel

Scenarios consider that the Lausanne or Prague population originated from a founder event from Tel-Aviv (ie Tel-Aviv is the assumed glacial refigium) or Rhodes-Ilsand (ie Greece is considered to be the refugium,  and the Tel-viv population comes from colonization from Greece). Then the Oxofrd and Kassel population are created via a founder event from the Lausanne and Prague, respectively.

All scenarios assumed a bottleneck at the moment of colonization, folowed by population growth towards present

Half the scenarios consider migration between populations
Half the scenarios consider folded site frequency spectra, and the other half unfolded site frequency spectra computed using Mercurialis huetti as an outgroup

We enforce a NFND_min > n_sampled (hard floor in [PARAMETERS]) condition and N_min >> NFND_max (guarantees r > 0) to avoid some parameters to reach infinity or populations dying out.

