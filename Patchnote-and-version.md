# Version 1

The aim of this version is to enable Vlasiator to run with different velocity grids in Multipop, but without VAMR as they will not yet be linked.

##  vlasovsolver/arch_dt.cpp:

In void **reduce_vlasov_dt** there was an issue with the computation of dt if more than 1 population where put in the code and some of them were with 1 block somewhere:

_const Real* blockParams = blockContainer→getParameters(popID);_

modified to

_const Real* blockParams = blockContainer→getParameters();_


## vlasovsolver/vlasovmover.cpp:

There was a bug when we where using more than one population but it was abble to appear only if the two population where different in the velocity space resolution. This was breaking in the acceleration process.

The thing is that before we were adjusting the velocity blocks only for the cells that need to be accelerated in a more than one step process (i.e. at least 2 subcycles), so that means not all the cells. And when we adjust the cells, the first step is to update its velocity block information. And then we share this information between neighbouring spatial cells. BUT if the neighbour cells are not in the cells that need to do a two step process, it is not updated, and if we have 2 species with different velocity grids, the shared value will be the one of the old species. Meaning that we share false and out of bound information.

So instead of having in **calculateAcceleration**:

_  if (step < (globalMaxSubcycles - 1)) {_
_      adjustVelocityBlocks(mpiGrid, acceleratedCells, false, popID);_
_  }_

we removed it and we moved in the second calculateAcceleration

_ adjustVelocityBlocks(mpiGrid, cells, true, popID);_

in the Subcycles loop.

The problem with this is that updating all the cells takes up a lot of computational time, so we need to do it in a smarter way.