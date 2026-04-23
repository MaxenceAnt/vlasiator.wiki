# Version 1

The aim of this version is to enable Vlasiator to run with different velocity grids in Multipop, but without VAMR as they will not yet be linked.

##  vlasovsolver/arch_dt.cpp:

In void **reduce_vlasov_dt** there was an issue with the computation of dt if more than 1 population where put in the code and some of them were with 1 block somewhere:

      const Real* blockParams = blockContainer→getParameters(popID);

modified to

      const Real* blockParams = blockContainer→getParameters();


## vlasovsolver/vlasovmover.cpp:

There was a bug when we where using more than one population but it was abble to appear only if the two population where different in the velocity space resolution. This was breaking in the acceleration process.

The thing is that before we were adjusting the velocity blocks only for the cells that need to be accelerated in a more than one step process (i.e. at least 2 subcycles), so that means not all the cells. And when we adjust the cells, the first step is to update its velocity block information. And then we share this information between neighbouring spatial cells. BUT if the neighbour cells are not in the cells that need to do a two step process, it is not updated, and if we have 2 species with different velocity grids, the shared value will be the one of the old species. Meaning that we share false and out of bound information.

So instead of having in **calculateAcceleration**:

      if (step < (globalMaxSubcycles - 1)) {
            adjustVelocityBlocks(mpiGrid, acceleratedCells, false, popID);
      }

we removed it and we moved in the second **calculateAcceleration**

      adjustVelocityBlocks(mpiGrid, cells, true, popID);

in the Subcycles loop.

The problem with this is that updating all the cells takes up a lot of computational time, so we need to do it in a smarter way.

# Version 2

## particle_species.h:

We have added in the struct Species the parameters :

      int RefinementLevel;                      /**< The level of refinement of this vmesh with 0 the coarsest velocity grid */
      int MaxRefinementLevel;                   /**< The maximum level of refinement of the velocity grid of this population */
      Real minValueRefinementShift;             /**< The ratio in minValue between velocitygrid level */

These parameters help to determine the level of refinement of this grid (**RefinementLevel**), the maximum level of the Vamr for this population (**MaxRefinementLevel**), and the ratio of the threshold between two grids (**minValueRefinementShift**).

## particle_species.cpp:

These new parameters have also been added to the line.

      name {other.name}, charge {other.charge}, mass {other.mass}, sparseMinValue {other.sparseMinValue}, velocityMesh {other.velocityMesh}, RefinementLevel {other.RefinementLevel}, MaxRefinementLevel {other.MaxRefinementLevel}, minValueRefinementShift {other.minValueRefinementShift}

## parameters.h:

A new boolean (**activateVamr**) has been added to indicate whether or not the velocity mesh refinement is activated. This is a new input in the .cfg file named **activate_vamr**.

	static bool activateVamr;                /*!< If true, the velocity mesh refinement is activated.*/

## parameters.cpp:

We have added the initialisation and reading of this new boolean, which is initialised as false (i.e. without AMR) if nothing is specified.

	bool P::activateVamr = false;
	RP::add("activate_vamr","Activate the velocity mesh refinement. If true, it is activated and some more inputs are needed. ", false);
	RP::get("activate_vamr", P::activateVamr);

## object_wrapper.cpp:

We have added 2 new inputs that can be modified in the .cfg file under [<population>_vspace] (**vamr_refinement_level** and **vamr_minValue**). We have also modified the definition of the unused parameter **max_refinement_level**, which can actually be removed.

     RP::add(pop + "_vspace.max_refinement_level","Old maximum allowed mesh refinement level.", 1);
     RP::add(pop + "_vspace.vamr_refinement_level","New maximum allowed mesh refinement level.", 0);
     RP::add(pop + "_vspace.vamr_minValue","MinValue ratio between vamr grids.", 1);

We have added the creation of new species for each velocity grid in **getPopulationParameters** only if the vamr is activated:

     if(P::activateVamr) {
     const int nbpop = getObjectWrapper().particleSpecies.size();
     int k =0;
     for(unsigned int j =0; j < nbpop; j++) {
       species::Species& species=getObjectWrapper().particleSpecies[j+k];
       vmesh::MeshParameters& vMesh=vmesh::getMeshWrapper()->velocityMeshesCreation->at(j+k);      
       const std::string& pop = species.name;
       RP::get(pop + "_vspace.vamr_refinement_level",  species.MaxRefinementLevel);
       species.velocityMesh=j+k;
       if ( species.MaxRefinementLevel > 0) {
	 species.RefinementLevel=0;
	 for (int l=0; l< species.MaxRefinementLevel; ++l) {
	   species::Species newSpecies;
	   vmesh::MeshParameters newVMesh;
     	 
	   newSpecies.name = newVMesh.name = pop; // + std::to_string(j+1); Put only in the output files
	   newSpecies.velocityMesh = j+k+1;
	   getObjectWrapper().particleSpecies.insert(getObjectWrapper().particleSpecies.begin()+j+k+1, newSpecies);
	   vmesh::getMeshWrapper()->velocityMeshesCreation->insert(vmesh::getMeshWrapper()->velocityMeshesCreation->begin() +j+k+1,newVMesh);

	   species::Species& species2=getObjectWrapper().particleSpecies[j+k+1];
	   vmesh::MeshParameters& vMesh2=vmesh::getMeshWrapper()->velocityMeshesCreation->at(j+k+1);
	 
	   species2.RefinementLevel=l+1;
	   species2.MaxRefinementLevel= species.MaxRefinementLevel;
	   
	   k+=1;
	 }
       }else {
	 species.MaxRefinementLevel=0;
	 species.RefinementLevel=0;
       }
     }
    }

The velocity length has been modified to a power of two depending on the level of refinement of the grid (2^R with R=0 for the coarsest grid). The minValue is also modified according to the grid's level of refinement and the new input parameter **vamr_minValue**.

    RP::get(pop + "_vspace.vamr_minValue",species.minValueRefinementShift);
    if(P::activateVamr && species.RefinementLevel>0) {
	vMesh.gridLength[0] *= (1u << species.RefinementLevel);
	vMesh.gridLength[1] *= (1u << species.RefinementLevel);
	vMesh.gridLength[2] *= (1u << species.RefinementLevel);
	species.sparseMinValue *= std::pow(species.minValueRefinementShift, species.RefinementLevel);
    }

The result of all these modifications is that several species will have the same name and be arranged consecutively in **getObjectWrapper()**.

## iowrite.cpp:

As the different grid levels have the same name, the input needs to be modified to provide information for each grid:

	string popName      = getObjectWrapper().particleSpecies[popID].name;
	if (P::activateVamr) {
    	   popName += std::to_string(getObjectWrapper().particleSpecies[popID].RefinementLevel);
 	}

If the vamr is activated, the output will be named populationR.

## datareduction/datareducer.cpp:

For the same reason we modify each :

	const std::string& pop = species.name;

by

	std::string pop = species.name;
 	if (P::activateVamr) {
   	 pop += std::to_string(species.RefinementLevel);
  	}

## datareduction/datareductionoperator.cpp

For the same reason we modify each :

	popName = getObjectWrapper().particleSpecies[popID].name;

by

	popName = getObjectWrapper().particleSpecies[popID].name;
        if (P::activateVamr) {
          popName += std::to_string(getObjectWrapper().particleSpecies[popID].RefinementLevel);
        }

## spatial_cells/velocity_block_container.h

We have added a new parameter **refined** which is defined for every cell (as data is). It is a boolean that is true if the cell is refined (i.e. this point in velocity space also exists at the level R+1) and false if it is not. Several parts have been modified to initialise this parameter, and 4 new functions have been added to extract it:

      ARCH_HOSTDEV uint8_t* getRefined();
      ARCH_HOSTDEV const uint8_t* getRefined() const;
      ARCH_HOSTDEV uint8_t* getRefined(const vmesh::LocalID blockLID);
      ARCH_HOSTDEV const uint8_t* getRefined(const vmesh::LocalID blockLID) const;


## spatial_cells/spatial_cell_cpu.hpp 

We have added 4 new functions to extract the **refined** parameter:

	uint8_t* get_refined(const uint popID);
	const uint8_t* get_refined(const uint popID) const;
	uint8_t* get_refined(const vmesh::LocalID& blockLID,const uint popID);
	const uint8_t* get_refined(const vmesh::LocalID& blockLID,const uint popID) const;

## spatial_cells/spatial_cell_cpu.cpp:

We have added a MPI communication for the parameter **refined** in **get_mpi_datatype**.

	if ((SpatialCell::mpi_transfer_type & Transfer::VEL_BLOCK_REFINED) !=0) {
             displacements.push_back((uint8_t*) get_refined(activePopID) - (uint8_t*) this);
             block_lengths.push_back(sizeof(uint8_t) * WID3 * populations[activePopID].blockContainer->size());
          }

## spatial_cells/spatial_cell_wrapper.cpp:

We have added the parameter **VEL_BLOCK_REFINED** for this MPI communication:

	static const uint64_t VEL_BLOCK_REFINED        = (1ull<<5);

## vlasovsolver/arch_moments.cpp

As several species now define the same population, we need to modify the way in which we compute the moments. As these moments are simply integrals over velocity space, and a grid at level R+1 has 8 more velocity cells than a grid at level R, we simply need to sum the most refined grid everywhere and multiply it by its velocity volume. It is worth noting that the refined velocity cells at level R+1 of a grid at (0.5, 0.5, 0.5) will be located at:(0.25, 0.25, 0.25) (0.75, 0.25, 0.25) (0.25, 0.75, 0.25) (0.25, 0.25, 0.75) (0.75, 0.75, 0.25) (0.75, 0.25, 0.75) (0.25, 0.75, 0.75) (0.75, 0.75, 0.75).

We proceed in the same way for the three functions in which we compute the moments (**calculateCellMoments**, **calculateMoments_R**, **calculateMoments_V**).  First, we will update the value of the **refined** parameter, and then we will proceed to compute the moments. For example:


 	 int Ref=0;
	 int MaxRef=0;
	 if(P::activateVamr) {
	   Ref=getObjectWrapper().particleSpecies[popID].RefinementLevel;
	   MaxRef=getObjectWrapper().particleSpecies[popID].MaxRefinementLevel;
	   if(Ref < MaxRef){
	     changeRefined(cell,popID);
	   }
	   // Calculate species' contribution to first velocity moments with Vamr
	   blockVelocityFirstMomentsVamr(blockContainer,
					 array,
					 nBlocks);
	 }else {
	   // Calculate species' contribution to first velocity moments
	   blockVelocityFirstMoments(blockContainer,
				     array,
				     nBlocks);
	 }

Then, if we are using the Vamr version, we add the contribution of each level of refinement to the moments and share this sum with the entire population.

	 if(P::activateVamr && Ref==MaxRef && MaxRef>0 ){
	   for (uint popID2=(popID-MaxRef); popID2<popID; ++popID2) {
	     Population &pop2 = cell->get_population(popID2);
	     pop.RHO_V += pop2.RHO_V;
	     pop.V_V[0] += pop2.V_V[0];
	     pop.V_V[1] += pop2.V_V[1];
	     pop.V_V[2] += pop2.V_V[2];
	   };
	   for (uint popID2=(popID-MaxRef); popID2<popID; ++popID2) {
	     Population &pop2 = cell->get_population(popID2);
	     pop2.RHO_V =  pop.RHO_V;
	     pop2.V_V[0] = pop.V_V[0];
	     pop2.V_V[1] = pop.V_V[1];
	     pop2.V_V[2] = pop.V_V[2];
	   };
	 };


We have created of a new function **changeRefined**, which sets the parameter **refined** to true if grid R+1 is defined at this exact point in velocity space, and to false otherwise. The main steps are as follows:

	vmesh::LocalID Indices[3];
	vmesh->getIndices(globalID, Indices[0], Indices[1], Indices[2]);
       for (int i=0; i<2; ++i) {
	 for (int j=0; j<2; ++j) {
	   for (int k=0; k<2; ++k) {
	     //Indices of the refined blocks
	     //Each coarse block contains 8 refined blocks
	     vmesh::LocalID Indicesraf[3];
	     Indicesraf[0] = 2*Indices[0]+i ;
	     Indicesraf[1] = 2*Indices[1]+j ;
	     Indicesraf[2] = 2*Indices[2]+k ;

	     const vmesh::GlobalID globalIDraf=vmeshraf->getGlobalID(Indicesraf);

	     if (globalIDraf ==  vmeshraf->invalidGlobalID()) {
	       //each refined block represent (WID/2)^3 coarse cells (8 in our case) 
	       refined[localID*WID3+cellIndex(2*i,2*j,2*k)]=false;
	     }else{ 
	       const vmesh::LocalID  localIDraf=vmeshraf->getLocalID(globalIDraf);

	       if (localIDraf == vmeshraf->invalidLocalID()) {
		 refined[localID*WID3+cellIndex(2*i,2*j,2*k)]=false;
	       } else{
		 refined[localID*WID3+cellIndex(2*i,2*j,2*k)]=true;

We have created a new function **vamr_transfer_values**, which transfers values from grid R+1 (the refined grid) to grid R (the coarse grid). In this version, information is only transferred if the 8 refined cells exist.

	for (int i=0; i<2; ++i) {
	  for (int j=0; j<2; ++j) {
	    for (int k=0; k<2; ++k) {
	      //Indices of the refined blocks
	      //Each coarse block contains 8 refined blocks
	      vmesh::LocalID Indicesraf[3];
	      Indicesraf[0] = 2*Indices[0]+i ;
	      Indicesraf[1] = 2*Indices[1]+j ;
	      Indicesraf[2] = 2*Indices[2]+k ;

	      const vmesh::GlobalID globalIDraf=vmeshraf->getGlobalID(Indicesraf);

	      if (globalIDraf ==  vmeshraf->invalidGlobalID()) {
		continue;
	      }else{  
		const vmesh::LocalID  localIDraf=vmeshraf->getLocalID(globalIDraf);
		if (localIDraf == vmeshraf->invalidLocalID()) {
		  continue;
		} else{
		  for (int i2=0; i2<2; ++i2) {
		    for (int j2=0; j2<2; ++j2) {
		      for (int k2=0; k2<2; ++k2) {
	        	Realf summ=0;
			Realf datasave= data[localID*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)];
			data[localID*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)]=0;
			for (int i3=0; i3<2; ++i3) {
			  for (int j3=0; j3<2; ++j3) {
			    for (int k3=0; k3<2; ++k3) {
			      if(dataraf[localIDraf*WID3+cellIndex(2*i2+i3,2*j2+j3,2*k2+k3)]>0){
				data[localID*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)]+= dataraf[localIDraf*WID3+cellIndex(2*i2+i3,2*j2+j3,2*k2+k3)]/8.0;
				summ+=1.0;
			      }
			    }
			  }
			}
			if (summ!=8.0){
			  data[localID*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)]=datasave;
			}
		      };
		    };
		  };//loop over refined cells
		};
	      };
	    };//loop over refined blocks
	  };
	};

## vlasovsolver/arch_moments.h

We have added the 2 new functions that are defined in _arch_moments.cpp_ :

	void vamr_transfer_values(
	   dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells,
	   const uint popID);

	void changeRefined(spatial_cell::SpatialCell* cell,
		    const uint popID);

We have created 2 new functions **blockVelocityFirstMomentsVamr** and **blockVelocitySecondMomentsVamr**, to sum only the most refined values for each population (i.e. when refined is set to false).

	uint8_t *refined = blockContainer->getRefined();
	const uint8_t* check =  &refined[blockLID*WID3];
	ARCH_INNER_BODY(i, j, k, blockLID, lsum) {
 	   if (!check[cellIndex(i,j,k)]){

The aim of creating new functions is to avoid increasing the computational time of the non-Vamr version. 

## vlasovsolver/vlasovmover.cpp

Several modifications have been made to this section to enable information to be shared between AMR grids after each advection. For both spatial advections and acceleration, we first recompute the new, refined parameter:

	    if (P::activateVamr && getObjectWrapper().particleSpecies[popID].RefinementLevel<getObjectWrapper().particleSpecies[popID].MaxRefinementLevel){
	      changeRefined(SC,popID);
	    }

After each advection we share the information from the grid R+1 to the grid R:

	   if (P::activateVamr){
            for (uint popID=(getObjectWrapper().particleSpecies.size()-1); popID>0; --popID) {
	    //Transfert the info from popID to popID-1
	    if(getObjectWrapper().particleSpecies[popID].RefinementLevel>0){
	      vamr_transfer_values(mpiGrid,cells,popID-1);
            }
           }
	 }

In order to transfer information after each advection, the entire grid must have completed the advection process. This means that we now need to run loops over the population for each spatial advection separately. Both **calculateSpatialTranslation** and **calculateSpatialGhostTranslation** have now been modified so that they no longer depend on **popID** and have an internal **popID** loop.

We have added MPI communication between the spatial  neighbours of the **refined** parameter. This could be useful in future versions.

	SpatialCell::set_mpi_transfer_type(Transfer::VEL_BLOCK_REFINED,false);
	mpiGrid.update_copies_of_remote_neighbors(Neighborhoods::VLASOV_SOLVER_Z);


