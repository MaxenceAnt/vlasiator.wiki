# Version 1

The aim of this version is to enable Vlasiator to run with different velocity grids in Multipop, but without VAMR as they will not yet be linked.

## vlasovsolver/arch_dt.cpp:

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

     //Creation of the new species for each vAMR level
     if(P::activateVamr) {
     const int nbpopinit = getObjectWrapper().particleSpecies.size();
     int shift=0;
     for(unsigned int popID =0; popID < nbpopinit; popID++) {
       species::Species& species=getObjectWrapper().particleSpecies[popID+shift];
       vmesh::MeshParameters& vMesh=vmesh::getMeshWrapper()->velocityMeshesCreation->at(popID+shift);      
       const std::string& pop = species.name;
       RP::get(pop + "_vspace.vamr_refinement_level",  species.MaxRefinementLevel);
       species.velocityMesh=popID+shift;
       if ( species.MaxRefinementLevel > 0) {
	 species.RefinementLevel=0;
	 for (int R=0; R< species.MaxRefinementLevel; ++R) {
	   species::Species newSpecies;
	   vmesh::MeshParameters newVMesh;
     	 
	   newSpecies.name = newVMesh.name = pop; // + std::to_string(R+1); Put only in the output files
	   newSpecies.velocityMesh = popID+shift+1;
	   //Insertion of the new level in order to have continuity for the same population in the future popID loop
	   getObjectWrapper().particleSpecies.insert(getObjectWrapper().particleSpecies.begin()+popID+shift+1, newSpecies);
	   vmesh::getMeshWrapper()->velocityMeshesCreation->insert(vmesh::getMeshWrapper()->velocityMeshesCreation->begin() +popID+shift+1,newVMesh);

	   species::Species& species2=getObjectWrapper().particleSpecies[popID+shift+1];
	   vmesh::MeshParameters& vMesh2=vmesh::getMeshWrapper()->velocityMeshesCreation->at(popID+shift+1);
	 
	   species2.RefinementLevel=R+1;
	   species2.MaxRefinementLevel= species.MaxRefinementLevel;
	   
	   shift+=1;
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
        //Nv(R)=Nv(R=0)*2^R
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

## spatial_cells/spatial_cell_wrapper.hpp:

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
	     // Update the Refined parameter to know the cells that need to be integrated
	     changeRefined(cell,popID);
	   }
	   // Calculate species' contribution to first velocity moments with vAMR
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
	 //Sum of all the partial integrals and sharing of the final result between the different vAMR grids of the same species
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
	     //We will check if the refined block exists
	     if (globalIDraf ==  vmeshraf->invalidGlobalID()) {
	       //each refined block represent (WID/2)^3 coarse cells (8 in our case) 
	       refined[localID*WID3+cellIndex(2*i,2*j,2*k)]=false;
	     }else{ 
	       const vmesh::LocalID  localIDraf=vmeshraf->getLocalID(globalIDraf);

	       if (localIDraf == vmeshraf->invalidLocalID()) {
		 refined[localID*WID3+cellIndex(2*i,2*j,2*k)]=false;
	       } else{
		 //The refine block cell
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
	      //Check if the refined cell exists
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
	    if(getObjectWrapper().particleSpecies[popID].RefinementLevel>0){
	      // Update communication from level R+1 to level R
	      vamr_transfer_values(mpiGrid,cells,popID-1);
            }
           }
	 }

In order to transfer information after each advection, the entire grid must have completed the advection process. This means that we now need to run loops over the population for each spatial advection separately. Both **calculateSpatialTranslation** and **calculateSpatialGhostTranslation** have now been modified so that they no longer depend on **popID** and have an internal **popID** loop.

We have added MPI communication between the spatial  neighbours of the **refined** parameter. This could be useful in future versions.

	SpatialCell::set_mpi_transfer_type(Transfer::VEL_BLOCK_REFINED,false);
	mpiGrid.update_copies_of_remote_neighbors(Neighborhoods::VLASOV_SOLVER_Z);

# Version 3

Several modification have been added to refined the grid with a given criteria, optimize the code and the communication between grids. Update with the dev branch from vlasiator.

## vlasovsolver/vlasovmover.cpp:

We have improved the solution to the previous bug related to sharing information between accelerated cells, as updating all the cells could take a lot of computational time. The idea now is to force an update of all the cells at step=0 if there is a subcycle. So we now have in the first **calculateAcceleration**:

	if (step > 0 && step < (globalMaxSubcycles - 1)) {
	  adjustVelocityBlocks(mpiGrid, acceleratedCells, false, popID, true);
	}

in the Subcycles loop and in the second **calculateAcceleration** we now have an additional:

	if(step==0 && (uint)globalMaxSubcycles > 1){
	  adjustVelocityBlocks(mpiGrid, cells, false, popID, true);
	} 

## particle_species.h:

The refinement method has changed. Previously, we used the code's sparsity threshold, but now we will directly compare the error between the grids to determine whether to create them or not. To this end, **minValueRefinementShift** has been deleted and we have added **CriteriaMethod** and **CriteriaValue**. **CriteriaMethod** corresponds to the input **vamr_criteria_method** and defines the VAMR criteria, where we compute d = abs(f_interpolated - f_reel). Depending on the value of **CriteriaMethod**, we will choose: 0: d > <population>_sparse.minValue , 1: d > eps, 2: d > eps*2^{-R}. If the selected value is different, 0 will be used instead. **CriteriaValue** defines the value of epsilon (eps) for the VAMR refinement criteria. This is only used if **vamr_criteria_method** is 1 or 2.

So we have deleted:

	Real minValueRefinementShift;             /**< The ratio in minValue between velocitygrid level */

and we have added:

	int CriteriaMethod;                   /*!< The method used for the vamr criteria */
	Real CriteriaValue;                   /*!< The value epsilon in the vamr criteria */

## particle_species.cpp:

These parameters have also been deleted and added to the line:

	name {other.name}, charge {other.charge}, mass {other.mass}, sparseMinValue {other.sparseMinValue}, velocityMesh {other.velocityMesh}, RefinementLevel {other.RefinementLevel}, MaxRefinementLevel {other.MaxRefinementLevel}, CriteriaMethod {other.CriteriaMethod}, CriteriaValue {other.CriteriaValue} {}

## parameters.h:

Two new integers (**vAMRorder** and **vAMRrefineStep**) has been added. **vAMRorder** select the numerical order for the creation of cells in the vamr. The existing orders are 1, 3 and 5. If another value is selected, the order 1 will be choosen. **VAMRrefineStep** define the number of steps between each velocity refinement verification.

	static uint vAMRorder;               /*!< Order of the vAMR method */
	static uint vAMRrefineStep;          /*!< Number of step between two vAMR grid refinement*/

This new inputs are defined in the .cfg file and named **vamr_order** and **vamr_refineStep**.
 
## parameters.cpp:

We have added the initialisation and reading of these parameters, **vAMRorder** to 1 and **vAMRrefinedStep** to 5. 

	uint P::vAMRorder = 1;
	uint P::vAMRrefineStep = 5;

	RP::add("vamr_refineStep","Number of steps between each velocity refinement check.", 5);
	RP::add("vamr_order","Select the numerical order for the creation of cells in the vamr. Existing orders :1, 3 and 5 , either 1 will be taken.", 1);

	RP::get("vamr_order", P::vAMRorder);
	RP::get("vamr_refineStep", P::vAMRrefineStep);

The information sentence for **activate_vamr** has been modified from :

	RP::add("activate_vamr","Activate the velocity mesh refinement. If true, it is activated and some more inputs are needed. ", false);

to:

	RP::add("activate_vamr","Activate the velocity mesh refinement. If 1 it is activated. ", false);

## object_wrapper.cpp:

We have added the 2 new inputs (**vamr_criteria_method** and **vamr_criteria_value**) and removed **vamr_min value**. We have also modified the definition of vamr_refinement level.

	RP::add(pop + "_vspace.vamr_refinement_level","New maximum allowed mesh refinement level.", 0);
	RP::add(pop + "_vspace.vamr_minValue","MinValue ratio between vamr grids.", 1);

become

	RP::add(pop + "_vspace.vamr_refinement_level","New maximum allowed mesh refinement level. 0 is an homogenous grid, X will give X+1 grids.", 0);
	RP::add(pop + "_vspace.vamr_criteria_method","Choice of the method for the vamr criteria. 0 : d><population>_sparse.minValue , 1 : d > eps , 2 : d > eps 2^-R . Eitheir 0 will be taken.", 0);
	RP::add(pop + "_vspace.vamr_criteria_value","Value of epsilon (eps) for the vamr refinement criteria. Used only if vamr_criteria_method is 1 or 2.", 1e-15);

We then read the 2 new parameters:

	RP::get(pop + "_vspace.vamr_criteria_method",  species.CriteriaMethod);
	RP::get(pop + "_vspace.vamr_criteria_value",  species.CriteriaValue);

The number of block layers between the last cell respecting the sparsity threshold and the non-existing grid (**sparseBlockAddWidthV**) has been put to 0 for the grids with R>0, to gain numerical resources. We also put in comments the modification on the sparsity threshold that was helping the refinement before:

	if(P::activateVamr && species.RefinementLevel>0) {
	  //species.sparseMinValue *= std::pow(species.minValueRefinementShift, species.RefinementLevel);
	  species.sparseBlockAddWidthV=0;
	}

## ioread.cpp:

We have added the modification of the name to read the restart files:

	string popName      = getObjectWrapper().particleSpecies[popID].name;
	if (P::activateVamr) {
	    popName += std::to_string(getObjectWrapper().particleSpecies[popID].RefinementLevel);
	}

## spatial_cells/velocity_block_container.h:

We have added a new parameter, **ghost**, which is defined for every block. It is an integer that is initialised to 0, and that we set to 1 if the block is refined thanks to the vAMR method. This helps to know the blocks that have been created between two verifications of the vAMR. Several parts have been modified to initialise this parameter, and 4 new functions have been added to extract it:

	ARCH_HOSTDEV uint8_t* getGhost();
	ARCH_HOSTDEV const uint8_t* getGhost() const;
	ARCH_HOSTDEV uint8_t* getGhost(const vmesh::LocalID blockLID);
	ARCH_HOSTDEV const uint8_t* getGhost(const vmesh::LocalID blockLID) const;

## spatial_cells/spatial_cell_cpu.hpp:

We have added 4 new functions to extract the **ghost** parameters:

	uint8_t* get_ghost(const uint popID);
	const uint8_t* get_ghost(const uint popID) const;
	uint8_t* get_ghost(const vmesh::LocalID& blockLID,const uint popID);
	const uint8_t* get_ghost(const vmesh::LocalID& blockLID,const uint popID) const;

We have added a boolean (**use_ghost**) in **compute_block_has_content** and in **update_velocity_block_content_lists** which is true if we need to take the **ghost** parameter into account to remove the block or not in _spatial_cell_cpu.cpp_ . 

	bool compute_block_has_content(const vmesh::GlobalID& block,const uint popID,const bool useGhost) const;

	void update_velocity_block_content_lists(const uint popID,bool useGhost);

## spatial_cells/spatial_cell_cpu.cpp:

We have added a boolean **use_ghost** which is true if we need to take into account the **ghost** parameter to remove the block or not. Then, for each level (for **vamr_order**=3 or 5) or for each level with R>0 (for **vamr_order**=1), we check if the density threshold is reached, but also if the cell has **ghost** =1, meaning that it has been created and verified with the refinement criteria.

	if (!P::activateVamr || (getObjectWrapper().particleSpecies[popID].RefinementLevel==0 && (P::vAMRorder!=3 && P::vAMRorder!=5)) || !useGhost ){ 
	  const Real velocity_block_min_value = getVelocityBlockMinValue(popID);
	  const Realf* block_data = populations[popID].blockContainer->getData(blockLID);
	  for (unsigned int i=0; i<WID3; ++i) {
	    if (block_data[i] >= velocity_block_min_value) {
	      has_content = true;
	      break;
	    }
	  }
	}else{
	  //Newly created cells that don't respect the vAMR criterion should be destroyed
	  uint8_t *ghost =  populations[popID].blockContainer->getGhost(blockLID);
	  bool has_content1 = false;
	   if (ghost[0]==1){// ghost=2 may be used later for border
	     has_content1 = true;
	   }
	   bool has_content2 = false;
	   const Real velocity_block_min_value = getVelocityBlockMinValue(popID);
	   const Realf* block_data = populations[popID].blockContainer->getData(blockLID);
	   for (unsigned int i=0; i<WID3; ++i) {
	     if (block_data[i] >= velocity_block_min_value) {
	       has_content2 = true;
	       break;
	     }
	   }
	   if (has_content1 && has_content2){
	     has_content = true;
	   }
	 }   

## grid.cpp:

During the initialization, we fix the **ghost** parameter to the initial grid with:

	if (P::activateVamr){
	  //Fixed ghost to 1 for all the initial velocity cells to avoid destruction
	  FixedGhost(mpiGrid,cells);
	} 

Moreover, we have added the boolean (**use_ghost**) in **adjustVelocityBlocks** and **update_velocity_block_content_lists** which is true if we need to take into account the **ghost** parameter to remove the block or not.

## grid.h:

We have added **use_ghost** in **adjustVelocityBlocks**:

	bool adjustVelocityBlocks(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	                          const std::vector<CellID>& cellsToAdjust,
	                          bool doPrepareToReceiveBlocks,
	                          const uint popID,
 			          bool useGhost);

## spatial_cells/block_adjust_cpu.cpp:

We have added the boolean **use_ghost** to **update_velocity_block_content_lists**.

## spatial_cells/block_adjust_cpu.hpp:

We have added the boolean **use_ghost** to **update_velocity_block_content_lists** :

	void update_velocity_block_content_lists(
	      dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	      const vector<CellID>& cells,
	      bool useGhost,
	      const uint popID=0);

## vlasovsolver/arch_moments.cpp:

We have modified the threshold in **vamr_transfer_values** and added a modification of the R+1 grid by R if the threshold is not respected.

	if(dataraf[localIDraf*WID3+cellIndex(2*i2+i3,2*j2+j3,2*k2+k3)]>0){
	  data[localID*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)]+=
	  dataraf[localIDraf*WID3+cellIndex(2*i2+i3,2*j2+j3,2*k2+k3)]/8.0;
	  summ+=1.0;
	}

is now

	Realf minValue = 0; //cell->getVelocityBlockMinValue(popID);
	if(dataraf[localIDraf*WID3+cellIndex(2*i2+i3,2*j2+j3,2*k2+k3)]>minValue){
	  data[localID*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)]+=
	  dataraf[localIDraf*WID3+cellIndex(2*i2+i3,2*j2+j3,2*k2+k3)]/8.0;
	  summ+=1.0;
	}else{
	  dataraf[localIDraf*WID3+cellIndex(2*i2+i3,2*j2+j3,2*k2+k3)]=datasave;
	}

We have added 3 new functions that are quite similar : **RefinedOrder1**,  **RefinedOrder3**, **RefinedOrder5**. **RefinedOrder1**, **RefinedOrder3**, **RefinedOrder5** are doing the same thing but with a different order. Those functions will check every cell of the grid of level R. If the refinement criterium is met, we will create or keep the grid of level R+1. Otherwise, the grid will need to be destroyed. The refinement criterium is either d > <population>_sparse.minValue, 1: d > eps, and 2: d > eps*2^{-R}, depending on **population_vspace.vamr_criteria_method**, where d is the difference between the value of the distribution function at level R and the interpolated value at level R-1. We will also add an additional layer around the refined grid to play the same role as **species.sparseBlockAddWidthV**, which has been set to 0.
We will then ensure that all the grids are coherent, meaning that the grid R should exist wherever the grid R+1 exists. We will also add a layer of blocks of level R that do not exist on level R+1 in order to perform the interpolation (this layer has size 0 for order 1 and size 1 for orders 3 and 5). When creating new cells, we will need to interpolate the new distribution function values depending on the order.
For the simplest case RefinedOrder1 we have:

	for (vmesh::LocalID localID=0; localID<vmesh->size(); ++localID) { 
	  vmesh::GlobalID globalID = vmesh->getGlobalID(localID);
	  vmesh::LocalID Indices[3];
	  vmesh->getIndices(globalID, Indices[0], Indices[1], Indices[2]);
	
	  if (getObjectWrapper().particleSpecies[popID].RefinementLevel==0) {
	    ListBlockExist[popID].insert(globalID);
	  }
	      
	  for (int i=0; i<2; ++i) {
	    for (int j=0; j<2; ++j) {
	      for (int k=0; k<2; ++k) {
	     //Loop over the future refined blocks R+1
	        Realf Datagros = 0; 
	        for (int i2=0; i2<2; ++i2) {
	          for (int j2=0; j2<2; ++j2) {
	            for (int k2=0; k2<2; ++k2) {
	           //Sum over the 8 cells of level R in order to reproduce the coarse cell R-1
		  Datagros += data[localID*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)];
		  }
	          }
	        }
	        Datagros/=8.0;  
	      Realf D = abs( data[localID*WID3+cellIndex(1+i,1+j,1+k)] - Datagros );
	      // The idea is to always compare the 8 central cells of level R with the reproduce R-1 cells	   
	
	         vmesh::LocalID Indicesraf[3];
	         Indicesraf[0] = 2*Indices[0]+i;
	         Indicesraf[1] = 2*Indices[1]+j;
	         Indicesraf[2] = 2*Indices[2]+k;
	         
	         Realf Dcomp = cell->getVelocityBlockMinValue(popID);
	         
	         if(getObjectWrapper().particleSpecies[popID].CriteriaMethod==1){ //epsilon
	           Dcomp= getObjectWrapper().particleSpecies[popID].CriteriaValue;
	         }else if(getObjectWrapper().particleSpecies[popID].CriteriaMethod==2){ //epsilon*2^-R
	           Dcomp= getObjectWrapper().particleSpecies[popID].CriteriaValue/(1u << getObjectWrapper().particleSpecies[popID].RefinementLevel);
	         }
	         if (D > Dcomp){
	           // We should create a new block for R+1
	           int addWidthV = 1; //getObjectWrapper().particleSpecies[popID+1].sparseBlockAddWidthV; 
	           for (int offset_vx=-addWidthV;offset_vx<=addWidthV;offset_vx++) {
	             for (int offset_vy=-addWidthV;offset_vy<=addWidthV;offset_vy++) {
		  for (int offset_vz=-addWidthV;offset_vz<=addWidthV;offset_vz++) {
	                const vmesh::GlobalID globalIDraf =
	 vmeshraf->getGlobalID(Indicesraf[0]+offset_vx,Indicesraf[1]+offset_vy,Indicesraf[2]+offset_vz);
	   	    if (globalIDraf==  vmeshraf->invalidGlobalID()) {
		    }else{
		      ListBlockExist[popID+1].insert(globalIDraf);
		    }
		  } 
		}
	           }    
	         }
	       }
	     } 
	
	    }
	  }
	}
	
	//We will now ensure that each level R+1 exist on the level R with the proper ghost cells between both
	for (int popID=(getObjectWrapper().particleSpecies.size()-2); popID>-1; --popID) {
	 if(getObjectWrapper().particleSpecies[popID].MaxRefinementLevel>0 && getObjectWrapper().particleSpecies[popID].RefinementLevel<getObjectWrapper().particleSpecies[popID].MaxRefinementLevel){
	
	    vmesh::VelocityMesh* vmesh    = cell->get_velocity_mesh(popID);
	    vmesh::VelocityMesh* vmeshraf = cell->get_velocity_mesh(popID+1);
	      
	    for (vmesh::GlobalID globalIDraf : ListBlockExist[popID+1]) {
	      vmesh::LocalID Indicesraf[3];
	      vmeshraf->getIndices(globalIDraf, Indicesraf[0], Indicesraf[1], Indicesraf[2]);
	
	      vmesh::LocalID Indices[3];
	      Indices[0] = Indicesraf[0]/2;
	      Indices[1] = Indicesraf[1]/2;
	      Indices[2] = Indicesraf[2]/2;
		
	      int addWidthV = 0; //Replace species.sparseBlockAddWidthV 
	      for (int offset_vx=-addWidthV;offset_vx<=addWidthV;offset_vx++) {
	        for (int offset_vy=-addWidthV;offset_vy<=addWidthV;offset_vy++) {
	          for (int offset_vz=-addWidthV;offset_vz<=addWidthV;offset_vz++) {
		const vmesh::GlobalID globalID = vmesh->getGlobalID(Indices[0]+offset_vx,Indices[1]+offset_vy,Indices[2]+offset_vz);
		ListBlockExist[popID].insert(globalID);
	          }
	        }
	      }
	    }
	  }
	}
	
	//create the cells if needed
	for (int popID=0; popID<getObjectWrapper().particleSpecies.size(); ++popID) {
	  if(getObjectWrapper().particleSpecies[popID].MaxRefinementLevel>0 ){
	    vmesh::VelocityMesh* vmesh  = cell->get_velocity_mesh(popID);
	    vmesh::LocalID Localsize= vmesh->size();
	      
	   for (vmesh::LocalID localID=0; localID<Localsize; ++localID) { //If the blocks don't need to exist anymore, they are removed
	     vmesh::VelocityMesh* vmesh  = cell->get_velocity_mesh(popID); 
	     vmesh::GlobalID globalID = vmesh->getGlobalID(localID);
	     if (ListBlockExist[popID].find(globalID) == ListBlockExist[popID].end()) {
	       cell->remove_velocity_block(globalID,popID);
	       Localsize-=1;
	       localID-=1;	    
	     }
	   }
	
	   if(getObjectWrapper().particleSpecies[popID].RefinementLevel!=0){   
	     for (vmesh::GlobalID globalID : ListBlockExist[popID]) { 
	       if(cell->add_velocity_block(globalID,popID)){ //True if it's a new block
	         vmesh::VelocityMesh* vmesh    = cell->get_velocity_mesh(popID);
	         vmesh::VelocityMesh* vmeshgros= cell->get_velocity_mesh(popID-1);
	         Realf *datagros = cell->get_velocity_blocks(popID-1)->getData();
	         Realf *data     = cell->get_velocity_blocks(popID)->getData(); 
				  
	         vmesh::LocalID Indices[3];
	         vmesh->getIndices(globalID, Indices[0], Indices[1], Indices[2]);
	         int i = Indices[0]%2;
	         int j = Indices[1]%2;
	         int k = Indices[2]%2;
		    
	         vmesh::LocalID Indicesgros[3];
	         Indicesgros[0] = (Indices[0]-i)/2;
	         Indicesgros[1] = (Indices[1]-j)/2;
	         Indicesgros[2] = (Indices[2]-k)/2;
	
	         vmesh::GlobalID globalIDgros=vmeshgros->getGlobalID(Indicesgros);
	         vmesh::LocalID  localIDgros=vmeshgros->getLocalID(globalIDgros);
	         vmesh::LocalID  localIDcreated=vmesh->getLocalID(globalID);
	         uint8_t *ghost = cell->get_velocity_blocks(popID)->getGhost(localIDcreated);
	         ghost[0]=1;
		  
	         for (int i2=0; i2<2; ++i2) {
	           for (int j2=0; j2<2; ++j2) {
	             for (int k2=0; k2<2; ++k2) {
	            //Loop over the 8 coarsed cells located on the WID3 refined cells (the refined block)
	              data[localIDcreated*WID3+cellIndex(2*i2,2*j2,2*k2)]=datagros[localIDgros*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)];
			
		}
	          }
	        }
	      }else{
	        vmesh::VelocityMesh* vmesh    = cell->get_velocity_mesh(popID);
	        vmesh::LocalID  localIDcreated=vmesh->getLocalID(globalID);
	        uint8_t *ghost = cell->get_velocity_blocks(popID)->getGhost(localIDcreated);
	        ghost[0]=1;
	      }
	    }
	  }else{
	    for (vmesh::GlobalID globalID : ListBlockExist[popID]) {
	      cell->add_velocity_block(globalID,popID);
	      //ghost not important for this one
	      vmesh::VelocityMesh* vmesh    = cell->get_velocity_mesh(popID);
	      vmesh::LocalID  localIDcreated=vmesh->getLocalID(globalID);
	      uint8_t *ghost = cell->get_velocity_blocks(popID)->getGhost(localIDcreated);
	      ghost[0]=1;
	    }
	  }  
	}

For RefinedOrder3 and RefinedOrder5, the first interpolation, which uses R-1 to interpolate R, and the second interpolation, which is used to interpolate the value of the newly created block, will change because more coefficients are needed.
For the first interpolation, i.e the estimation of R with R-1, we have for  RefinedOrder3:

	//We will need 1 ghost cell of level R-1 in every direction, meaning that we need a 4x4x4 grid of level R-1 cells for our block of level R
	Realf Datagros[4][4][4];
	  
	for (int neighbour_vx=0; neighbour_vx<4; ++neighbour_vx) {
	  int n_vx=(neighbour_vx+1)/2 -1; //gives the shift in block
	  int i=abs((neighbour_vx+1)%2);
	  for (int neighbour_vy=0; neighbour_vy<4; ++neighbour_vy) {
	    int n_vy=(neighbour_vy+1)/2 -1;
	    int j=abs((neighbour_vy+1)%2);
	    for (int neighbour_vz=0; neighbour_vz<4; ++neighbour_vz) {
	      int n_vz=(neighbour_vz+1)/2 -1;
	      int k=abs((neighbour_vz+1)%2);
		      
	      vmesh::LocalID localIDneigh = vmesh->invalidLocalID();
		      
	      if(n_vx==0 && n_vy==0 && n_vz==0){
	      //The cell of level R-1 will be defined on the actual block of level R
	        localIDneigh = localID;
	      }else{
	      //The cell of level R-1 will be defined on a neighbouring block of level R
	const vmesh::GlobalID globalIDneigh = vmesh->getGlobalID(Indices[0]+n_vx,Indices[1]+n_vy,Indices[2]+n_vz);
	      if (globalIDneigh !=  vmesh->invalidGlobalID()) {
	        localIDneigh=vmesh->getLocalID(globalIDneigh);
	      }
	    }
	
	    if (localIDneigh !=  vmesh->invalidLocalID()) {
	    //The block exists, meaning that we can compute the cell value for level R-1
	      Realf Datagrossum=0;
	      for (int i2=0; i2<2; ++i2) {
	        for (int j2=0; j2<2; ++j2) {
	          for (int k2=0; k2<2; ++k2) {
		Datagrossum += data[localIDneigh*WID3+cellIndex(2*i+i2,2*j+j2,2*k+k2)];
	          }
	        }
	      }
	      //Computation of the grid R-1
	      Datagros[neighbour_vx][neighbour_vy][neighbour_vz] = Datagrossum/8;
	    }else{
	      Datagros[neighbour_vx][neighbour_vy][neighbour_vz] = 0.0;

For the second interpolation, i.e the creation of a new refine block, we have for RefinedOrder3:

	Realf M[3][3][3];
	Realf A[3] = {1.0/8.0, 1.0, -1.0/8.0};
	
	for (int i0 = 0; i0 < 3; i0++) {
	  for (int j0 = 0; j0 < 3; j0++) {
	    for (int k0 = 0; k0 < 3; k0++) {
	      M[i0][j0][k0] = A[i0] * A[j0] * A[k0];
	    }
	  }
	}

	// i, j and k indicate the separation of the coarse block into eight refined blocks
	int i = Indices[0]%2;
	int j = Indices[1]%2;
	int k = Indices[2]%2;
	
	vmesh::LocalID Indicesgrosinit[3];
	Indicesgrosinit[0] = (Indices[0]-i)/2;
	Indicesgrosinit[1] = (Indices[1]-j)/2;
	Indicesgrosinit[2] = (Indices[2]-k)/2;
	
	for (int i2=0; i2<2; ++i2) {
	  for (int j2=0; j2<2; ++j2) {
	    for (int k2=0; k2<2; ++k2) {
	    //Loop over the 8 coarsed cells located on the WID3 refined cells (the refined block)
	      for (int i4=-1; i4<2; ++i4){
	        for (int j4=-1; j4<2; ++j4){
	          for (int k4=-1; k4<2; ++k4){
	          // Loop over the coarse neighbour cell and the actual cell
	          // i5, j5 and k5 are the indices of the coarse cell that will be used for interpolation
	          //It can be negative or >WID-1 if we need to go to another block			      
	            int i5=2*i+i2+i4;
		int j5=2*j+j2+j4;
		int k5=2*k+k2+k4;
	
		vmesh::LocalID Indicesgros[3];
		Indicesgros[0] = Indicesgrosinit[0];
		Indicesgros[1] = Indicesgrosinit[1];
		Indicesgros[2] = Indicesgrosinit[2];
		//We check whether we need to move to a different block.
		if(i5<0){
		  Indicesgros[0]-= 1;
		}else if(i5> WID-1){
		  Indicesgros[0]+= 1;
		}
				
		if(j5<0){
		  Indicesgros[1]-= 1;
		}else if(j5> WID-1){
		  Indicesgros[1]+= 1;
		}
				
		if(k5<0){
		  Indicesgros[2]-= 1;
		}else if(k5> WID-1){
		  Indicesgros[2]+= 1;
		}
	
		vmesh::GlobalID globalIDgros=vmeshgros->getGlobalID(Indicesgros);
	   	vmesh::LocalID  localIDgros=vmeshgros->getLocalID(globalIDgros);
		//We change the cell coordinates if we move to a different block		
		i5 = (i5 + WID)%WID;
		j5 = (j5 + WID)%WID;
		k5 = (k5 + WID)%WID;
							
		Realf contribution=datagros[localIDgros*WID3+cellIndex(i5,j5,k5)];
		data[localIDcreated*WID3+cellIndex(2*i2,2*j2,2*k2)]+=M[i4+1][j4+1][k4+1]*contribution;
	
We have added a three new functions called **SmallRefinedOrder1** , **SmallRefinedOrder3** and **SmallRefinedOrder5**. These functions check whether newly created blocks should be kept. This check will be performed after each acceleration, except when the step is a multiple of **vamr_refineStep**. This choice has been made to keep it at first order, because we are not interpolating the value of the distribution function there, and to reduce computational time.

	for (vmesh::LocalID localID=0; localID<Localsize; ++localID) {
	  if(ghost[localID]==0){
	  // Here the idea will be to check if we keep the newly created blocks of level R+1, i.e. with ghost=0
	  Realf Datagrosgros = 0; //R-1 cell of the same size of the block of level R+1
	  Realf Datagros = 0; //R cell in the middle of the block of level R , this cell is not consistent with a real cell of level R but here it's only used for estimation
	 	   
	   for (int i=0; i<WID3; ++i) {
	     Datagrosgros += data[localID*WID3+i];
	   }		    	  	  
	   Datagrosgros/=WID3;
	   // i2, j2, k2 are not the same as always because we here estimate a non-existing central cell with level R+1
	   for (int i2=0; i2<2; ++i2) {
	     for (int j2=0; j2<2; ++j2) {
	       for (int k2=0; k2<2; ++k2) {
	         Datagros += data[localID*WID3+cellIndex(1+i2,1+j2,1+k2)];
	       }
	     }
	   }   	  
	   Datagros/=8.0;	      	     		    
	   Realf D = abs( Datagrosgros - Datagros );
	   // The idea is to always compare the central cell of level R with the reproduce R-1 cell	  	   
   	   Realf Dcomp = cell->getVelocityBlockMinValue(popID-1);
	   
	   if(getObjectWrapper().particleSpecies[popID-1].CriteriaMethod==1){ //epsilon
	     Dcomp= getObjectWrapper().particleSpecies[popID-1].CriteriaValue;
	   }else if(getObjectWrapper().particleSpecies[popID-1].CriteriaMethod==2){ //epsilon*2^-R
	     Dcomp= getObjectWrapper().particleSpecies[popID-1].CriteriaValue/(1u<<getObjectWrapper().particleSpecies[popID-1].RefinementLevel);
	   }
	   if (D > Dcomp){
	      // We keep the block
	      ghost[localID]=1; // This could be changed to 2 to distinguish the newly created cells from those that already exist
	    }else{
	     //If the block don't need to exist anymore, it is removed
	     vmesh::VelocityMesh* vmesh  = cell->get_velocity_mesh(popID); 
	     vmesh::GlobalID globalID = vmesh->getGlobalID(localID);
	     cell->remove_velocity_block(globalID,popID);
	     Localsize-=1;
	     localID-=1;
	   }

We have added a new function **GhostFixation** that aims to set the value of **ghost** at 1 for all the cells. This is used in _grid.cpp_ during the initialization to avoid any suppresion in **compute_block_has_content**.

	for (size_t c=0; c<cells.size(); ++c) {
	  SpatialCell* cell = mpiGrid[cells[c]];
	  for (int popID=0; popID<getObjectWrapper().particleSpecies.size(); ++popID) {
	      vmesh::VelocityMesh* vmesh    = cell->get_velocity_mesh(popID);
	      uint8_t *ghost = cell->get_velocity_blocks(popID)->getGhost();     
	      for (vmesh::LocalID localID=0; localID<vmesh->size(); ++localID) {
		  ghost[localID]=1;
	      }	  
	   }
	 }  

## vlasovsolver/arch_moments.h:

We have added the 7 new functions that have been added to _arch_moments.cpp_ :

	void RefinedOrder1(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells);

	void RefinedOrder3(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells);

	void RefinedOrder5(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells);

	void SmallRefinedOrder1(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells);

	void SmallRefinedOrder5(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells);

	void SmallRefinedOrder5(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells);

	void GhostFixation(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
			   const std::vector<CellID>& cells);

## vlasovsolver/vlasovmover.cpp:

We modified the previous modification from the Version1 in order to gain computaional time. The idea is to force an update of all cells at step=0 if we have subcycle. So instead of having in **calculateAcceleration**:

So instead of having in the second **calculateAcceleration**:

	adjustVelocityBlocks(mpiGrid, cells, true, popID);

in the Subcycles loop. We now have in the first **calculateAcceleration** : 

	if (step > 0 && step < (globalMaxSubcycles - 1)) {
	  adjustVelocityBlocks(mpiGrid, acceleratedCells, false, popID, true);
	}

in the Subcycles loop. In the second **calculateAcceleration** we now have an additional:

	if(step==0 && (uint)globalMaxSubcycles > 1){
	  adjustVelocityBlocks(mpiGrid, cells, false, popID, true);
	} 

We removed the call to **changeRefined** introduced in the Version 2 as it will directly be done in the moment calculation. We also modified the call to **vamr_transfer_values** in order to add a timer and to make it depend only on the propagated cells.

	if (P::activateVamr){
	  for (uint popID=(getObjectWrapper().particleSpecies.size()-1); popID>0; --popID) {
	    if(getObjectWrapper().particleSpecies[popID].RefinementLevel>0){
	      // Update communication from level R+1 to level R
	      vamr_transfer_values(mpiGrid,cells,popID-1);
	    }
	  }
	}

is now:

	if (P::activateVamr){
	  phiprof::Timer vAMR_transfer {"vAMR transfer between grids in spatial"};
	  for (uint popID=(getObjectWrapper().particleSpecies.size()-1); popID>0; --popID) {
	    if(getObjectWrapper().particleSpecies[popID].RefinementLevel>0){
	      // Update communication from level R+1 to level R
	      vamr_transfer_values(mpiGrid,local_propagated_cells,popID-1);
	    }
	  }
	  vAMR_transfer.stop();
	 }

At the beginning of each **calculateAcceleration**, we check every newly created block (i.e. those with a block value of 0) to determine whether they should be kept or removed:

	if (P::activateVamr){
	  //Update the ghost parameter and remove the newly created cells that don't respect the criterion
	  SmallRefinedOrderX(mpiGrid, cells);
	}

With SmallRefinedOrderX a new function that will select the appropriate SmallRefinedOrder depending on vamr_order:

void SmallRefinedOrderX(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	const std::vector<CellID>& cells){
	  if (P::vAMRorder==1){
	    SmallRefinedOrder1(mpiGrid,cells);
	  }else if(P::vAMRorder==3){
	    SmallRefinedOrder3(mpiGrid,cells);
	  }else if(P::vAMRorder==5){
	    SmallRefinedOrder5(mpiGrid,cells);
	  }else {
	    SmallRefinedOrder1(mpiGrid,cells);
	  }
	}

We also modified the part introduced in version 2 with **vamr_transfer_values** at the end of **calculateAcceleration**. We have added timer. We now also refine the velocity grid every time  **ShouldRefined** is true (i.e. every **vamr_refineStep** steps or at the start of the simulation).

	if (P::activateVamr){
	  phiprof::Timer vAMR_accel_modif {"vAMR in acceleration"};
	  phiprof::Timer vAMR_transfer_accel {"vAMR transfer between grids in accel"};
	  for (uint popID=(getObjectWrapper().particleSpecies.size()-1); popID>0; --popID) {
	    if(getObjectWrapper().particleSpecies[popID].RefinementLevel>0){
	      // Update communication from level R+1 to level R
	      vamr_transfer_values(mpiGrid,cells,popID-1);
	    }
	  }
	  vAMR_transfer_accel.stop();
	  if (ShouldRefined){
	    phiprof::Timer vAMR_refined {"vAMR refined grid"};
	    //Every vamr_refinedStep we check all the velocity cells with the vAMR criterion depending on the order
	    RefinedOrderX(mpiGrid,cells);
	    for (uint popID=0; popID<getObjectWrapper().particleSpecies.size(); ++popID) {
	      adjustVelocityBlocks(mpiGrid, cells, true, popID, true);
	    }
	    vAMR_refined.stop();	
	  }
	  vAMR_accel_modif.stop();   
	}

Moreover, since we have abandoned the idea of performing advection only on the most refined blocks, we have removed the modifications from Version2 to **calculateSpatialTranslation** and **calculateSpatialGhostTranslation**. We also removed: 

	SpatialCell::set_mpi_transfer_type(Transfer::VEL_BLOCK_REFINED,false);
	mpiGrid.update_copies_of_remote_neighbors(Neighborhoods::VLASOV_SOLVER_Z);

This could be reintroduced in the future to enable neighbouring cells to share the value of **refined**.

We have created a new function **RefinedOrderX** that will call **RefinedOrder1**, **RefinedOrder3** or **RefinedOrder5** depending on **vAMRorder** :

	void RefinedOrderX(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells){
	  if (P::vAMRorder==1){
	    RefinedOrder1(mpiGrid,cells);
	  }else if(P::vAMRorder==3){
	    RefinedOrder3(mpiGrid,cells);
	  }else if(P::vAMRorder==5){
	    RefinedOrder5(mpiGrid,cells);
	  }else {
	    RefinedOrder1(mpiGrid,cells);
	  }
	}

We have created a function called **FixedGhost** that calls **GhostFixation**. This allows _grid.cpp_ to call it and set **ghost**=1 in all the initial blocks.

	void FixedGhost(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	   const std::vector<CellID>& cells){
	  GhostFixation(mpiGrid,cells);
	}

We have also added a modification that is not related to vAMR but that could improve the code. This modification still needs to be discussed in the non-vAMR case, but it seems mandatory in the vAMR case. The idea is to remove in the first **calculateAcceleration**:

	calculateMoments_V(mpiGrid, acceleratedCells, false);

Instead, in the second **calculateAcceleration** we have added a new **calculateMoments_V**:

	if (dt == 0.0 && P::tstep > 0) {
	} else {
	  // Fairly ugly but no goto
	  phiprof::Timer accTimer {"semilag-acc"};
	
	  // Calculate velocity moments, these are needed to
	  // calculate the transforms used in the accelerations.
	  // Calculated moments are stored in the "_V" variables.
	  calculateMoments_V(mpiGrid, cells, false);

The aim of this modification is to ensure consistency. In the previous version, the moments were computed over a pop loop and a subcycle loop to obtain the most accurate **RHOQ_V**, **VX**, **VY** and **VZ** values corresponding to our distribution function. However, given that the **E** and **B** fields are fixed, is this approach really coherent? Furthermore, **computeMoments_V** has an internal loop over the population. This means that, when there is more than one population, the moments will be computed based on populations at different time steps. Furthermore, this approach can result in computation being performed twice, as the moments specific to the population (i.e. **pop.RHO_V**, **pop.V_V[0]**, **pop.V_V[1]** and **pop.V_V[2]**) will not change. This is more relevant when doing vAMR, because two populations can represent the same species.

## vlasovsolver/vlasovmover.h:

We have added the 3 new functions **RefinedOrderX**, **SmallRefinedOrderX** and **FixedGhost**. We have also added the boolean in **calculateAcceleration** that indicates if we should recompute the vAMR mesh or not. We set it as false by default.

	void calculateAcceleration(
	                           dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
	                           const Real dt,
	                           const bool ShouldRefined=false
	);

	void RefinedOrderX(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
			   const std::vector<CellID>& cells);

	void SmallRefinedOrderX(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
			   const std::vector<CellID>& cells);

	void FixedGhost(dccrg::Dccrg<SpatialCell,dccrg::Cartesian_Geometry>& mpiGrid,
			   const std::vector<CellID>& cells); 

## vlasiator.cpp:

We have added a true/false parameter in **calculateAcceleration**. This parameter is **ShouldRefined**, and if it’s true, we need to do verify everywhere the velocity refinement level. This parameter will be true at the initialisation and every **vamr_refineStep** for the iteration scheme. Otherwise, if we are at another step or if we are going backward in time because the timestep has changed, it’s false.

	if ( P::propagateVlasovAcceleration ) {
	  if(P::activateVamr && (P::tstep % P::vAMRrefineStep) == 0){
	    calculateAcceleration(mpiGrid,P::dt, true);
	  }else{
	    calculateAcceleration(mpiGrid,P::dt, false);
	  }
	  addTimedBarrier("barrier-after-ad just-blocks");
	   }else{
	     //zero step to set up moments _v
	     if(P::activateVamr && (P::tstep % P::vAMRrefineStep) == 0){
	       calculateAcceleration(mpiGrid, 0.0,true);
	     }else{
	       calculateAcceleration(mpiGrid, 0.0,false);
	     }
	   }

