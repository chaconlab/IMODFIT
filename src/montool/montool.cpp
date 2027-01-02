/***************************************************************************
                          main.cpp  -  description
                             -------------------
    begin                : Wed Sep 22 18:08:48 CEST 2004
    copyright            : (C) 2004 by Jose Ignacio Garzon
    email                :
 ***************************************************************************/

/***************************************************************************
 *                                                                         *
 *   This program is free software; you can redistribute it and/or modify  *
 *   it under the terms of the GNU General Public License as published by  *
 *   the Free Software Foundation; either version 2 of the License, or     *
 *   (at your option) any later version.                                   *
 *                                                                         *
 ***************************************************************************/
#include <iostream>
#include <libvolume/include/floatops.h>
#include <libvolume/include/vlvolume.h>
#include <libnma/include/nma.h> // Mon's NMA (Cartesian+Dihedral) library
#include <cli/CmdLine.h>

using namespace TCLAP;

bool debug = false;
char in_pdb[500],in_map[500],name[500];
bool mon_switch = false;
bool crop_switch = false;
float crop_thr = 0.0; // Crop threshold to define new map size
int pad = 0; // Crop's padding
bool thr_switch = false;
bool pad_switch = false;
bool resize_switch = false;
bool bb_switch = false;
bool table_switch = false;
bool segment_switch = false;
float resolution,threshold;
int padx=0,pady=0,padz=0; // padding...

// Threshold and/or crop the target map (--thr, --crop); the map is replaced in place.
static void thresholdAndCropTarget(vlVolume *&map)
{
	// Threshold Target Map
	if(thr_switch)
	{
		FOPS::threshold( map, threshold );
		if(debug)
			cout << "montool> Applied threshold to Target Volume: " << threshold << endl;
	}

	// Crop Target Map
	if(crop_switch)
	{
		map=FOPS::cropad( map, crop_thr, pad, true);
		if(debug)
			cout << "montool> Cropped Target Volume" << map->dim() << " using " << crop_thr << " threshold and " << pad << " padding." << endl;
	}
}

// Resize <map2> to the box of <map> (--resize) and write it to <name>; exits.
static void resizeTargetMap(vlVolume *map, vlVolume *map2)
{
	vlPoint3f Rmax,Tmax; // Corner positions (real space)
	vlPoint3f Rorig, Torig; // Target and Initial map origins.
	vlPoint3f pmin,pmax; // New Map corner positions
	vlDim Tdim = map->dim();
	vlUnit Tvox = map->units();
	map->getPosition(&Torig);
	Tmax.x( (float)Tdim.x() * (float)Tvox.x() + Torig.x() );
	Tmax.y( (float)Tdim.y() * (float)Tvox.y() + Torig.y() );
	Tmax.z( (float)Tdim.z() * (float)Tvox.z() + Torig.z() );

	// Origin (min corner)
	pmin.x( Torig.x() );
	pmin.y( Torig.y() );
	pmin.z( Torig.z() );
	//      // Max corner
	pmax.x( Tmax.x() );
	pmax.y( Tmax.y() );
	pmax.z( Tmax.z() );

	map2 = FOPS::resize(map2,pmin,pmax,true);
	if( debug ) cout << "montool> Re-sized Target Map (map2) " << map2->dim() << endl;

	FOPS::writeFile(map2,name);
	delete map2;
	delete map;
	exit(0);
}

// Projects the model into a map sized like the target, kernel-filters it and
// prints the correlation with the target (--table or default mode).
static void correlateModelWithTarget(vlVolume *map)
{
	float value2;
	// Computing Gaussian Kernel (filtering)
	if(debug) cout<<"pdb2map> Kernel filter"<<endl;
	float *kernel;
	int dim_vox;
	if(debug) cout<<"pdb2map> Electronic Density "<<FOPS::calc_total(map)<<endl;
	int sigma_factor = 3;
	if(debug) printf("pdb2map> Kernel filter (resolution= %f)\n",resolution);
	FOPS::compute_kernel_Gaussian(&kernel,&dim_vox,map->units().x(),resolution, sigma_factor);
	// Padding Target Map ( to match "montool's" correlation )
	map = FOPS::padVolume( map , vlDim( (dim_vox-1)/2, (dim_vox-1)/2,  (dim_vox-1)/2) ); // a new map: the caller keeps its own
	if(debug) cout << "montool> Padded Target Volume size " << map->dim() << endl;

	// MODEL MAP
	Macromolecule *pdb;
	pdb = new Macromolecule("model");
	pdb->readPDB(in_pdb);
	if(debug) printf("pdb2map>\npdb2map> Read pdb: %s\n",in_pdb);

	// Full or 3BB2R atomic model????
	if(debug) printf("montool> Projecting PDB into a map sized like the target one)\n");
	vlVolume *dummy = new vlVolume( map ); // makes copy from target map
	dummy->clear(0);
	vlVolume *map_pdb = new vlVolume( dummy ); // makes copy from dummy map
	pdb->project_Real( dummy ); // projects without moving or creating volume either



	// PDB MAP FILTRATION
	if(debug) printf("montool> Convoluting Model Volume (kernel size = %d)\n",dim_vox);
	map_pdb=FOPS::convoluteK_nopad(dummy,map_pdb,kernel,dim_vox);
	if(debug) cout << "montool> PDB Model Volume size " << map_pdb->dim() << endl;

	// bug 20/10/2009
	value2=FOPS::correlation_frame(map,map_pdb,dim_vox,false);
	printf("%8.6f ",value2);
	if(debug) printf("\n");

	delete map; // the padded copy
	delete dummy;
	delete map_pdb; // convoluteK_nopad() filled and returned it
	delete pdb;
	free(kernel);
}

int main(int argc, char *argv[])
{
	void parseOptions(int argc, char** argv);
	parseOptions(argc,argv);

	// Initialize aminoacids
	init_aminoacids();

	if(segment_switch)
	{
		Macromolecule *mol;
		mol = new Macromolecule("model");
		mol->readPDB(in_pdb);
		printf("montool>\nmontool> Readed pdb: %s\n",in_pdb);

		vlVolume *map = FOPS::readFile(in_map); // Reads input map
		cout << "montool> Target Volume size (Reference)" << map->dim() << endl;
		vlVolume *map2 = new vlVolume( map );

		map2->clear(0);
		mol->project_Real( map2 ); // projects PDB into a volume with the same size as input one

		// Computing Gaussian Kernel (filtering)
		printf("pdb2map> Kernel filter (resolution= %f)\n",resolution);
		float *kernel;
		int dim_vox;
		int sigma_factor = 3;
		FOPS::compute_kernel_Gaussian(&kernel,&dim_vox,map2->units().x(),resolution, sigma_factor);
		// pading pdb-map
		map2 = FOPS::padVolume( map2 , vlDim( (dim_vox-1)/2, (dim_vox-1)/2,  (dim_vox-1)/2), true ); // true: deletes the unpadded map
		// also padding the original (initial) map (in order both maps share the same indexing)
		map = FOPS::padVolume( map , vlDim( (dim_vox-1)/2, (dim_vox-1)/2,  (dim_vox-1)/2), true );
		cout << "montool> Padded Target Volume size " << map2->dim() << endl;

		// PDB MAP FILTRATION
		printf("montool> Convoluting Model Volume (kernel size = %d)\n",dim_vox);
		vlVolume *dummy = new vlVolume( map2 ); // makes copy from target map
		dummy->clear(0);
		map2 = FOPS::convoluteK_nopad(map2,dummy,kernel,dim_vox,true); // returns "dummy"; true deletes the unfiltered map
		cout << "montool> PDB Model Volume size " << map2->dim() << endl;

		// Getting voxel values form Initial Map, but only from the equivalent voxels
		// in pdb-map above "threshold"
		float *container= (float*)map->getVoxelVoidPtr(vlPoint3ui(0,0,0));
		float *container2= (float*)map2->getVoxelVoidPtr(vlPoint3ui(0,0,0));

		vlStep step=map2->stepping();
		int stepx=step.x();
		int stepy=step.y();
		int stepz=step.z();
		vlDim dim=map2->dim();
		int frame=(dim_vox-1)/2;
		int offset;
		float voxel2;

		for(int i=frame;i<dim.x()-frame;i++)
			for(int j=frame;j<dim.y()-frame;j++)
				for(int z=frame;z<dim.z()-frame;z++)
				{
					offset = (i*stepx)+(j*stepy)+(z*stepz);
					voxel2= *(container2+offset); // 1st vol voxel
					if( voxel2 > threshold ) // "vol" >0 mask
					*(container2+offset) = *(container+offset); // asigning value from the original map
					else
						*(container2+offset) = 0.0; // asigning zero
				}

		map2 = FOPS::crop( map2, 0.0, true);
		cout << "montool> Cropped Target Volume" << map2->dim() << endl;

		if(pad_switch)
		{
			map2 = FOPS::padVolume( map2 , vlDim( padx, pady, padz ), true );
			cout << "montool> Padded Target Volume" << map2->dim() << endl;
		}

		FOPS::writeFile(map2,name);
		printf("montool> Written output map: %s\n",name);

		printf("montool> Successfull PDB-assisted segmentation!\n");
		delete map;
		delete map2;
		delete mol;
		free(kernel);
		exit(0);
	}

	//	// Convert a 3BB2R model into a 4BB one
	//		Macromolecule *mol;
	//
	//

	// TARGET MAP
	// Read Target Map
	vlVolume *map = FOPS::readFile(in_map);
	vlVolume *map2 = NULL; // needed by "resize"

	if(resize_switch)
		map2 = new vlVolume( map );

	if(debug)
		cout << "montool> Target Volume size (Reference)" << map->dim() << endl;

	if(!table_switch)
	{
		thresholdAndCropTarget(map);
	}

	if(pad_switch)
	{
		map = FOPS::padVolume( map , vlDim( padx, pady, padz ), true );
		if(debug)
			cout << "montool> Padded Target Volume" << map->dim() << endl;
	}

	if(resize_switch)
	{
		resizeTargetMap(map, map2);
	}

	if(crop_switch || pad_switch || thr_switch)
	{
		FOPS::writeFile(map,name);
		if( debug ) cout << "montool> Input map was cropped, padded or thresholded." << endl;
		delete map;
		delete map2;
		exit(0);
	}

	correlateModelWithTarget(map);
	delete map;
	delete map2;

	// Saving files

	////////////////////

}

void parseOptions(int argc, char** argv)
{
	string temp;
	chacon::CmdLine cmd("montool", "Normal modes of a PDB model against an EM map", "1.05" );

	try {
		//
		// Define required arguments no labeled
		//
		UnlabeledValueArg<string> Pdb("pdb","pdb input file (model)", true, "default","pdb_in");
		cmd.add( Pdb );

		UnlabeledValueArg<string> Map("map","map input file (target)", true, "default","map_in");
		cmd.add( Map );

		SwitchArg Debug("","debug", "Enables debugging output", true);
		cmd.add( Debug );
		ValueArg<float> Res("","res", "Sets the resolution to compute the correlation frame size (default = 10A)",false,10,"float");
		cmd.add( Res );
		ValueArg<float> Thr("","thr", "Thresholds the map at given level (map values below this threshold will be set to zero) (default = 0)",false,0.0,"float");
		cmd.add( Thr );

		ValueArg<int> Pad("","pad", "Crop's padding (the same for X,Y,Z axis, both + and -) (default=0)",false,0,"int");
		cmd.add( Pad );
		ValueArg<float> Crop("","crop", "Crop threshold to define new map size. Other options but --thr and --name, will be ignored. (default = 0)",false,0.0,"float");
		cmd.add( Crop );

		SwitchArg Resize("","resize", "Just resizes <map> using --thr and --padx,y,z to define the new size (other options, excepting --thr and --name, will be ignored)", true);
		cmd.add( Resize );

		ValueArg<int> PadX("","padx", "Just pads the map first (X-axis) (default=0)",false,0,"int");
		cmd.add( PadX );
		ValueArg<int> PadY("","pady", "Just pads the map first (Y-axis) (default=0)",false,0,"int");
		cmd.add( PadY );
		ValueArg<int> PadZ("","padz", "Just pads the map first (Z-axis) (default=0)",false,0,"int");
		cmd.add( PadZ );

		ValueArg<std::string> Name("","name", "Sets the output file name.",false,"map.ccp4","string");
		cmd.add( Name );

		SwitchArg BackBone("","bb", "Just idealizes the O-atoms positions from a 3BB2R-pdb; remaining options will be ignored. Output PDB will be <map_in>. Warning: C-terminal O-atoms will not be idealized!", true);
		cmd.add( BackBone );

		SwitchArg Table("","table", "Just computes cross-correlation between <map> and the kernel-filtered <pdb>. (same box as <map>) (check resolution input) (cropping and threshold", true);
		cmd.add( Table );

		SwitchArg Segment("","segment", "Segments an input <map> using a <pdb> filtered and thresholded map, finally it crops the new map (stored in <name>). Needed: threshold and resolution. Recomended to use padx,y,z to avoid a thight final box-size. Remaining options will be discarded.", true);
		cmd.add( Segment );

		// Parse the command line.
		cmd.parse(argc,argv);

		strcpy(in_pdb,((temp=Pdb.getValue()).c_str()));
		strcpy(in_map,((temp=Map.getValue()).c_str()));

		if(Debug.isSet())
			debug = true;

		crop_switch = Crop.isSet();
		crop_thr = Crop.getValue();
		pad = Pad.getValue();

		threshold = Thr.getValue();
		if(Thr.isSet())
			thr_switch = true;

		if(Resize.isSet())
			resize_switch = true;

		if(Table.isSet())
			table_switch = true;

		if(Segment.isSet())
		{
			segment_switch = true;
			if(!Res.isSet() || !Thr.isSet() )
			{
				printf("Please, introduce a valid Resolution and Threshold to perform segmentation.");
				exit(1);
			}
		}

		if( PadX.isSet() || PadY.isSet() || PadZ.isSet() )
		{
			pad_switch = true;
			padx = PadX.getValue();
			pady = PadY.getValue();
			padz = PadZ.getValue();
		}

		strcpy(name,((temp=Name.getValue()).c_str())); // Gets Basename

		if( BackBone.isSet() )
			bb_switch = true;

		resolution = Res.getValue();

	} catch ( ArgException& e )
	//    	{ fprintf(stderr,"Error: %s. Id: %s\n",e.error(),e.argId() ); }
	{ std::cout << "  Error->" << e.error() << " " << e.argId() << std::endl; }

}
