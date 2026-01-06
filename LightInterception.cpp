#include "RadiationModel.h"
#include "Visualizer.h"
#include "SolarPosition.h"
#include <fstream>
#include <iostream>

using namespace std;
using namespace helios;

int main(int argc, char *argv[]){

    //---- inputs ----//
    int UTC = std::stoi(argv[1]);             //hours from UTC
    float latitude = std::stof(argv[2]);   //latitude in degrees
    float longitude = std::stof(argv[3]); //longitude in degrees
    Date date(std::stoi(argv[4]),std::stoi(argv[5]),std::stoi(argv[6]));     //current date

    float pressure = std::stof(argv[7]); //atmospheric pressure (Pa)
    float temperature = std::stof(argv[8]); //air temperature (K)
    float humidity = std::stof(argv[9]);    //relative humidity (-)
    float turbidity = std::stof(argv[10]);  //atmospheric turbidity coeff (-)
    //----------------//

    Context context; //Initialize Context

    std::vector< uint > pc1,pc2,pc3,pc4;
    pc1 = context.loadPLY(argv[11],
                          make_vec3(0,0,0),0,
                          nullrotation, RGB::black,"ZUP");
    pc2 = context.loadPLY(argv[12],
                          make_vec3(0,0,0),0,
                          nullrotation, RGB::black,"ZUP");
    pc3 = context.loadPLY(argv[13],
                          make_vec3(0,0,0),0,
                          nullrotation, RGB::black,"ZUP");
    pc4 = context.loadPLY(argv[14],
                          make_vec3(0,0,0),0,
                          nullrotation, RGB::black,"ZUP");

    // add some geometry
    context.addTile( make_vec3(0,0,0), make_vec2(10,10), make_SphericalCoord(0,0), make_int2(500,500) );

    context.addSphere( 50, make_vec3(0,0,2), 1 );

    // --- 2. Initialize the solar position model --- //

    SolarPosition solarposition( UTC, latitude, longitude, &context ); //initialize the solar position model

    // --- 3. Initialize the radiation model --- //

    RadiationModel radiation( &context ); //initialize the radiation model

    uint SunSource = radiation.addCollimatedRadiationSource(); //add the source (sun), we'll set it's direction later

    radiation.addRadiationBand("PAR");
    radiation.setDirectRayCount("PAR",std::stof(argv[15])); //set the ray count for source
    radiation.disableEmission("PAR");

    radiation.updateGeometry();

    // --- 4. Loop over various hours of the day (7:00 thru 21:00) --- //

    context.setDate( date ); //set the date, which will not change

    std::ofstream outfile(argv[16],ios::app);
    outfile << "time\tpc1\tpc2\tpc3\tpc4" << std::endl;

    for( int hour=7; hour<22; hour++ ){

        // Set the current time and calculate the associated sun direction --- //

        context.setTime(0,hour); //set the current time for this iteration

        //Set the correct sun position for the current date, time, latitude, etc.
        vec3 sdir = solarposition.getSunDirectionVector(); //get the solar direction from plug-in
        radiation.setSourcePosition( SunSource, sdir ); //set the radiation source direction in radiation model

        // Calculate incoming solar fluxes for the current time --- //

        //Calculate the clear-sky direct and diffuse solar flux for the current date, time, latitude, etc.
        float Rflux = solarposition.getSolarFlux( pressure, temperature, humidity, turbidity );
        float fdiff = solarposition.getDiffuseFraction( pressure, temperature, humidity, turbidity ); //fraction of Rflux that is diffuse
        radiation.setSourceFlux( SunSource, "PAR", Rflux*(1-fdiff) ); //set the direct flux: Rflux*(1-fdiff)
        radiation.setDiffuseRadiationFlux( "PAR", Rflux*fdiff ); //set the diffuse flux: Rflux*fdiff

        // Run the model --- //
        radiation.runBand("PAR");

        float PAR_pc1;
        context.calculatePrimitiveDataAreaWeightedSum( pc1, "radiation_flux_PAR", PAR_pc1 );
        float PAR_pc2;
        context.calculatePrimitiveDataAreaWeightedSum( pc2, "radiation_flux_PAR", PAR_pc2 );
        float PAR_pc3;
        context.calculatePrimitiveDataAreaWeightedSum( pc3, "radiation_flux_PAR", PAR_pc3 );
        float PAR_pc4;
        context.calculatePrimitiveDataAreaWeightedSum( pc4, "radiation_flux_PAR", PAR_pc4 );

        outfile << hour << "\t"<<PAR_pc1<<"\t" <<PAR_pc2<<"\t" <<PAR_pc3<<"\t" <<PAR_pc4<<"\t" << std::endl;
    }//end loop over time
    outfile.close();
}

