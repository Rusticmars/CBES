# -*- coding: utf-8 -*-
"""
 Program written by Nicholas Pike
 Created on: 5-Oct-2015
 
 Propose : 
          To numerically calculate the transport properties of a material 
          assuming one knows information about the band structure, relaxation
          times,and electron-phonon interaction.  Currently this program 
          calculates the Onsager matrix element and uses that information to
          determine the thermoelectric coefficients.

 Version :
          0.0.0 -- Calculates the thermoelectric coefficients for electrons and
          for phonons with and without electron-phonon coupling. Data can be
          read in from DFT calculations or quantities can be calculated from 
          models such as Monkhurst-pack for generation of k-points, k dot p 
          hamiltonians for calculation of electron energies, two band phonon 
          models, and various relaxation models found in the literature.

 Modules :
          cbes_timer.py       - contains the programs internal timer structure
          energy_calls.py     - contains all modules that calculate the energy 
                                of the system
          file_manager.py     - reads and creates files
          grid_config.py      - creates the electron and phonon grids
          grid_generator.py   - finds and stores the reduced grid
          input_check.py      - checks input file 
          parallel_calls.py   - calls all parallelized calculations
          relaxation_times.py - calculates and determines all relaxations times
          transport_coeffs.py - calculates transport coefficients          
    
"""
#Main program wrapped in an if statement for windowns machines, other types of 
#operating systems do not require this.

if __name__ == '__main__':
    #declare important information
    __author__     = 'Nicholas Pike'
    __copyright__  = 'none'
    __credits__    = 'Matthieu Verstraete and Matteo Giantomassi'
    __license__    = 'none'
    __version__    = '0.0.0'
    __maintainer__ = 'Nicholas Pike'
    __email__      = 'Nicholas.pike@ulg.ac.be'
    __status__     = 'development'
    __date__       = 'October 2015'
    
    # Load and import python based code
    import time 
    import sys
    import multiprocessing as mp
    
    #load and import CBES distribution
    import energy_calls as ec
    import file_manager as fm
    import input_check as ic
    import grid_generator as gg
    import grid_config as gc
    import parallel_calls as pc
    import transport_coeffs as tc
    
    t0 =time.time() 
    """
    The following command will determine if this program is run using the command line
    or from SPYDER.  If it is run from command line the user must input the name of
    input file, output file, and log file.  If the user uses SPYDER then default 
    values for the names of the files are used.  The program will also check and 
    rename the log and output file as necessary if they already exist.
    """
    
    #Checks if you are using a windows machine (using Spyder) or a linux machine 
    # If using Spyder, the following files are looked for by the program
    infile,max_core_number = ic.CHECKRUNTYPE('tfiles')
    
    # Declare constants and input parameters for the material being calculated which 
    # are read from a user supplied input file.
    vrs,commands,filesin,fill = ic.READ_INPUT(infile)
    fm.PRINT_HEADER(commands,infile,filesin)
    
    """
    Starts an infinite loop waiting for the file to be read.  This determines which 
    calculation to run.  Internal to each choice is a set of statements which 
    calculates the coefficients based on the users choice in the input file.
    """       
    loop =True    #boolean for menu options
    while loop:
#_______________________CHOICE ZERO_______________________________  
        if commands[0] == 0:
            """
            If the input variable tycalc = 0 then the program will exit without 
            calculating or checking any input variables.
            """
            break
#_______________________CHOICE ONE,TWO________________________________
        elif commands[0] == 1 : #Thermoelectic coefficents of electrons
            """
            If the input variable tycalc = 1 then the program determines the Onsager
            coefficients as a function of temperature for the change in occupation 
            from model calculations
            """        
            # Check if the user input file contains the correct variables for this calculation.
            loop = ic.PRINT_VARCHECK(commands,vrs,filesin)        
            """
            This command will kill the calculation if the proper input variables are 
            not used for this particular calculation.
            """
            # Determine the k-point grid and q grid used in the calculation from abinit 
            # data or from a monkhurst-pack algroithm with a user input size.
            kpt  = gg.KPOINT_GRID(vrs,commands,filesin)
        
            # Determine the method in which the energy and velocity are calculated either 
            # from abinit data, or from an analytic model for both the electrons and phonons.
            engy,vec,nbands,omenergy,pvec,qbands = ec.GET_ENERGY_CALCS(vrs,
                                                                       commands,
                                                                       kpt,
                                                                       filesin)  
            
            # Calculate the chemical potential.  This process runs in parallel across 
            # temperature.       
            chemT    = pc.chemical_calc(vrs,commands,kpt,engy,nbands,filesin)
                       
            # Determine the reduced k-point grid with the associated energies and velocities 
            # by checking that the k-point corresponds on an energy near the Fermi-energy.
            # Calculates grids in parallel to reduce the overall calculation time.
            pool   = mp.Pool(processes=max_core_number)
            first  = pool.apply_async(gc.GRID_CONFIGT,[vrs,commands,kpt,engy,
                                                       vec,nbands,chemT[0],
                                                       filesin])
            second = pool.apply_async(gc.PHON_GRID_CONFIGT,[vrs,commands,kpt,
                                                            omenergy,pvec,
                                                            qbands,filesin])
          
            grid           = first.get()
            phon_grid      = second.get()
            
            #check if there are enough kpts to continue
            if grid.shape[0] <10:
                fm.print_log(filesin,'','Restart calculation with larger grid or \n'\
                             'a more accurate value of nval.')
                sys.exit()
       	    
            # Now loop over temperature in parallel and calculate the Onsager coefficients.  
            onsager_coeffs0,onsager_coeffs1 = tc.T_LOOP(vrs,commands,filesin,
                                                        kpt,grid,phon_grid,
                                                        omenergy,pvec,nbands,
                                                        qbands,chemT)

            # Now we calculate the transport coefficient and then plot and save the results.  
            tc.TRANSPORT_COEFFS(vrs,commands,chemT,onsager_coeffs0,onsager_coeffs1,filesin)

            # Calculation complete, print out references, time taken, variables, and footer
            t1 =time.time()
            totalt= t1-t0    
            fm.PRINT_FOOTER(vrs,commands,filesin,nbands,qbands,totalt)
            break   
        
        elif commands[0] == 3:
            """
            Data read from json file and used to calculate the electronic
            thermoelectric properties.
            """
            # For a json calculation some input variables are set to specific 
            # values to make the input file easier to read. That information is 
            # set by the following command
            vrs,commands,filesin,kpt,engy,vec,nbands,omenergy,pvec,qbands = ic.READ_JSON(infile,vrs,
                                        commands,filesin)
            
            # By reading the json file, we are actually doing several parts of
            # the calculation  normally done by different commands.  Therefore, 
            # in what follows, we will skip several sections of code.
        
            # Check that input variables are correct
            loop = ic.PRINT_VARCHECK(commands,vrs,filesin) 
                    
            # Calculate the chemical potential.  This process runs in parallel across 
            # temperature.      
            chemT = pc.chemical_calc(vrs,commands,kpt,engy,nbands,filesin)
                                    
            # Determine the reduced k-point grid with the associated energies and velocities 
            # by checking that the k-point corresponds on an energy near the Fermi-energy.
            grid      = gc.GRID_CONFIGT(vrs,commands,kpt,engy,vec,nbands,chemT[0],filesin)
            phon_grid = gc.PHON_GRID_CONFIGT(vrs,commands,kpt,omenergy,
                                 pvec,qbands,filesin)
            # check if there enough kpts to continue
            if grid.shape[0]<10:
                fm.print_log(filesin,'','Restart calculation with larger grid or \n'\
                             'a more accurate value of nval.')
                sys.exit()
                 

            
            # Now loop over temperature in parallel and calculate the Onsager coefficients.  
            onsager_coeffs0,onsager_coeffs1 = tc.T_LOOP(vrs,commands,filesin,
                                                        kpt,grid,phon_grid,
                                                        omenergy,pvec,nbands,
                                                        qbands,chemT)

            # Now we calculate the transport coefficient and then plot and save the results.  
            tc.TRANSPORT_COEFFS(vrs,commands,chemT,onsager_coeffs0,onsager_coeffs1,filesin)

            # Calculation complete, print out references, time taken, variables, and footer
            t1 =time.time()
            totalt= t1-t0    
            fm.PRINT_FOOTER(vrs,commands,filesin,nbands,qbands,totalt)
            break
            
        elif commands[0] == 4:
            """
            Data read in from the netcdf file from abinit data is used to calculate
            the electronic and phonon thermoelectric properties.
            """
            # To take data from abinit, we need to open the correct netcdf files
            # one for electrons and one for phonons, and use that information to 
            # calculate the thermoelectric coefficients
            vrs,commands,filesin,kpt,engy,vec,nbands,omenergy,pvec,qbands = ic.READ_NETCDF(infile,vrs,
                                            commands,filesin)
            
            # By reading in the netcdf file we are doing several parts of the 
            # the calculation normally done with different commands. Therefore, 
            # in what follows, we will skip several sections of code associated with these 
            # commands.
            
            # Check that input variables are correct
            loop = ic.PRINT_VARCHECK(commands,vrs,filesin)
            
            # Calculate the chemical potential.  This process runs in parallel across 
            # temperature.      
            chemT = pc.chemical_calc(vrs,commands,kpt,engy,nbands,filesin)
                                    
            # Determine the reduced k-point grid with the associated energies and velocities 
            # by checking that the k-point corresponds on an energy near the Fermi-energy.
            pool   = mp.Pool(processes=max_core_number)
            first  = pool.apply_async(gc.GRID_CONFIGT,[vrs,commands,kpt,engy,
                                                       vec,nbands,chemT[0],
                                                       filesin])
            second = pool.apply_async(gc.PHON_GRID_CONFIGT,[vrs,commands,kpt,
                                                            omenergy,pvec,
                                                            qbands,filesin])
          
            grid           = first.get()
            phon_grid      = second.get()
            
            # check if there enough kpts to continue
            if grid.shape[0]<10:
                fm.print_log(filesin,'','Restart calculation with larger grid or \n'\
                             'a more accurate value of nval.')
                sys.exit()
                 
            
            # Now loop over temperature in parallel and calculate the Onsager coefficients.  
            onsager_coeffs0,onsager_coeffs1 = tc.T_LOOP(vrs,commands,filesin,
                                                        kpt,grid,phon_grid,
                                                        omenergy,pvec,nbands,
                                                        qbands,chemT)

            # Now we calculate the transport coefficient and then plot and save the results.  
            tc.TRANSPORT_COEFFS(vrs,commands,chemT,onsager_coeffs0,onsager_coeffs1,filesin)

            # Calculation complete, print out references, time taken, variables, and footer
            t1 =time.time()
            totalt= t1-t0
            fm.PRINT_FOOTER(vrs,commands,filesin,nbands,qbands,totalt)
            break

        elif commands[0] == 5:
            """
            Data read from a dftcontrol-produced Fermi_surface eigenvalue
            grid (.npz, see fsgridloc) is used to calculate the electrical
            conductivity (zeroth-order Onsager coefficient only -- no
            phonon-drag correction, no ABINIT netCDF/abipy dependency).
            Pair with tyeng 7, tyerlax 7 (constant relaxation time,
            tauconst), and tycpl 0.
            """
            vrs,commands,filesin,kpt,engy,vec,nbands,omenergy,pvec,qbands = ic.READ_FERMI_SURFACE_GRID(
                infile,vrs,commands,filesin)

            # Check that input variables are correct
            loop = ic.PRINT_VARCHECK(commands,vrs,filesin)

            # Calculate the chemical potential. With chempottype 1 this is
            # just the fixed value (fixedchem) -- the DFT-converged Efermi
            # dftcontrol already wrote into the tfile -- not a doping/
            # density self-consistency search.
            chemT = pc.chemical_calc(vrs,commands,kpt,engy,nbands,filesin)

            # Determine the reduced k-point grid (near the fixed chemical
            # potential) and a placeholder (essentially empty) phonon grid,
            # since this mode never supplies phonon energies/velocities --
            # see PHON_GRID_CONFIGT's own handling of qbands=0.
            pool   = mp.Pool(processes=max_core_number)
            first  = pool.apply_async(gc.GRID_CONFIGT,[vrs,commands,kpt,engy,
                                                       vec,nbands,chemT[0],
                                                       filesin])
            second = pool.apply_async(gc.PHON_GRID_CONFIGT,[vrs,commands,kpt,
                                                            omenergy,pvec,
                                                            qbands,filesin])

            grid           = first.get()
            phon_grid      = second.get()

            # check if there are enough kpts to continue
            if grid.shape[0] <10:
                fm.print_log(filesin,'','Restart calculation with larger grid or \n'\
                             'a more accurate value of nval.')
                sys.exit()

            # Now loop over temperature in parallel. With tycpl 0 (required
            # for this mode), T_internal() only calls OnsagerT() (zeroth
            # order) -- OnsagerT1()/phonon-drag are never invoked, so the
            # empty phonon grid above is never actually used for anything
            # beyond passing shape checks.
            onsager_coeffs0,onsager_coeffs1 = tc.T_LOOP(vrs,commands,filesin,
                                                        kpt,grid,phon_grid,
                                                        omenergy,pvec,nbands,
                                                        qbands,chemT)

            # Now we calculate the transport coefficient and then plot and save the results.
            # Note: kappaph*/phondrag outputs are not meaningful in this
            # mode (no real phonon data) -- only *cond*/*mobility*/*seeb*
            # zero-order outputs should be trusted.
            tc.TRANSPORT_COEFFS(vrs,commands,chemT,onsager_coeffs0,onsager_coeffs1,filesin)

            # Calculation complete, print out references, time taken, variables, and footer
            t1 =time.time()
            totalt= t1-t0
            fm.PRINT_FOOTER(vrs,commands,filesin,nbands,qbands,totalt)
            break


#_________________________ DEFAULT OPTION________________________
        else:
            fm.print_log(filesin,'warning','You have selected an invalid option for'\
                                    ' tycalc.  Please try again.')
            break 
