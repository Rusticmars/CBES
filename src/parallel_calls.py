# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 09:37:36 2016

@author: Nicholas Pike
@email : Nicholas.pike@ulg.ac.be

Purpose: Contains all the code necessary for paralization calls including 
         routines which determine the maximum number of cores that can be used.
         
Definations: deter_max_cores()
             chemical_calc()
             chem_at_T()
             parallel_over_temp()  
             T_internal()
             Parallel_kqgrid()
             create_kpgrid()
             parallel_bands()
             INTERNAL_VEC_CALCS

Import as: import parallel_calls as pc
"""
"""
================BEGIN MODULES===============
"""
def deter_max_cores(num_steps,max_core_number,filesin):
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
    
    Args: num_steps  - variable we wish to parallize over
    
    Output variable: max_cores  - maximum number of cores to use in this 
                                  calculation
                     max_loop   - maximum number of loops 

    Children: print_log()
    """  
    #The following information is required from the python distribution
    import numpy as np
    import file_manager as fm
        
    # Declare variables for later use:
    max_loops = 0
    
    # First, determine the number of cores that computer or machine has. This 
    # will determine the largest number of cores that can be used.
    num_cores = max_core_number 
    
    # Determine number of loops based on the number of max cores by dividing
    # the num_steps by the num_loops 
    num_loops = (float(num_steps)/float(num_cores))
    if isinstance(num_loops,int):
        max_cores = num_cores
        max_loops = num_loops
    else:
        max_cores = int(num_cores)
        max_loops = int(np.ceil(num_loops)) #will give one extra loop to run over
                    
    fm.print_log(filesin,'','Note that the program determined that %s cores will be used'\
                 '\n and that those cores will be looped over %s time(s).\n'
                 %(max_cores,max_loops))
    
    return max_cores, max_loops 
    
def chemical_calc(vrs,commands,kpt,engy,nbands,filesin):
    """
    Author: Nicholas Pike
    Email : nicholas.pike@ulg.ac.be
    
    To calculate the chemical potential as a function of temperature and the 
    user input electron density.This function will parallize the calculation over 
    a set number of computer cores.
    
    Args: vrs       - user supplied input variables
          command   - user supplied commands
          kpt       - k-point grid
                     
    Output: chem    - array of chemical potentials as a function of 
                                 temperature
   
    Children: chem_at_T()
              print_log()
              deter_max_cores()
    """
    #The following information is required from the python distribution
    import time
    import sys
    import os
    import cbes_timer as ct
    import numpy as np
    import file_manager as fm
    from functools import partial
    from multiprocessing import Pool
    import scipy.constants as sc
    J_to_ev = 1.0/sc.eV
    
    if commands[20] == 0.0:
        t_loop = time.time()
        Tstep   = int(commands[4])
        chem  = np.empty(shape=(Tstep))

        fm.print_log(filesin,'','Now calculating the chemical potential as a function '\
                        'of temperature.\n Parallelized over temperature steps.\n')
                        
        func_name = chem_at_T
              
        max_cores, max_loops = deter_max_cores(Tstep,commands[19],filesin)
        
        #print number of additional electrons per unit cell.
        fm.print_log(filesin,'','Doping corresponds to %s excess electrons per unit cell. \n'
                      %((vrs[21]+vrs[22]+vrs[37])*vrs[51]))
        fm.print_log(filesin,'','Unit Cell Volume: %s m^3 \n' %vrs[51])
        
        for i in range(max_loops):
            if (Tstep-i*max_cores)>= max_cores:
                iterable = range(i*max_cores,(i+1)*max_cores)
                func     = partial(func_name,vrs,commands,kpt,engy,nbands,filesin)
                pool     = Pool(processes=max_cores)
                output   = pool.map(func, iterable)
                for j in range(len(iterable)):
                    chem[i*max_cores+j]=output[j]
            else:
                iterable = range(i*max_cores,Tstep)
                func     = partial(func_name,vrs,commands,kpt,engy,nbands,filesin)
                pool     = Pool(processes=max_cores)
                output   = pool.map(func, iterable)
                for j in range(len(iterable)):
                    chem[i*max_cores+j]=output[j]
        # Using spyder to interactively use this program results in a error when 
        # the pool is closed.  This prevents problems on spyder but allows the code
        # to work from the command line
        if not any('SPYDER' in name for name in os.environ):
            pool.close()
            pool.join()
            
        fm.print_log(filesin,'','='*50)
        t_loop_fin = time.time()
        ct.time_out(t_loop_fin-t_loop,'partial',filesin) 
        
        #check for nan values in chem and print warning message if they are found
        if np.isnan(chem).any():
            fm.print_log(filesin,'WARNING','Calculated chemical potential contains NaN values.\n'\
                         'This indicates that either rhotol or kgrdsz are too low.\n'\
                         'Please change these settings before trying again.')
            sys.exit()
    
    elif commands[20] ==1:
        Tstep   = int(commands[4])
        chem  = np.empty(shape=(Tstep))
        chemlevel = vrs[52]
        fm.print_log(filesin,'','Setting chemical potential to a fixed constant.\n')
        chem[:] = chemlevel
        fm.print_log(filesin,'','Chemical potential now set to mu = %1.5e eV' %(chemlevel*J_to_ev))
    
    return chem
    
def chem_at_T(vrs,command,kpt,engy,nbands,filesin,index):
    """
    Author: Nicholas Pike
            Matthieu Verstraete
    Email : Nicholas.Pike@ulg.ac.be
    
    Calculates the chemical potential at each temperature using information 
    about the minimum and maxiumum energy, number of conduction bands, and 
    temperature
    
    Args:  vrs      - user input variables
           command  - user commands
           kpt      - array of k-points
           engy     - electron energies
           nbands   - number of electron bands
           filesin  - names of input and output files
           index    - index of temperature step
    
    Output variables: chem   - chemical potential at a fixed temperature
    

    Children: time_out()
              print_log()
    """
    #The following information is required from the python distribution
    import time
    import sys
    import file_manager as fm
    import cbes_timer as ct
    import numpy as np
    import transport_coeffs as tc
    import scipy.constants as sc
    kb = sc.k
    J_to_ev = 1.0/sc.eV
       
    t_loop = time.time()
    rho     = 0.0  #start value of density 
    Nk      = float(command[7]*command[8]*command[9])
    nval    = vrs[41]
    vol     = vrs[51] #unit cell volume
    density = -(vrs[21]+vrs[22]+vrs[37])/(8.0*np.pi**3)*(vrs[3][0]*vrs[3][1]*vrs[3][1]) + nval
              #this is the number of electrons per unit cell due to 
              #the fixed valence number (nval) and due to impurities etc 
              #(free electrons 21, impurity 22, neutral 37)
              #note that 8pi^3/abc comes from the discrete k-point grid
    rhotol  = vrs[39]
    chem    = None
 
    T       = tc.get_temperature(command,index)
    beta    = 1.0/(kb*T)
    #It should be possible to make this initial guess better
    # Work on this later.
    maxchem = np.amax(engy)
    minchem = np.amin(engy)
    
    rho     = 0.0                   #resets while statement
    itera   = 0
    
    if vol ==0:
        fm. print_log(filesin,'WARNING','Volume never calculated.')
        sys.exit()
    else:
        while np.abs(rho - density) > rhotol and itera <vrs[40]:
            itera +=1
            chemst = (maxchem+minchem)*0.5       
            intsum = 0.0
            chemin = chemst-10.0*kb*T
            chemax = chemst+10.0*kb*T
            for en in np.nditer(engy):
                if en < chemin:
                    intsum += 1.0
                elif en <= chemax:
                    intsum += 1.0/(1.0+np.exp(beta*(en-chemst)))
                else:
                    intsum += 0.0
                            
            rho = intsum*2.0/Nk # for spin
            
            if rho - density <= -rhotol :
                minchem = chemst  
            elif rho - density >= rhotol:
                maxchem = chemst 
            elif itera == vrs[40]:
                fm.print_log(filesin,'','Failed to find the chemical potential at T = '\
                             '%1.2eK.\n Last chemical potential was %1.4eV'\
                             'with tolreance%1.4e\n.' %(T,chemst*J_to_ev,
                                                        rhotol))
                break
            
            else: 
                fm.print_log(filesin,'','Tstep: %i on iteration %i has reached convergence:\n Chemical '\
                                'potential at T = %1.2e K is  %1.4e eV.\n The '\
                                'tolerance on this value is %1.4e.\n '\
                                %(index,itera,T,chemst*J_to_ev,rhotol))
                t_loop_fin = time.time()            
                ct.time_out(t_loop_fin-t_loop,'partial',filesin) 
                chem = chemst         #stores the value of the chem potential
                break                       # breaks loop statement 
    
    return chem


    
def parallel_over_temp(num_steps,vrs,commands,filesin,kpt,grid,phon_grid,
                       qptgrid,omenergy,nband,qband,chem):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Designed to determine the optimal number of cores to use for the calculation
    of the specified function based on the dimension of the arrays created by the 
    user supplied input variables.
    
    Input variables: num_steps    - dimension of variable that we want to parallize
                     func_name    - name of the function 
                     vrs          - user supplied variables
                     commands     - user input commands
                     filesin      - input file names
                     kpt          - k-point grid
                     grid         - electron grid
                     phon_grid    - phonon grid
                     qptgrid      - highly reduced qpoint grid
                     omenergy     - phonon energies
                     nband        - number of electron bands
                     qband        - number of phonon bands 
                     chem         - chemical potential
        
    Output variables: onsagerT  - array of onsager coefficients as a function 
                                  of temperature
    
    Children: T_internal()
              deter_max_cores()

    """
    #The following information is required from the python distribution
    import os
    import numpy as np
    import file_manager as fm
    from functools import partial
    from multiprocessing import Pool
    
    
    #Determine max number of cores and max number of loops
    max_cores,max_loops = deter_max_cores(num_steps,commands[19],filesin)
    onsager0 = np.empty(shape=(num_steps,6,3,3))
    onsager1 = np.empty(shape=(num_steps,6,3,3))
    func_name= T_internal
    
    fm.print_log(filesin,'','='*50)
    fm.print_log(filesin,'','\nNow calculating the Onsager Coefficents as a function'\
                    ' of temperature.\n Parallelized over temperature steps.\n')
                
    # Now, since we know the maximum number of cores and max number of loops
    # over that number of cores that the program needs to use, we can now 
    # run our function in parallel.      
       
    for i in range(max_loops):
        if (num_steps-i*max_cores)>= max_cores:
            iterable = range(i*max_cores,(i+1)*max_cores)
            func     = partial(func_name,vrs,commands,filesin,kpt,grid,
                               phon_grid,omenergy,qptgrid,chem,nband,qband)
            pool     = Pool(processes=max_cores)
            output   = pool.map(func, iterable)
            for j in range(len(iterable)):
                onsager0[i*max_cores+j]=output[j][0]
                onsager1[i*max_cores+j]=output[j][1]

        else:
            iterable = range(i*max_cores,num_steps)
            func     = partial(func_name,vrs,commands,filesin,kpt,grid,
                               phon_grid,omenergy,qptgrid,chem,nband,qband)
            pool     = Pool(processes=max_cores)
            output   = pool.map(func, iterable)
            for j in range(len(iterable)):
                onsager0[i*max_cores+j]=output[j][0]
                onsager1[i*max_cores+j]=output[j][1]
                
    # Using spyder to interactively use this program results in a error when 
    # the pool is closed.  This prevents problems on spyder but allows the code
    # to work from the command line                
    if not any('SPYDER' in name for name in os.environ):
        pool.close()
        pool.join()
        
    fm.print_log(filesin,'','='*50)

    return onsager0,onsager1
    
def T_internal(vrs,commands,filesin,kpt,grid,phon_grid,omenergy,qptgrid,chemT,nband,qband,index):
    """
    Author: Nicholas Pike nicholas.pike@ulg.ac.be
    
    Internal loop statement for temperature loop calculations.  This internal 
    loop will calculate the relaxation time at each temperature, using the 
    reduced grid, and then calculates the Onsager coefficients at a fixed
    temperature.
    
    Input variables: vrs       - user supplied variables for the calculation
                     commands  - list of file commands from user input
                     filesin   - list of input files
                     temp      - temperature
                     kpt       - kpoint gird
                     grid      - reduced grid of k-points
                     phon_grid - reduced grid of q-points
                     omenergy  - phonon energy array
                     qptgrid   - hightly reduced qpoint grid
                     chemT     - array of chemical potentials
                     qband     - number of phonon bands
                     nbands    - number of electron bands
                     index     - index of temperature step currently being calculated
    
    Output variables: output0  - array of zeroth order Onsager coefficients
                      output1  - array of first order Onsager coefficients

    Children: tauelec()
              tauphon()
              get_temperature()
              OnsagerT()
              OnsagerT1()
              time_out()
    """
    #The following information is required from the python distribution
    import time
    import transport_coeffs as tc
    import relaxation_times as rt
    import numpy as np
    import file_manager as fm
    import cbes_timer as ct
    
    t_loop  = time.time()
    T       = tc.get_temperature(commands,index)
    chem    = chemT[index]
    
    tau0    = np.zeros(shape=(len(grid),1)) #declare tau0

    # Determine the electrical and phonon relaxation times 
    numtauelec = len(commands[3])
    #tauelec is calculated as a rate!!
    for i in range(numtauelec):
        tau0 += rt.tauelec(vrs,commands,commands[3][i],grid,phon_grid,qptgrid,
                          filesin,omenergy,T,nband,qband,chem)
    # tau0 is legitimately exactly zero at a k-point with zero scattering
    # rate (e.g. Gamma for a deformation-potential-scattered VBM/CBM,
    # where relaxdefpot's explicit factor of k vanishes) -- telec=inf
    # there is the correct, intended value (OnsagerT's velocity-weighted
    # accumulation treats a zero-velocity k-point's contribution as zero
    # regardless of tau, so this inf is never actually used). Suppressing
    # only this specific, already-understood divide-by-zero rather than
    # every RuntimeWarning in this function.
    with np.errstate(divide='ignore'):
        telec = 1.0/tau0
        
    #For debugging 
    tauout = np.empty(shape=(grid.shape[0],4))
    for i in range(grid.shape[0]):
        tauout[i][0] = telec[i][0]
        tauout[i][1] = grid[i][7]
        tauout[i][2] = grid[i][8]
        tauout[i][3] = grid[i][9]        
        
    if commands[11] == "yes" and len(kpt) >=100:
        fm.Print_out(tauout,'electron_relaxation','w',T)
    #Debugging
        
    numtauphon = len(commands[14])
    tau0 = np.zeros(shape=(len(phon_grid),1)) #reset tau0

    #tauphon is calculated as a rate!!
    for j in range(numtauphon):
        tau0 += rt.tauphon(vrs,commands,commands[14][j],phon_grid,filesin,
                          omenergy,chem,T)
    tphon = 1.0/tau0
            
    #For debugging 
    tauout = np.empty(shape=(phon_grid.shape[0],4))
    for i in range(phon_grid.shape[0]):
        tauout[i][0] = tphon[i][0]
        tauout[i][1] = phon_grid[i][7]
        tauout[i][2] = phon_grid[i][8]
        tauout[i][3] = phon_grid[i][9]        
        
    if commands[11] == "yes" and len(kpt) >=100:
        fm.Print_out(tauout,'phonon_relaxation','w',T)
    #Debugging
    
    # Now calculate matrix elements
    output0 = np.zeros(shape=(6,3,3))
    output1 = np.zeros(shape=(6,3,3))
    
    if commands[21] == 0 :
        # Calculate all Onsager coefficients at the same time to the zeroth order
        onsager_out0 = tc.OnsagerT(vrs,commands,grid,phon_grid,telec,tphon,filesin,
                                   T,chem) 
        lee0 = onsager_out0[0][0][0]
        leq0 = onsager_out0[1][0][0]
        lqe0 = onsager_out0[2][0][0]
        lqq0 = onsager_out0[3][0][0]
        lqpq0 = onsager_out0[4][0][0]
        lqpe0 = onsager_out0[5][0][0]#No zero correction for this term        
        fm.print_log(filesin,'','At T = %s K the following values are calculated for '\
                        'the Onsager coefficients.\n Only the xx component '\
                        'printed.\n Lee0: %1.3e\n  Leq0: %1.3e\n Lqe0: '\
                        '%1.3e\n  Lqq0: %1.3e\n Lqpq: %1.3e\n  Lqpe: %1.3e\n'\
                        %(T,lee0,leq0,lqe0,lqq0,lqpq0,lqpe0))
        output0 = onsager_out0
        
    elif commands[21] == 1:
        # Calculate all Onsager coefficients at the same time to first order
        onsager_out0 = tc.OnsagerT(vrs,commands,grid,phon_grid,telec,tphon,filesin,
                                   T,chem)
        onsager_out1 = tc.OnsagerT1(vrs,commands,grid,qptgrid,telec,tphon,nband,
                                    qband,filesin,T,chem)
        
        #Now we add the two contributions together        
        lee0 = onsager_out0[0][0][0]
        leq0 = onsager_out0[1][0][0]
        lqe0 = onsager_out0[2][0][0]
        lqq0 = onsager_out0[3][0][0]
        lqpq0 = onsager_out0[4][0][0]
        lqpe0 = onsager_out0[5][0][0] #No zero correction for this term          
        lee1 = onsager_out1[0][0][0]
        leq1 = onsager_out1[1][0][0]
        lqe1 = onsager_out1[2][0][0]
        lqq1 = onsager_out1[3][0][0]
        lqpq1 = onsager_out1[4][0][0]
        lqpe1 = onsager_out1[5][0][0]
        fm.print_log(filesin,'','At T = %s K the following values are calculated for '\
                        'the Onsager coefficients.\n Only the xx component '\
                        'printed.\n Lee0: %1.3e  Lee1: %1.3e \n Leq0: %1.3e '\
                        'Leq1: %1.3e\n Lqe0: %1.3e  Lqe1: %1.3e\n Lqq0: %1.3e '\
                        'Lqq1: %1.3e\n Lqpq0: %1.3e  Lqpq1: %1.3e\n Lqpe0:'\
                        '%1.3e  Lqpe1: %1.3e\n'\
                        %(T,lee0,lee1,leq0,leq1,lqe0,lqe1,lqq0,lqq1,lqpq0,
                            lqpq1,lqpe0,lqpe1))

        output0 = onsager_out0
        output1 = onsager_out1
        
    else:
        print("WARNING: An error occured in parsing the order\n of the Onsager matrix elements.\n Contact the developer.")
        
    t_loop_fin= time.time()
    ct.time_out(t_loop_fin-t_loop,'partial',filesin)
    
    
    return  [output0,output1]


#def Parallel_kqgrid(vrs,commands,kpt,phon_grid,qbands,nbands,filesin):
#    """
#    Author: Nicholas Pike
#    Email : Nicholas.pike@ulg.ac.be
#    
#    Created to run the parallel calculation to determine the k+q grid and return
#    the full grid of k+q points.
#    
#    Input variables: vrs       - list of user supplied input variables
#                     commands  - list of user supplied commands
#                     kpt       - grid of reduced k-points
#                     phon_grid - grid of reduced q points
#                     
#    Output variables: grid    - grid of q and k points with phonon energies
#
#    Children: create_kpgrid() 
#              deter_max_cores()                    
#    """
#    #The following information is required from the python distribution
#    import numpy as np
#    import os
#    from functools import partial
#    from multiprocessing import Pool
#    
#    steps = len(kpt)
#    output = []
#    grid = np.empty(shape= (steps,qbands*steps,14))
#    func_name = create_kpgrid
#          
#    max_cores, max_loops = deter_max_cores(steps,commands[19],filesin)
#    
#    for i in range(max_loops):
#        if (steps-i*max_cores)>= max_cores:
#            iterable = range(i*max_cores,(i+1)*max_cores)
#            func     = partial(func_name,vrs,commands,kpt,qbands,phon_grid)
#            pool     = Pool(processes=max_cores)
#            output   = pool.map(func, iterable)
#            for j in range(len(iterable)):
#                grid[i*max_cores+j][:][:]=output[j]
#            
#        else:
#            iterable = range(i*max_cores,steps)
#            func     = partial(func_name,vrs,commands,kpt,qbands,phon_grid)
#            pool     = Pool(processes=max_cores)
#            output   = pool.map(func, iterable)
#            for j in range(len(iterable)):
#                grid[i*max_cores+j][:][:]=output[j]
#    # Using spyder to interactively use this program results in a error when 
#    # the pool is closed.  This prevents problems on spyder but allows the code
#    # to work from the command line                
#    if not any('SPYDER' in name for name in os.environ):
#        pool.close()
#        pool.join()
#        
#    return grid
#    
#def create_kpgrid(vrs,commands,kpt,qband,phon_grid,index):
#    """
#    Author: Nicholas Pike
#    Email : Nicholas.pike@ulg.ac.be
#    
#    Created to calculate the q grid in a parallel process by finding all the 
#    q points by substracting the reduced grid of k points from each other
#    
#    Input variables: vrs       - list of user supplied input variables                     
#                     commands  - user supplied commands
#                     kpt       - reduced k-point gird
#                     qband     - number of phonon bands
#                     phon_grid - reduced list of q-points with energy and 
#                                 velocities
#                     index     - index of the k point
#    
#    Output variables: kplusgrid  - grid of a points for each k point
#    
#    Children: phon_energy_calc()                  
#    """
#    #The following information is required from the python distribution
#    import numpy as np
#    import energy_calls as ec
#    
#    q  = kpt.shape[0]
#    kplusgrid = np.empty(shape = (q*qband,14))
#    
#    #the k point we are interested in is 
#    kvec =np.array([kpt[index][0],kpt[index][1],kpt[index][2]])
#    
#    #This function is different if reading the phonon energies from an input
#    #file as these energies cannot be recalculated as we do for the case of a 
#    # model calculation    
#    if commands[15]  == 2:
#        c=0 #counts length of kplusgrid
#        for j in range(q):
#            kprime = np.array([kpt[j][0],kpt[j][1],kpt[j][2]])
#            qvec = kvec-kprime
#            breakout = 0 #stops the next for loop
#            #now that we have the q point we need to find the corresponding q
#            #point in the reduced phon_grid
#            for i in range(phon_grid.shape[0]):
#                qpoint = np.array([phon_grid[i][0],phon_grid[i][1],\
#                                   phon_grid[i][2]])           
#                if breakout == qband: #since we are looking at an individual q
#                                      #point, there are qband frequencies 
#                                      #corresponding to this point.  Once we 
#                                      #find those points, we can stop looking
#                    break
#                
#                elif np.array_equal(qpoint,qvec):
#                    #save kp-point
#                    kplusgrid[c][0] = kprime[0]
#                    kplusgrid[c][1] = kprime[1]
#                    kplusgrid[c][2] = kprime[2]
#                    #save energy of kp point
#                    kplusgrid[c][3] = kpt[j][3]
#                    #save velocity of kp point
#                    kplusgrid[c][4] = kpt[j][4]
#                    kplusgrid[c][5] = kpt[j][5]
#                    kplusgrid[c][6] = kpt[j][6]
#                    #save q-point
#                    kplusgrid[c][7] = qvec[0]
#                    kplusgrid[c][8] = qvec[1]
#                    kplusgrid[c][9] = qvec[2]
#                    #save q-point frequency
#                    kplusgrid[c][10] = phon_grid[i][3]
#                    #save q-point velocity
#                    kplusgrid[c][11] = phon_grid[i][4]
#                    kplusgrid[c][12] = phon_grid[i][5]
#                    kplusgrid[c][13] = phon_grid[i][6]
#                                        
#                    c+=1 #increments for building array
#                    breakout +=1 #increments breakout
#                else: 
#                    kplusgrid[c][:] = 0.0
#            
#        kplusgrid.resize((c,14),refcheck =False) #resizes grid since it should 
#                                                 #be less than the original 
#                                                 #allocation
#        
#    else:
#        # Now determine the q points and build a grid of these 
#        #points to calculate the phonon energies for these points
#        c=0 #counts length of kplusgrid
#        for j in range(q):
#            kprime = np.array([kpt[j][0],kpt[j][1],kpt[j][2]])
#            qvec = kvec-kprime
#            #At this point we have three arrays a k point array, a kprime 
#            #array, and a q point array.   
#        
#            #Now we need to find the corresponding phonon energy and velocity
#            #of that q point.
#            fill = '' #to fill a space
#            phon,vec,qband = ec.PHON_ENERGY_CALC(vrs,commands,qvec,fill)
#            
#            #make an array of all the data.
#            for i in range(qband):
#                #save kp-point
#                kplusgrid[c][0] = kprime[0]
#                kplusgrid[c][1] = kprime[1]
#                kplusgrid[c][2] = kprime[2]
#                #save energy of kp point
#                kplusgrid[c][3] = kpt[j][3]
#                #save velocity of kp point
#                kplusgrid[c][4] = kpt[j][4]
#                kplusgrid[c][5] = kpt[j][5]
#                kplusgrid[c][6] = kpt[j][6]
#                #save q-point
#                kplusgrid[c][7] = qvec[0]
#                kplusgrid[c][8] = qvec[1]
#                kplusgrid[c][9] = qvec[2]
#                #save q-point frequency
#                kplusgrid[c][10] = phon[i]
#                #save q-point velocity
#                kplusgrid[c][11] = vec[2*i+0]
#                kplusgrid[c][12] = vec[2*i+1]
#                kplusgrid[c][13] = vec[2*i+2]
#            
#                c+= 1 #increments for building array
#                            
#        kplusgrid.resize((c,14),refcheck =False) #resizes grid since it should 
#                                                 #be less than the original 
#                                                 #allocation
#                        
#        
#    return kplusgrid




