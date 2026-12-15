# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 09:35:43 2016

@author: Nicholas Pike
@email : Nicholas.pike@ulg.ac.be

Purpose: All modules related to finding and storing the reduced or combined 
         k-point and q-point lists are found within this defination.
         
Definations: KPGRID_CONFIGT()
             search_phon_grid()
             GRID_CONFIGT()             
             PHON_GRID_CONFIGT()
             
             
         
Import as: import grid_config as gc
"""
"""
================ BEGIN MODULES===================
"""

#def KPGRID_CONFIGT(vrs,command,kpt,phon_grid,qbands,nbands,filesin):
#    """
#    Author: Nicholas Pike
#    Email : Nicholas.pike@ulg.ac.be
#        
#    This defination generates a grid of q points and k' points for any process 
#    that neededs both phonons and electrons. This calculation calls a double 
#    loop over the reduced k-points to find every q point that connects the 
#    reduced k-points.
#    
#    Input variables: vrs       - user supplied input variables
#                     command   - user supplied input commands
#                     kpt       - the reduced k-point grid
#                     phon_grid - grid of reduced phonon points
#                     qbands    - number of phonon bands
#    
#    Output variables: qgrid    - array of q points, k points, and phonon 
#                                 energies
#    
#    Children: Parallel_kqgrid
#              time_out()
#    """
#    #The following information is required from the python distribution
#    import time
#    import file_manager as fm
#    import cbes_timer as ct
#    import parallel_calls as pc
#    
#    t_loop = time.time()
#    #First create a new grid of q points by subtracting every k-point from 
#    # every other k point
#        
#    fm.print_log(filesin,'','Calculating the k+q grid.\n This may take a few minutes'\
#                    '...\n')
#    
#    qgrid = pc.Parallel_kqgrid(vrs,command,kpt,phon_grid,qbands,nbands)  
#    
#    t_loop_fin = time.time()
#    ct.time_out(t_loop_fin-t_loop,'partial')
#    
#    return qgrid
    
def search_phon_grid(vrs,commands,filenames,grid):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    This definition reads the reduced grid of k-points and builds a 
    corresponding list of qpoints which cover the same grid of points.  This is
    needed during a calculation of the transport coefficients from a netcdf file.
    With this new list of q-points, we can reread the phonon data from the 
    netcdf file and reproject the energies onto this new qgrid.
    
    Input variables: vrs       - User supplied input variables
                     commands  - user supplied commands
                     filename  - names of input files
                     grid      - reduced k-point grid
                        
    Output varibles: phongrid - a reduced list of phonon points, energies, 
                                and velocities
    TODO: Build and test
      
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    from abipy import abilab
    
    hbar_has       = sc.physical_constants['Planck constant in eV s'][0]/sc.physical_constants['electron volt-hartree relationship'][0]
    ha_to_hz       = sc.physical_constants['hartree-hertz relationship'][0]

    #Setting up calculation for interpolation
    lpratio  = vrs[55]
    kmesh = [commands[7],commands[8],commands[9]]
    
    #first, build list of q-points. Which is actually equal to the list of k-points
    #in the previously found energy range
    qpts  = np.zeros(shape=(grid.shape[0],3))
    for i in range(grid.shape[0]):
        qpts[i,0:3] = grid[i,0:3]*vrs[3][:]/np.pi  #now in reduced coordinates
    
    #get phonon bands from netcdf
    pbands = abilab.PhononBands.from_file(filenames[7])
    nband  = pbands.num_branches  #set number of phonon bands
        
    #create ElectronBand object for phonon calculations
    phfreq  = np.ones(shape=(1,len(pbands.qpoints),nband))
    fermie  = 0.0
    nspinor = 1.0
    nspden  = 1.0
        
    for j in range(len(pbands.qpoints)):
        for k in range(nband):
            phfreq[0][j][k] = pbands.phfreqs[j][k]
    occs  = np.zeros(shape=(1,len(pbands.qpoints),nband))
        
    newpbands = abilab.ElectronBands(pbands.structure,pbands.qpoints,
                                         phfreq, fermie,occs,vrs[41],nspinor,
                                         nspden,nband_sk=None,smearing=None)
    
    #reduce number of q-points
    newpbands = newpbands.new_with_irred_kpoints(prune_step=2)
    
    #now get energy bands and velocities        
    output  = newpbands.interpolate(lpratio=lpratio, kmesh=kmesh,verbose=0)
    results = output.interpolator.interp_kpts(qpts,dk1=True,dk2=False)
    vecs    = results.dedk   # shaped as [self.nsppol, len(kfrac_coords), self.nband, 3)]
    eigs    = results.eigens # shaped as [nsppol, len(kfrac_coords), nband]
    
    eigs = eigs*ha_to_hz
    vecs = vecs*vrs[3][:]/(np.pi*hbar_has)
    
    phongrid = np.zeros(shape=(qpts.shape[0]*nband, 7))
    f = 0
    for i in range(qpts.shape[0]):
        for j in range(nband):
            phongrid[i,0] = qpts[i,0]*np.pi/vrs[3][0]
            phongrid[i,1] = qpts[i,1]*np.pi/vrs[3][1]
            phongrid[i,2] = qpts[i,2]*np.pi/vrs[3][2]
            phongrid[i,3] = eigs[0,i,j]
            phongrid[i,4] = vecs[0,i,j,0]
            phongrid[i,5] = vecs[0,i,j,1]
            phongrid[i,6] = vecs[0,i,j,2]
            f+=1
        
    phongrid.resize((f,7),refcheck =False) #resizes grid since it should be less 
                                         #than len(kpoint) long
        
    return phongrid
        
    
def GRID_CONFIGT(vrs,command,kpoint,Energy,vec,nbands,mu,filesin):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    This defination checks for energies near the Fermi energy plus or minus
    15.0 kb*tmax (built once from the WARMEST point in the requested
    temperature scan, then reused unchanged for every temperature -- see
    the inline comment above Twindow's assignment for why tmax, not tmin).
    Then it outputs an array of the corresponding k-points, energies. and
    velocities that meet this criteria.
    
    Input variables: vrs      - User supplied input variables
                     command  - user supplied commands for calculation                     
                     kpoint   - kpoint grid generated from input data or 
                                algorithms
                     Energy   - electron energy
                     vec      - electron velocities
                     nbands   - number of energy bands
                     mu       - chemical potential at temperature T
                     filesin  - name of input files
                     
    Output variables: kengy  - an array of k-points, energy, velocities and kpt 
                               index and associated energies that meet the criteria
       
    Children: print_log()
              print_out()
    """
    #The following information is required from the python distribution
    import file_manager as fm
    import sys
    import numpy as np
    import scipy.constants as sc
    kb = sc.k
    
    #This reduced grid is built ONCE and reused for every temperature in the
    #T_LOOP scan (see CBES.py) -- it is NOT rebuilt per temperature point.
    #Using Tmin here (the original behavior) sized the +-15kb*T window after
    #the COLDEST point in the scan, which both (a) can find zero k-points
    #and abort the entire run for a material whose gap/bandwidth exceeds
    #that narrow window at low T (e.g. a real semiconductor near 100K), and
    #(b) more subtly, silently under-samples states that only enter the
    #window at higher T in the same scan, since the shared grid never
    #widens back out. Using Tmax instead sizes the window after the WARMEST
    #point, so it's guaranteed to be a superset of what every colder point
    #in the scan would need -- if even that fails to find k-points, no
    #temperature in the requested range has any hope of finding them either
    #(there is no narrower "skip this point and continue" version of this
    #check that would help, since all points share this one grid).
    if command[6] <= 10:
        Twindow = 10.0
    else:
        Twindow = command[6]
    
    #gather and store reduced kpt grid
    # Sized to len(kpoint)*nbands, NOT just len(kpoint) -- the inner loop
    # below can match MULTIPLE bands at the same k-point (any real metal
    # with more than one band crossing Efermi, e.g. Fe has 8), so more than
    # one row can be filled per k-point. The old len(kpoint)-only sizing
    # assumed at most one match per k-point, which happened to hold for a
    # single-relevant-band semiconductor CBM/VBM case but overflows for a
    # real multi-band metal (confirmed via a real IndexError running Fe:
    # "index 1728 is out of bounds for axis 0 with size 1728", 1728 =
    # len(kpoint) for that grid). len(kpoint)*nbands is the true maximum
    # possible number of (k-point, band) matches.
    kengy   = np.zeros(shape=(len(kpoint)*nbands,11))
    c       = -1 #counter from 0 to N1*N2*N3-1
    f       = 0 #counts to fill in grid
    fm.print_log(filesin,'','='*55+'\n')
    fm.print_log(filesin,'','Calculating the reduced k-point grid.\n')
    for i in range(Energy.shape[0]):
        for j in range(Energy.shape[1]):
            for l in range(Energy.shape[2]):
                c+=1 #counts the down the k-grid list
                for n in range(Energy.shape[3]):
                    En = Energy[i][j][l][n]
                    if np.abs(En-mu) <= 15.0*kb*Twindow or np.abs(mu-En) <= 15.0*kb*Twindow:
                        #We do +- 15 kbT since we are reducing the grid for the
                        #derivative of the fermi function
                        kengy[f][0]  = kpoint[c][0]
                        kengy[f][1]  = kpoint[c][1]
                        kengy[f][2]  = kpoint[c][2]
                        kengy[f][3]  = En
                        kengy[f][4]  = vec[i][j][l][n][0]
                        kengy[f][5]  = vec[i][j][l][n][1]
                        kengy[f][6]  = vec[i][j][l][n][2]
                        kengy[f][7]  = i
                        kengy[f][8]  = j 
                        kengy[f][9]  = l 
                        kengy[f][10] = n
                        f+=1
                        #sanity check!!!
                        if vec[i][j][l][n][0] >= 3e8 or vec[i][j][l][n][1] >= 3e8 or vec[i][j][l][n][2] >= 3e8:
                            fm.print_log(filesin, 'warning','Calculated velocity '\
                                         'greater than the speed of light.')
                            sys.exit()
                
                    else:
                        kengy[f][:] = 0.0
                
    kengy.resize((f,11),refcheck =False) #resizes grid since it should be less 
                                         #than len(kpoint) long
    #For debugging 
    if not command[11] == "no":
        fm.Print_out(kengy,'reduced_k_grid','w',7.0)
    #Debugging
    
    #print out the index of the k-points to give a picture of the Fermi surface
    pts = np.zeros(shape=(len(kengy),4))
    for i in range(len(kengy)):
        pts[i][0] = kengy[i][7]
        pts[i][1] = kengy[i][8]
        pts[i][2] = kengy[i][9]
        pts[i][3] = kengy[i][10]
    fm.Print_out(pts,'fermiplot','w',4) #prints to a file
        
    if f == 0:
        kengy = np.zeros(shape=(1,11))
        fm.print_log(filesin,'warning','Program found no k-points corresponding to'\
                            ' energies within\n 15.0*kb*T of the chemical '\
                            'potential.\n Please adjust grid size.')
        
    elif len(kengy) <= 30:
        fm.print_log(filesin,'warning','Program found a few (%s) k-points corresponding'\
                               'to energies within\n 15.0*kb*T of the chemical'\
                               ' potential.\n Please increase grid size.'%f)        
   
    else:
        fm.print_log(filesin,'','Reduced k-point grid of %i points found taking'\
                        ' into account the\n Fermi nature of the electrons. '%f)
              
    fm.print_log(filesin,'','='*55+'\n')
    
    return kengy
    
def PHON_GRID_CONFIGT(vrs,command,qpoint,omenergy,vecq,qbands,filesin):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    This defination takes the generated q-point grid and matches the 
    corresponding energy and velocity while taking into account each band.
    
    Input variables: vrs       - User supplied input variables
                     command   - user supplied commands for calculation
                     qpoint    - kpoint grid generated from input data or 
                                 algorithms
                     omenergy  - phonon energy
                     vecq      - phonon velocities
                     qbands    - number of phonon bands
                     filesin   - name of input files
                     
    Output variables: kengy  - an array of q-points and associated energies and 
                               velocities 
   
    Children: print_log()
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    import file_manager as fm
    hbar = sc.hbar

    if qbands == 0:
        fm.print_log(filesin,'','No phonon data supplied; using an empty phonon grid.')
        return np.zeros(shape=(0,11))
    
    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]
    kengy   = np.zeros(shape=(N1*N2*N3*qbands*10,11))
    c       = -1 #counter from 0 to N1*N2*N3-1
    f       = int(0) #counts to fill grid
    
    for i in range(N1):
        for j in range(N2):
            for l in range(N3):
                c+=1 #Counts down qpoint grid
                for n in range(int(qbands)): 
                    kengy[f][0]  = qpoint[c][0]
                    kengy[f][1]  = qpoint[c][1]
                    kengy[f][2]  = qpoint[c][2]
                    kengy[f][3]  = hbar*omenergy[i][j][l][n]
                    kengy[f][4]  = vecq[i][j][l][n][0]
                    kengy[f][5]  = vecq[i][j][l][n][1]
                    kengy[f][6]  = vecq[i][j][l][n][2]
                    kengy[f][7]  = i
                    kengy[f][8]  = j
                    kengy[f][9]  = l
                    kengy[f][10] = n
                    f+=1
                
    kengy.resize((f,11),refcheck =False) #should only remove a few q-points if any
    if f <= 30:
        kengy = np.zeros(shape=(1,11))
        fm.print_log(filesin,'warning','Program found only a few (<30) q-points. \n'\
                                'Please increase the grid size for a more '\
                                'accurate calculation.')
        
    else:
        fm.print_log(filesin,'','More than %i q-points are accepted.' %f )
        
    return kengy

def hall_num_to_crys_sym(hall_num):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    This defination converts the hall number into the symmetry class. This is 
    needed to correctly determine the brav lattice vectors to generate the correct
    kpoint grid.
    
    Args: hall_num - hall_number from netcdf file
    
    Output: crys_sym - string containing the crystal symmetry
    
    Children: None.
           
    """
    crys_sym = ''
    
    #check hall number and compare it to the known grouping of the crystal groups
    if hall_num >=0 and hall_num <3:
        crys_sym = 'triclinic'
    elif hall_num >=3 and hall_num <16:
        crys_sym = 'monoclinic'
    elif hall_num >=16 and hall_num <75:
        crys_sym = 'orthorhombic'
    elif hall_num >=75 and hall_num <143:
        crys_sym = 'tetragonal'
    elif hall_num >=143 and hall_num <168:
        crys_sym = 'hexagonal'
    elif hall_num >=168 and hall_num <195:
        crys_sym = 'hexagonal'
    elif hall_num >=195 and hall_num <=230:
        crys_sym = 'cubic'        
    else: 
        crys_sym = None
        
    return crys_sym
    
    