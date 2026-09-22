# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 10:03:02 2016

@author: Nicholas Pike
@email : Nicholas.pike@ulg.ac.be

Purpose: Contains all the modules related to the calculation of the electron
         energy and velocity as well as the phonon energy and velocity

Definations: GET_ENERGY_CALCS()
             ENERGY_CALC()
             Energykdotp()
             INTERNAL_ENERGYKDOTP()
             tight_twist()
             uwe_energy()
             INTERNAL_UWE_ENERGY()
             PHON_ENERGY_CALC()
             twobandphon()
             veckdotp()
             constphonenergy()
             vec_uwe()
             vec_test()
             INTERNAL_VEC_TEST()
             twobandphon_vec()          

Import as: import energy_calls as ec
"""

def GET_ENERGY_CALCS(vrs,command,kpt,filesin):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Determine how to calculate the electron and phonon energies of the system
    based on where the data is coming from.
    
    Args:  vrs      - list of user supplied variables
           command  - user supplied commands
           kpoint   - kpoint array
           filesin  - name of input file
                     
    Output: engy     - array of electron energies
            vec      - array of electron velocities
            nbands   - number of electron bands
            omenergy - phonon energies
            pvec     - phonon velocities
            qbands   - number of phonon bands
                          
    Children: Energy_calc()
              Phon_energy_calc()
              check_file()
              print_log()
    
    """
    #The following information is required from the python distribution
    import file_manager as fm
       
    nbands = 0.0
    qbands = 0.0
    engy = []
    vec = []
    omenergy = []
    pvec     = []
    
    if command[2] != 3 and command[2] !=6: 
        #This means data is not read in by a netcdf file or from materials project for electrons
        #Therefore electron energies and velocities must be calculated by the program
        fm.print_log(filesin,'','Electron energies calculated using a model system.\n')
        fm.print_log(filesin,'','Electron velocities calculated using a model system.\n')
        
        engy,vec,nbands = ENERGY_CALC(vrs,command,kpt,filesin)
        
    elif command[15] != 2 and command[15] != 4:
        #This means data is not read in by a netcdf file or from materials project for phonons
        #Therefore phonon energies and velocities must be calculated by the program
        fm.print_log(filesin,'','Phonon energies calculated using a model system.\n')
        fm.print_log(filesin,'','Phonon velocities calculated using a model system.\n')
                
        omenergy,pvec,qbands = PHON_ENERGY_CALC(vrs,command,kpt,filesin)
               
    elif command[2] == 3:
        #This means data should be read from a netcdf file
        #therefore, electron energies taken from a netcdf file
        engy   = None
        vec    = None
        nbands = None
           
    elif command[2] == 6:
        #This means data should be read from materials project
        #therefore, electron energies taken from materials project
        engy   = None
        vec    = None
        nbands = None

        
    elif command[15] == 4:
        #this means data should be read from materials project
        #therefore, phonon energies taken from materials project
        omenergy  = None
        pvec      = None
        qbands    = None

    elif command[2] >= 7 or command[15] >= 5:
        #program should never get here
        fm.print_log(filesin,'WARNING','Program could not decide how to calculate the\n electron and phonon energies.')
    
    #debugg
    if command[11] == "yes" and len(kpt) >=100:
        fm.Print_out(engy,'energy_electrons','w',nbands)
        fm.Print_out(vec,'velocity_electrons','w',nbands)
        fm.Print_out(omenergy,'energy_phonons','w',qbands)
        fm.Print_out(pvec,'velocity_phonons','w',qbands)
    #Debugging    
    
    return engy,vec,nbands,omenergy,pvec,qbands
    
def ENERGY_CALC(vrs,command,kpoint,filesin):
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
        
    The user selects what program to run in the input file, then, this defination
    uses that choice to calculate the energy. Note that these energies are 
    calculated in parallel.
    
    Input variables: vrs      - List of input variables from main_transport.py
                     command  - list us user input commands
                     kpoint   - K-point grid
                     filesin  - name of energy file from abinit data
                     
    Output variables: engy     - Energy as a function of k-points and band index
                      velocity - electron velocity calculated with the right method
                      nbands   - changes the number of bands depending on the calculation
       
    Children: Energykdotp()
              veckdotp()
              uwe_energy()
              vec_uwe()
              energykdotp_test()
              vec_test()
              print_log()
    """
    #The following information is required from the python distribution
    import sys
    import file_manager as fm
    
    if command[2] == 1:
        #Kdot P theory with 8 bands
        print('command for tyeng ==1 is broken')
        sys.exit()
        engy,nbands  = Energykdotp(vrs,command,kpoint)            
        velocity     = veckdotp(vrs,command,kpoint,nbands)  
        
        
    elif command[2] == 2:
        #uwe kdot p theory with 4 bands
        engy,nbands = uwe_energy(vrs,command,kpoint)
        velocity    = vec_uwe(vrs,command,kpoint,nbands)
        
    #elif command[2] == 3: Option for electron data from netcdf file
        
    elif command[2] == 4:
        #kdotp theory with 4 bands (simple)
        engy,nbands = energykdotp_test(vrs,command,kpoint)
        velocity    = vec_test(vrs,command,kpoint,nbands)
        
    #TODO: add tight-binding calculation into the program
    #elif command[2] == 5: 
        #tight-binding model for twisted graphene
        #engy,nbands = tight_twist(vrs,command,kpoint)
        #velocity    = tight_twist_vec(vrs,command,engy,kpoint,nbands)
        
    #elif command[2] == 6: Option for electron data from materials project
    
    elif command[2] == 7:
        engy,nband      = load_abinit_energy_data(command,'',filesin)
        velocity        = load_abinit_velocity_data(command,'',filesin)
    else:
        fm.print_log(filesin,'warning','The flag tyeng is incorrect. Please change the input\n file to reflect a valid choice.')
        sys.exit()
        
      
    return engy,velocity,nbands   

def load_abinit_energy_data(command,fileenergy,filesin):
    """
    Author: Nicholas Pike
    Email:  Nicholas.pike@ulg.ac.be
        
    Loads abinit data by reading the header of the file then creating the right
    size matrix.  Then fills this matrix as an Nx by Ny by Nz by nband array of 
    information
    

    Input variable:  command       - list of user input commands
                     fileenergy    - name of the energy file that contains abinit data
    
    Output variable: 
       
    Children: None
    """
    #The following information is required from the python distribution
    import sys
    import numpy as np
    import file_manager as fm
    import scipy.constants as sc
    ev_to_J       = sc.eV
    
    #First read in the data from the file into a very large array
    c = 0
    for line in open(fileenergy):
            li=line.strip('\n')        #Removes any newline command
            if li.startswith("info"):
                l=li.split(' ')
                N1 = int(l[1])
                N2 = int(l[2])
                N3 = int(l[3])
                nband  = int(l[4])
                unit   = l[5]
                engy_trans = np.zeros(shape=(N1*N2*N3,nband))
                engy       = np.zeros(shape=(N1,N2,N3,nband))
            elif not li.startswith("#"): #Checks if the line does not start with a # character
                l = li.split()      # splits the line                      
                if len(l) > nband:
                    for i in range(nband):
                        engy_trans[c][i] = float(l[i+3]) #shift past kx ky kz
                else:
                    for i in range(nband):
                        engy_trans[c][i] = float(l[i])
                c+=1
    #Echo the input of the calculation to the log file (only the first 50 points)
    fm.print_log(filesin,'','===================================================\n')
    fm.print_log(filesin,'','            Echo of read in energies (%s)          \n' \
                    %unit)

    for i in range(c):
        if i < 50: #limits the number of points plotted to the first 50
            for j in range(nband):                
                fm.print_log(filesin,'list','%1.5e ' %engy_trans[i][j])
            fm.print_log(filesin,'','') #will print a tab at the end of the nband loop
        elif i == 50:
            fm.print_log(filesin,'','Only printing the first 50 read in energies for'\
                            ' each band.\n')

    fm.print_log(filesin,'','===================================================\n')         
                    
    #Now transfer the new data matrix to the actual energy matrix
    c=0 #reset counter
    for n in range(N1):
        for m in range(N2):
            for x in range(N3):
                for y in range(nband):
                    if unit == 'eV' or unit =='ev' or unit == 'EV':
                        engy[n][m][x][y] = engy_trans[c][y]*ev_to_J
                    elif unit =='J' or unit == 'j':
                        engy[n][m][x][y] = engy_trans[c][y]
                    else:
                        fm.print_log(filesin,'warning','Unit of energy not reconized.')
                        sys.exit()
                c+=1 #iterates after the band is summed over
            
    return engy,nband

def load_abinit_velocity_data(command,fileenergy,filesin):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Loads abinit data by reading the header of the file then createing the right
    size matrix.  Then fills this matrix as an Nx by Ny by Nz by nband array of 
    information
    

    Input variable:  command       - list of user input commands
                     fileenergy    - name of the energy file that contains 
                                     abinit data
    
    Output variable:  vec  -- -array of velocities
            
    Children: None
    """
    #The following information is required from the python distribution
    import numpy as np
    import sys
    import file_manager as fm
    
    #First read in the data from the file into a very large array
    c = 0
    for line in open(fileenergy):
            li=line.strip('\n')        #Removes any newline command
            if li.startswith("info"):
                l=li.split(' ')
                N1     = int(l[1])
                N2     = int(l[2])
                N3     = int(l[3])
                nband  = int(l[4])
                unit   = l[5]
                vec_trans = np.zeros(shape=(N1*N2*N3,nband*3))
                vec       = np.zeros(shape=(N1,N2,N3,nband,3))
            elif not li.startswith("#"): #Checks if the line does not start 
                                         #with a # character
                l = li.split()      # splits the line                      
                if len(l)> 3*nband:
                    for i in range(nband*3):
                        vec_trans[c][i] = float(l[i+3]) #shift past kx ky kz
                else:
                    for i in range(nband*3):
                        vec_trans[c][i] = float(l[i])
                c+=1
    #Echo the input of the calculation to the log file (only the first 50 points)
    fm.print_log(filesin,'','===================================================\n')
    fm.print_log(filesin,'','           Echo of read in velocities (%s)        \n' %unit)

    for i in range(c):
        if i < 50: #limits the number of points plotted to the first 50
            for j in range(3*nband):                
                fm.print_log(filesin,'list','%1.5e ' %vec_trans[i][j])
            fm.print_log(filesin,'','') #will print a tab at the end of the nband loop
        elif i == 50:
            fm.print_log(filesin,'','Only printing the first 50 read in velcities for'\
                            '\n each band and each direction.\n')

    fm.print_log(filesin,'','===================================================\n')                   
    #Now transfer the new data matrix to the actual energy matrix
    c=0 #reset counter
    for n in range(N1):
        for m in range(N2):
            for x in range(N3):
                for d in range(3):
                    for y in range(nband):
                        if unit == 'm/s':
                            vec[n][m][x][d][y] = vec_trans[c][3*y+d]
                        elif unit == '':
                            vec[n][m][x][d][y] = vec_trans[c][3*y+d]
                        else:
                            fm.print_log(filesin,'warning','Unit of velocity not reconized.')
                            sys.exit()
                c+=1 #iterates after the band is summed over
            
    return vec
    
def Energykdotp(vrs,command,kpoint): 
    """
    Author: Nicholas Pike 
    Email:  Nicholas.pike@ulg.ac.be
        
    Calculates the energy of the electrons using k dot p theory taken from 
    Kane, J. Phys. Chem. Solids 1 249 (1957).
    
    Input variables: vrs     - List of input variables from main_transport.py
                     command - commands from user input
                     kpoint  - K-point grid 
                  
    Output variable: engy   - Energy as a function of k-point and band index
                     nbands- number of electron bands
    
    TODO: Needs to be tested
        
    Children: None
 
    """
    #The following information is required from the python distribution
    import numpy as np

    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]
    nbands = 8.0 #Sets number of bands calulated
    
    if len(kpoint)<=3:
        engy   = np.zeros((nbands))
        kx = kpoint[0]
        ky = kpoint[1]
        kz = kpoint[2]
        
        engy = INTERNAL_ENERGYKDOTP(vrs,kx,ky,kz)
        
    elif len(kpoint) > 4 and len(kpoint)<=100:
        engy   = np.zeros(shape=(len(kpoint),nbands))
        
    else:
        engy   = np.zeros(shape=(N1,N2,N3,nbands))
        c=0
        for i in range(N1):    
            for j in range(N2):
                for l in range(N3):
                    kx = kpoint[c][0]
                    ky = kpoint[c][1]
                    kz = kpoint[c][2]
                    enout = INTERNAL_ENERGYKDOTP(vrs,kx,ky,kz)
                    for d in range(nbands):
                        engy[i][j][l][d] =enout[i]

    return engy,nbands
    
def INTERNAL_ENERGYKDOTP(vrs,kx,ky,kz):
    """
    Author: Nicholas Pike ]
    Email : Nicholas.pike@ulg.ac.be
    
    TODO: NEEDS TESTING
    
    Calculates the energy of an 8 band k dot p model for a single k-point.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    import numpy.linalg as la
    hbar = sc.hbar
    ms   = sc.m_e
    #Define k dot p overlap integral values
    E1     = vrs[4]
    E2     = -vrs[6]/3.0
    P      = vrs[5]
    Delta  = vrs[6] #coefficient for spin-orbit interaction term
    kvec = np.sqrt(kx**2+ky**2+kz**2)
    #Fill in the Hamiltonian by creating a matrix with the following elements.
    # note that the corresponding eigenvalues are |is up>,| (x+ i y)up>, 
    #|(x-iy) up>, |z up>. |is down>, |(x+iy) down>, |(x-iy) down>, |z down>
    #Spin up 
    t11 = E1 +(hbar**2*kvec**2)/(2.0*ms)
    t12 = (kx+1j*ky)*P/np.sqrt(2.0)
    t13 = (kx-1j*ky)*P/np.sqrt(2.0)
    t14 = kz*P
    t15 = 0
    t16 = 0
    t17 = 0
    t18 = 0
    t21 = np.conjugate(t12)
    t22 = E2+(hbar**2*kvec**2)/(2.0*ms)+Delta/3.0
    t23 = Delta/3.0
    t24 = np.sqrt(2.0)*Delta/3.0
    t25 = 0
    t26 = Delta/3.0*(1.0+1j)
    t27 = -Delta/3.0*(1.0+1j)
    t28 = np.sqrt(2.0)*Delta/3.0*(1.0-1j)
    t31 = np.conjugate(t13)
    t32 = -Delta/3.0
    t33 = E2+(hbar**2*kvec**2)/(2*ms)-Delta/3.0
    t34 = np.sqrt(2.0)*Delta/3.0
    t35 = 0
    t36 = Delta/3.0*(1.0+1j)
    t37 = -Delta/3.0*(1.0+1j)
    t38 = np.sqrt(2.0)*Delta/3.0*(1.0-1j)
    t41 = np.conjugate(t14)
    t42 = np.sqrt(2.0)*Delta/3.0
    t43 = np.sqrt(2.0)*Delta/3.0
    t44 = E2+(hbar**2*kvec**2)/(2*ms)
    t45 = 0
    t46 = np.sqrt(2.0)*Delta/3.0*(1.0-1j)
    t47 = np.sqrt(2.0)*Delta/3.0*(1.0-1j)
    t48 = 0
    #spin down
    t51 = np.conjugate(t15)
    t52 = np.conjugate(t25)
    t53 = np.conjugate(t35)
    t54 = np.conjugate(t45)
    t55 = E1+(hbar**2*kvec**2)/(2*ms)
    t56 = (kx+1j*ky)*P/np.sqrt(2)
    t57 = (kx-1j*ky)*P/np.sqrt(2)
    t58 = kz*P
    t61 = np.conjugate(t16)
    t62 = np.conjugate(t26)
    t63 = np.conjugate(t36)
    t64 = np.conjugate(t46)
    t65 = (kx+1j*ky)*P/np.sqrt(2.0)
    t66 = E2+(hbar**2*kvec**2)/(2*ms)-Delta/3.0
    t67 = -Delta/3.0
    t68 = np.sqrt(2.0)*Delta/3.0
    t71 = np.conjugate(t17)
    t72 = np.conjugate(t27)
    t73 = np.conjugate(t37)
    t74 = np.conjugate(t47)
    t75 = (kx-1j*ky)*P/np.sqrt(2.0)
    t76 = Delta/3.0
    t77 = E2+(hbar**2*kvec**2)/(2*ms)+Delta/3.0
    t78 = np.sqrt(2.0)*Delta/3.0
    t81 = np.conjugate(t18)
    t82 = np.conjugate(t28)
    t83 = np.conjugate(t38)
    t84 = np.conjugate(t48)
    t85 = kz*P
    t86 = np.sqrt(2.0)*Delta/3.0
    t87 = np.sqrt(2.0)*Delta/3.0
    t88 = E2+(hbar**2*kvec**2)/(2*ms)
    
    #The Matrix itself 
    M = np.array([[t11, t12, t13, t14, t15,   t16,   t17,   t18],
         [t21 ,t22, t23, t24, t25,   t26,   t27,   t28],
        [t31 ,t32, t33, t34, t35,   t36,   t37,   t38],
        [t41 ,t42, t43, t44, t45,   t46,   t47,   t48],
        [t51, t52, t53, t54, t55,   t56,   t57,   t58],
        [t61, t62, t63, t64, t65,   t66,   t67,   t68],
        [t71, t72, t73, t74, t75,   t76,   t77,   t78],
        [t81, t82, t83, t84, t85,   t86,   t87,   t88]])#Closes matrix
             
    #Determine Eigenvalues of the matrix for each k-point
    eigval = la.eigvals(M)  #Should return an array of eigenvalues
    engy = np.sort(np.real(eigval))
    
    return engy
    
#def tight_twist(vrs,command,kpoint):
#    """
#    Author: Nicholas Pike
#    Email : Nicholas.pike@ulg.ac.be
#    
#    Determines the energy of a system composed of two layers of graphene rotated
#    with respect to one another by an angle theta.
#    
#    Input variables: vrs     - variables provided by user input
#                     command - user supplied commands
#                     kpoint  - kpoint grid 
#    
#    Output variables: engy  - array of energy values
#                      nband - number of electron bands
#    
#    *** NEEDS TO BE BUILT AND TESTED    
#    
#    Children: INTERNAL_TIGHT_TWIST()
#    """
#    #The following information is required from the python distribution
#    import numpy as np
#    
#    N1      = command[7]
#    N2      = command[8]
#    N3      = command[9]
#    nbands  = 12
#    c =0 #counts loops from 0 to N1*N2*N3
#    
#
#    if len(kpoint) <=3:
#        #calculates the energy from a point
#        engy    = np.zeros(shape=(nbands))
#        kx = kpoint[0]
#        ky = kpoint[1]
#        kz = kpoint[2]
#        engy = INTERNAL_TIGHT_TWIST(vrs,kx,ky,kz)
#
#    elif len(kpoint) > 4 and len(kpoint) <=100:
#        #calculates the energy for band structure plot
#        engy    = np.zeros(shape=(len(kpoint),nbands))
#        for i in range(len(kpoint)):
#            kx = kpoint[i][0]
#            ky = kpoint[i][1]
#            kz = kpoint[i][2]
#            engy[i][:] = INTERNAL_TIGHT_TWIST(vrs,kx,ky,kz)
#
#    else:
#        #calculates energy from an array of points
#        engy    = np.zeros(shape=(N1,N2,N3,nbands))
#        for i in range(N1):
#            for j in range(N2):
#                for l in range(N3):
#                    kx = kpoint[c][0]
#                    ky = kpoint[c][1]
#                    kz = kpoint[c][2]
#                    engy[i][j][l][:] = INTERNAL_TIGHT_TWIST(vrs,kx,ky,kz)
#                    c+=1
#
#    return engy,nbands
#
#def INTERNAL_TIGHT_TWIST(vrs,kx,ky,kz):
#    """
#    Author: Nicholas Pike 
#    email:  Nicholas.pike@ulg.ac.be
#    
#    Calculates the energy of a twisted graphene system 
#    
#    Parents: tight_twist()
#    """
#    #The following information is required from the python distribution
#    import numpy as np
#    import numpy.linalg as la
#    
#    alat    = vrs[3][0]
#    t       = vrs[0]
#    th      = vrs[9]
#    tperp   = vrs[43]
#    
#    #Calculated values
#    vf      = alat*t*np.sqrt(3.0)/2.0   
#    Dkx     = 4.0*np.pi/(3.0*alat)*np.cos(th)-4.0*np.pi/(3.0*alat) 
#    Dky     = 4.0*np.pi/(3.0*alat)*np.sin(th)-0.0 
#    kx1     = kx+Dkx/2.0
#    kx2     = kx-Dkx/2.0
#    ky1     = ky+Dky/2.0
#    ky2     = ky-Dky/2.0
#    tp      = vf*(kx1-1j*ky1)
#    tm      = vf*(kx1+1j*ky1)
#    ap      = vf*2.0*(kx2*(1.0-1j*np.exp(1j*th/2.0))-1j*ky2*(1.0+1j*np.exp(-1j*th/2.0)))
#    bp      = vf*2.0*(kx2*(1.0+1j*np.exp(1j*th/2.0))+1j*ky2*(1.0-1j*np.exp(-1j*th/2.0)))
#    tAAp1   = tperp
#    tAAp2   = tperp*np.exp(1j*2.0*np.pi/3.0)
#    tAAp3   = tperp*np.exp(-1j*2.0*np.pi/3.0)
#    tABp1   = tperp
#    tABp2   = tperp*np.exp(-1j*2.0*np.pi/3.0)
#    tABp3   = tperp*np.exp(1j*2.0*np.pi/3.0)
#    tBAp1   = tperp
#    tBAp2   = tperp
#    tBAp3   = tperp
#    tBBp1   = tperp
#    tBBp2   = tperp*np.exp(1j*2.0*np.pi/3.0)
#    tBBp3   = tperp*np.exp(-1j*2.0*np.pi/3.0)  
#    
#    #Create the matrix
#    
#    M  = np.array([[  0.0,   0.0,   0.0,    tm,   0.0,   0.0, tAAp1,   
#                    0.0,   0.0, tABp1,   0.0,   0.0],
#          [  0.0,   0.0,   0.0,   0.0,    tm,   0.0, tAAp2,  
#           0.0,   0.0, tABp2,   0.0,   0.0],
#          [  0.0,   0.0,   0.0,   0.0,   0.0,    tm, tAAp3,  
#           0.0,   0.0, tABp3,   0.0,   0.0],
#          [   tp,   0.0,   0.0,   0.0,   0.0,   0.0, tBAp1,  
#           0.0,   0.0, tBBp1,   0.0,   0.0],
#          [  0.0,    tp,   0.0,   0.0,   0.0,   0.0, tBAp2,  
#           0.0,   0.0, tBBp2,   0.0,   0.0],
#          [  0.0,   0.0,    tp,   0.0,   0.0,   0.0, tBAp3,  
#           0.0,   0.0, tBBp3,   0.0,   0.0],
#          [np.conjugate(tAAp1), np.conjugate(tAAp2), np.conjugate(tAAp3),
#           np.conjugate(tBAp1), np.conjugate(tBAp2), np.conjugate(tBAp3), 
#           0.0, 0.0,   0.0,    ap,   0.0,   0.0],
#          [  0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   
#           0.0,   0.0,   0.0,    ap,   0.0],
#          [  0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   
#           0.0,   0.0,   0.0,   0.0,    ap],
#          [np.conjugate(tABp1), np.conjugate(tABp2), np.conjugate(tABp3),
#           np.conjugate(tBBp1), np.conjugate(tBBp2), np.conjugate(tBBp3),  
#            bp,  0.0,   0.0,   0.0,   0.0,   0.0],
#          [  0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   
#           bp,   0.0,   0.0,   0.0,   0.0],
#          [  0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   
#           0.0,    bp,   0.0,   0.0,   0.0]])
#          
#    #Determine Eigenvalues of the matrix for each k-point
#    engyout = np.sort(np.real(la.eigvals(M)))  #Should return an array of 
#                                               #eigenvalues which are sorted 
#                                               #from low to high
#    
#    return engyout
#    
#def tight_twist_vec(vrs,commands,energy,kpt,nbands):
#    """
#    Author Nicholas Pike 
#    Email: Nicholas.pike@ulg.ac.be
#    
#    Determine the velocity of the tight binding twisted graphene hamiltonian 
#    using the Fourier transform.  This is done by calculating the velocity as 
#    
#    v^j_n(kx,ky.kz) = 1/hbar* InverseFFT[ I r_j E_n(rx,ry,rz)]
#    
#    where E_n(rx,ry.rz) is the Fourier transform of E_n(kx,ky,kz)
#    
#    Input variables: vrs     - variables provided by user input
#                     commnad - user supplied commands
#                     energy  - array of k-points
#                     kpt     - array of k-points
#                     nbands  - number of electron bands
#                     
#    Output variables: vec    - array containing the velocity of each point
#    
#    Parents: Energy_calc()
#    
#    Children: INTERNAL_VEC_CALCS()
#              
#    """
#    #The following information is required from the python distribution
#    import numpy as np
#    import time
#    import parallel_calls as pc
#    import cbes_timer as ct
#    
#    N1      = commands[7] 
#    N2      = commands[8]
#    N3      = commands[9]
#    
#    if len(kpt) <=3:
#        #calculates the energy from a point
#        vec = np.zeros(shape=(nbands))
#
#    elif len(kpt) > 4 and len(kpt) <=100:
#        #calculates the energy for band structure plot
#        vec    = np.zeros(shape=(len(kpt),nbands))
#
#    else: 
#        t_loop = time.time()
#        #calculates the velocity from an array of k-points
#        vec     = np.zeros(shape=(N1,N2,N3,nbands,3))
#    
#        for i in range(nbands):
#            out =pc.INTERNAL_VEC_CALCS(vrs,energy,i)
#            for a in range(out.shape[0]):
#                for b in range(out.shape[1]):
#                    for c in range(out.shape[2]):
#                        for d in range(out.shape[3]):
#                            vec[a][b][c][i][d] =out[a][b][c][d] 
#        t_loop_fin = time.time()
#        ct.time_out(t_loop_fin-t_loop,'full')
#
#    return vec
        
def uwe_energy(vrs,command,kpoint):
    """
    Author: Nicholas Pike 
    email: Nicholas.pike@ulg.ac.be
        
    Determines the electron energy using the simple model 
    of Uwe et al Jap. J. Appl. Phys. 24, 335-337 (1985).  Equation taken from 
    the kdotp results of Bir and Pikus: Symmetry and Strain-induced effects in 
    semiconductors (New York, 1974)
    
    Input variables: vrs       - variables provided by user input
                     commands  - user supplied commands
                     kpoint    - k-point grid
    
    Output variables: engy   - an array of energies for each k-point
                      nbands - number of bands used in the calculation
    
    Children: None.                      
    """
    #The following information is required from the python distribution
    import numpy as np
    
    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]
    nbands  = 2
    c =0 #counts loops from 0 to N1*N2*N3
    
    if len(kpoint) <=3:
        kx = kpoint[0]
        ky = kpoint[1]
        kz = kpoint[2]
        engy = INTERNAL_UWE_ENERGY(vrs,kx,ky,kz)
         
    else:
        engy    = np.zeros(shape=(N1,N2,N3,nbands))
        for i in range(N1):    
            for j in range(N2):
                for l in range(N3):
                    kx = kpoint[c][0]
                    ky = kpoint[c][1]
                    kz = kpoint[c][2]
                    c+=1
                    for b in range(nbands):
                        eout = INTERNAL_UWE_ENERGY(vrs,kx,ky,kz)
                        engy[i][j][l][b] = eout[b]
                    
    return engy,nbands
    
def INTERNAL_UWE_ENERGY(vrs,kx,ky,kz):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Calculates the UWE k dot p energy as a function of strain at a single 
    k-point
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    hbar = sc.hbar
    ms   = sc.m_e
    ev_to_J       = sc.eV    
    
    strain  = vrs[23]
    A       = vrs[24]*hbar**2/(2*ms)
    B       = vrs[25]*hbar**2/(2*ms)
    C       = vrs[26]*hbar**2/(2*ms)
    b       = vrs[27]*ev_to_J
    engy    = np.zeros((2))

    ksq  = kx**2+ky**2+kz**2
    
    engy[0] = A*ksq+np.sqrt(B**2*ksq**2
                            -C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                            +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2*strain**2)
    engy[1] = A*ksq-np.sqrt(B**2*ksq**2
                            -C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                            +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2*strain**2) 
    
    return engy
    
def energykdotp_test(vrs,command,kpoint):
    """
    Author: Nicholas Pike 
    Email:  Nicholas.pike@ulg.ac.be
        
    Determines the electron energy using a simple version of the k dot p model.
    
    Input variables: vrs       - variables provided by user input
                     constants - python supplied constants
                     commands  - user supplied commands
                     kpoint    - k-point grid
    
    Output variables: engy   - an array of energies for each k-point
                      nbands - number of bands used in the calculation
    
    """
    #The following information is required from the python distribution
    import numpy as np
    
    N1      = command[7]
    N2      = command[8]
    N3      = command[9]
    nbands  = 4
    c =0 #counts loops from 0 to N1*N2*N3

    if len(kpoint) <=3:
        #calculates the energy from a point
        engy    = np.zeros(shape=(nbands))
        kx = kpoint[0]
        ky = kpoint[1]
        kz = kpoint[2]
        engy = INTERNAL_KDOTP_TEST(vrs,kx,ky,kz)

    elif len(kpoint) > 4 and len(kpoint) <=100:
        #calculates the energy for band structure plot
        engy    = np.zeros(shape=(len(kpoint),nbands))
        for i in range(len(kpoint)):
            kx = kpoint[i][0]
            ky = kpoint[i][1]
            kz = kpoint[i][2]
            engy[i][:] = INTERNAL_KDOTP_TEST(vrs,kx,ky,kz)

    else:
        #calculates energy from an array of points
        engy    = np.zeros(shape=(N1,N2,N3,nbands))
        for i in range(N1):
            for j in range(N2):
                for l in range(N3):
                    kx = kpoint[c][0]
                    ky = kpoint[c][1]
                    kz = kpoint[c][2]
                    engy[i][j][l][:] = INTERNAL_KDOTP_TEST(vrs,kx,ky,kz)
                    c+=1

    return engy,nbands
    
def INTERNAL_KDOTP_TEST(vrs,kx,ky,kz):
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
    
    Calculates the energy at a single k-point. This defination is internal to energykdotp_test()
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    hbar = sc.hbar
    ms   = -sc.m_e #sinice we require the valence bands to have negative energy
    # with respect to the Fermi energy we make the mass negative.
    
    #Declare variables
    E1      = vrs[29]
    E2      = vrs[30]
    Px      = vrs[31][0]
    Py      = vrs[31][1]
    Pz      = vrs[31][2]
    beta    = hbar/ms

    engyout = [0.0,0.0,0.0,0.0]
    
    #Find energies
    ksq  = kx**2+ky**2+kz**2
    engyout[0] = E2 + hbar**2/(2.0*ms)*ksq
    engyout[1] = E2 + hbar**2/(2.0*ms)*ksq
    engyout[2] = hbar**2/(2.0*ms)*ksq +1.0/2.0*(E1+E2)+ 1.0/2.0*np.sqrt(E1**2-2.0*E1*E2+E2**2+4.0*(beta*Px)**2*kx**2+4.0*(beta*Py)**2*ky**2+4.0*(beta*Pz)**2*kz**2)
    engyout[3] = hbar**2/(2.0*ms)*ksq +1.0/2.0*(E1+E2)- 1.0/2.0*np.sqrt(E1**2-2.0*E1*E2+E2**2+4.0*(beta*Px)**2*kx**2+4.0*(beta*Py)**2*ky**2+4.0*(beta*Pz)**2*kz**2)
    
    return engyout
        
def PHON_ENERGY_CALC(vrs,command,kpt,filesin):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Determines the method used to calculate the phonon energies and velocitites 
    from the users choice in the input file.
    
    Input variables: vrs        - list of variables supplied by the user
                     command    - user input commands
                     kpt        - grid of kpoints
                     filesin    - names of input files from user input 
                     
    Output variables: phonengy - array of phonon energies
                      phonvel  - array of phonon velocities
                      qbands   - number of phonon bands used in the calculation  
    
    Children: twobandphon()
              twobandphon_vec()
              vecq() 
              print_log()
    """
    #The following information is required from the python distribution
    import file_manager as fm
    
    if command[15]  == 0:
        fm.print_log(filesin,'warning','Default value of tyengph used. Please correct this')
            
    elif command[15]  == 1:
        #Two band model for phonon energies
        phonengy,qbands  = twobandphon(vrs,command,kpt)            
        phonvel          = twobandphon_vec(vrs,command,kpt,qbands)
        
    #elif command[15]  == 2: Case handled by parent function for netcdf data
    
    elif command[15]  == 3:
        #constant energy and velocity calculation for phonon energies
        phonengy,qbands = constphonenergy(vrs,kpt)
        phonvel         = constphonvec(vrs,kpt,qbands)
        
    #elif command[15] == 4 : case handeled by parent function for materials project data
        
    elif command[15] == 5: 
        #TODO: Fix this readin 
        phonengy,qband = load_abinit_energy_data(command,'',filesin)
        phonvel        = load_abinit_velocity_data(command,'',filesin)
    
    else:
        fm.print_log(filesin,'warning','The flag tyengph is set to a choice that is not programmed.  Please correct this.')
    

    
    return phonengy,phonvel,qbands

def twobandphon(vrs,command,qpoints): 
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Calculates the energy of the phonons using a simple
    model with two atoms per unit cell with the same masses. the spacing between
    the atoms is taken as the unit cell length a.
     
    Input variables: vrs      - List of input variables from main_transport.py
                     commands - commands from user input
                     qpoint   - q-point grid 
     
    Output variables: omenergy  - frequency of the phonons as a function of q-point and band index
                      qbands    - number of phonon bands
         
    Children: None
    """
    #The following information is required from the python distribution
    import numpy.linalg as la
    import numpy as np
    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]
    mone    = vrs[14] #Mass of atom one
    mtwo    = vrs[15] #mass of atom two
    keff    = vrs[36] #effective spring constant
    alat    = vrs[3][0] #only uses the a lattice parameter
    qbands  = 2    
    c = 0 # counts from 0 to N1*N2*N3-1
      
    if len(qpoints) <=3:
        #calculates the phonon energy from a point
        freq1 = 0.0
        freq2 = 0.0
    
        q = la.norm(qpoints) #magnitude of qvec

        if q == 0:
            freq1 = np.sqrt(2.0*keff*(1.0/mone+1.0/mtwo))
            freq2 = 0.0
        else:
            freq1 = (np.sqrt(keff*(1.0/mone+1.0/mtwo)
                     +keff*np.sqrt((1.0/mone+1.0/mtwo)**2
                     -4.0/(mone*mtwo)*np.sin(q*alat)**2)))
            freq2 = (np.sqrt(keff*(1.0/mone+1.0/mtwo)
                     -keff*np.sqrt((1.0/mone+1.0/mtwo)**2
                     -4.0/(mone*mtwo)*np.sin(q*alat)**2)))
                        
        omenergy = np.array([freq1,freq2])  
    else:
        #calculates the phonon energy from an array of points
        omenergy = np.empty(shape=(N1,N2,N3,qbands))
        for i in range(N1):
            for j in range(N2):
                for l in range(N3):
                    qvec = np.array([qpoints[c][0],qpoints[c][1],qpoints[c][2]])
                    q = la.norm(qvec) #magnitude of qvec

                    if q==0:
                        omenergy[i][j][l][0] = np.sqrt(2.0*keff*(1.0/mone+1.0/mtwo))
                        omenergy[i][j][l][1] = 0.0
                    elif np.sin(q*alat) == 0:
                        omenergy[i][j][l][0] = np.sqrt(np.sqrt(2.0*keff/mtwo))
                        omenergy[i][j][l][1] = np.sqrt(np.sqrt(2.0*keff/mone))
                    else:
                        omenergy[i][j][l][0] = (np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                                +keff
                                                *np.sqrt((1.0/mone+1.0/mtwo)**2
                                                -4.0/(mone*mtwo)*np.sin(q*alat)**2)))
                        omenergy[i][j][l][1] = (np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                               -keff
                                               *np.sqrt((1.0/mone+1.0/mtwo)**2
                                               -4.0/(mone*mtwo)*np.sin(q*alat)**2)))
                    c+=1
                    
    return omenergy,qbands

def veckdotp(vrs,command,engy,nbands): 
    """ 
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
    
    Calculate electron velocity with k dot p theory using Fourier transforms.
    
    Input variables: vrs       - List of input variables 
                     command   - list of  user commands                      
                     engy      - array of electron energies 
                     nbands    - number of electron bands
    
    Output variables:  vec - an array of velocities as a function of k-point and band index.
    
    TODO: DOES NOT WORK
      
    Children: None
    """
    #The following information is required from the python distribution
    import numpy as np
    import time
    import cbes_timer as ct
    import parallel_calls as pc
    
    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]
    
    if len(engy) <=3:
        #calculates the energy from a point
        vec = np.zeros(shape=(nbands))

    elif len(engy) > 4 and len(engy) <=100:
        #calculates the energy for band structure plot
        vec    = np.zeros(shape=(len(engy),nbands))

    else: 
        t_loop = time.time()
        #calculates the velocity from an array of k-points
        vec     = np.zeros(shape=(N1,N2,N3,nbands,3))
    
        for i in range(nbands):
            out =pc.INTERNAL_VEC_CALCS(vrs,engy,i) #does not exist anymore
            for a in range(out.shape[0]):
                for b in range(out.shape[1]):
                    for c in range(out.shape[2]):
                        for d in range(out.shape[3]):
                            vec[a][b][c][i][d] =out[a][b][c][d] 
        t_loop_fin = time.time()
        ct.time_out(t_loop_fin-t_loop,'full')

    return vec

def constphonenergy(vrs,kpt):
    """
    Author: Nicholas Pike 
    Email:  Nicholas.pike@ulg.ac.be
    
    Calculate the phonon energy as a q-independent quantity.
    
    Input variables: vrs    - list of input variables from user input 
                     kpt    - array of q -points
                     
    Output variables: phonenergy - array of phonon energies 
                      qbands     - number of phonon energy bands
    
    Known issues: None
    
    Parents: phon_energy_calc())
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    
    qbands = 3    
    
    phonenergy = np.empty(shape=(len(kpt),qbands))
    for i in range(len(kpt)):
        phonenergy[i][0] = 3.0144E13  # 160 cm^-1
        phonenergy[i][1] = 8.459E13   # 449 cm^-1
        phonenergy[i][2] = 1.50154E14 # 797 cm^-1
    
    return phonenergy, qbands

def constphonvec(vrs,kpt,qbands):
    """
    Author: Nicholas Pike 
    Email:  Nicholas.pike@ulg.ac.be
    
    Calculates the phonon velocity when we assume all the phonon energies are constant
    
    Input variables: kpt      - qpoint grid
                     qbands   - number of phonon bands
                     
    Output variable: vec      - an array of phonon velocities
    
    Known issues:  Works as of March 1, 2016
    
    Parents: phon_energy_calc()
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    
    vec = np.zeros(shape=(len(kpt),3,qbands))

    return vec   
    
def vec_uwe(vrs,command,kpoint,nbands):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Calculates the velocities from Uwe's two band model for STO. Model taken 
    from Uwe et. al. Jap. J. Appl. Phy. 24, 335-337 (1985).
    
    Input variables: vrs      - list of input variables from user input
                     command  - list of user input commands
                     kpoint   - k-point grid
                     nbands   - number of electron bands
                     
    Output variables: vec     - array of velocities for each band
        
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    hbar = sc.hbar
    ms = sc.m_e
    ev_to_J = sc.eV
    
    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]
    strain  = vrs[23]
    A       = vrs[24]*hbar**2/(2*ms)
    B       = vrs[25]*hbar**2/(2*ms)
    C       = vrs[26]*hbar**2/(2*ms)
    b       = vrs[27]*ev_to_J
    vec   = np.zeros(shape=(N1,N2,N3,nbands,3))
    c= 0 #counts from 0 t- N1*N2*N3-1
    
    for i in range(N1):
        for j in range(N2):
            for l in range(N3):
                kx = kpoint[c][0]
                ky = kpoint[c][1]
                kz = kpoint[c][2]
                ksq  = kx**2+ky**2+kz**2      
                vec[i][j][l][0][0] = (1.0/hbar
                   *(2.0*A*kx+(kx*(-b*B*strain-C**2*(ky**2+kz**2)
                   +2.0*B**2*(kx**2+ky**2+kz**2)))
                   /np.sqrt(B**2*ksq**2-C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                   +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2.0*strain**2)))
                vec[i][j][l][0][1] = (1.0/hbar
                    *(2.0*A*ky+(ky*(-b*B*strain-C**2*(kx**2+kz**2)
                    +2*B**2*(kx**2+ky**2+kz**2)))
                    /np.sqrt(B**2*ksq**2-C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                    +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2*strain**2)))
                vec[i][j][l][0][2] = (1.0/hbar
                    *(2.0*A*kz+(kz*(-b*B*strain-C**2*(ky**2+kx**2)
                    +2.0*B**2*(kx**2+ky**2+kz**2)))
                    /np.sqrt(B**2*ksq**2-C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                    +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2*strain**2)))
        
                vec[i][j][l][1][0] = (1.0/hbar
                   *(2.0*A*kx+(kx*(b*B*strain+C**2*(ky**2+kz**2)
                   -2*B**2*(kx**2+ky**2+kz**2)))
                   /np.sqrt(B**2*ksq**2-C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                   +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2*strain**2)))
                vec[i][j][l][1][1] = (1.0/hbar
                   *(2.0*A*ky+(ky*(b*B*strain+C**2*(kx**2+kz**2)
                   -2.0*B**2*(kx**2+ky**2+kz**2)))
                   /np.sqrt(B**2*ksq**2-C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                   +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2*strain**2)))
                vec[i][j][l][1][2] = (1.0/hbar
                   *(2.0*A*kz+(kz*(b*B*strain+C**2*(ky**2+kx**2)
                   -2*B**2*(kx**2+ky**2+kz**2)))/np.sqrt(B**2*ksq**2
                   -C**2*(kx**2*ky**2+ky**2*kz**2+kz**2*kx**2)
                   +B*b*strain*(2.0*kz**2-kx**2-ky**2)+b**2*strain**2)))
           
    return vec 
    
def vec_test(vrs,command,kpoint,nbands):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Calculates the velocities from Uwe's two band model for STO. Model taken 
    from Uwe et. al. Jap. J. Appl. Phy. 24, 335-337 (1985).
    
    Input variables: vrs      - list of input variables from user input
                     constant - list of python supplied constants
                     command  - list of user input commands
                     kpoint   - k-point grid
                     nbands   - number of electron bands
                     
    Output variables: vec     - array of velocities for each band
       
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    
    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]

    c       = 0 #counts from 0 t- N1*N2*N3-1
    if len(kpoint) <=3:
        #Calculates the velocity of a point
        vec     = np.zeros(shape=(3*nbands))
        kx = kpoint[0]
        ky = kpoint[1]
        kz = kpoint[2]
        vec = INTERNAL_VEC_TEST(vrs,kx,ky,kz)
        
    elif len(kpoint)> 4 and len(kpoint)<=100:
        vec     = np.zeros(shape=(len(kpoint),3*nbands))
        #velocity not needed in band structure calculation
    else: 
        #calculates the velocity from an array of k-points
        vec     = np.zeros(shape=(N1,N2,N3,nbands,3))
        for i in range(N1):
            for j in range(N2):
                for l in range(N3):
                    kx = kpoint[c][0]
                    ky = kpoint[c][1]
                    kz = kpoint[c][2]
                    vecout = INTERNAL_VEC_TEST(vrs,kx,ky,kz)

                    vec[i][j][l][0][0] = vecout[0]
                    vec[i][j][l][0][1] = vecout[1]
                    vec[i][j][l][0][2] = vecout[2]
            
                    vec[i][j][l][1][0] = vecout[3]
                    vec[i][j][l][1][1] = vecout[4]
                    vec[i][j][l][1][2] = vecout[5]
                
                    vec[i][j][l][2][0] = vecout[6]
                    vec[i][j][l][2][1] = vecout[7]
                    vec[i][j][l][2][2] = vecout[8] 
                    
                    vec[i][j][l][3][0] = vecout[9]
                    vec[i][j][l][3][1] = vecout[10]
                    vec[i][j][l][3][2] = vecout[11]    
                    c+=1
                
    return vec
    
def INTERNAL_VEC_TEST(vrs,kx,ky,kz):
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
    
    This is an internal defination from which calculates the velocity at a point. 
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    hbar = sc.hbar
    ms = sc.m_e
    
    #Declare input variables
    E1      = vrs[29]
    E2      = vrs[30]
    Px      = vrs[31][0]
    Py      = vrs[31][1]
    Pz      = vrs[31][2]
    beta    = hbar/ms
    
    vecout = [0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0]
    
    vecout[0] = beta*kx
    vecout[1] = beta*ky
    vecout[2] = beta*kz
    
    vecout[3] = beta*kx
    vecout[4] = beta*ky
    vecout[5] = beta*kz
    
    vecout[6] = (beta*kx 
                + 2.0*kx*(Px*beta)**2/(hbar*np.sqrt((E1-E2)**2
                +4.0*((kx*Px*beta)**2+(ky*Py*beta)**2+(kz*Pz*beta)**2))))
    vecout[7] = (beta*ky 
                 + 2.0*ky*Py**2*beta**2/(hbar*np.sqrt((E1-E2)**2
                 +4.0*((kx*Px*beta)**2+(ky*Py*beta)**2+(kz*Pz*beta)**2))))
    vecout[8] = (beta*kz 
                 + 2.0*kz*Pz**2*beta**2/(hbar*np.sqrt((E1-E2)**2
                 +4.0*((kx*Px*beta)**2+(ky*Py*beta)**2+(kz*Pz*beta)**2))))
    
    vecout[9]  = (beta*kx 
                  - 2.0*kx*Px**2*beta**2/(hbar*np.sqrt((E1-E2)**2
                  +4.0*((kx*Px*beta)**2+(ky*Py*beta)**2+(kz*Pz*beta)**2))))
    vecout[10] = (beta*ky
                  - 2.0*ky*Py**2*beta**2/(hbar*np.sqrt((E1-E2)**2
                  +4.0*((kx*Px*beta)**2+(ky*Py*beta)**2+(kz*Pz*beta)**2))))
    vecout[11] = (beta*kz 
                  - 2.0*kz*Pz**2*beta**2/(hbar*np.sqrt((E1-E2)**2
                  +4.0*((kx*Px*beta)**2+(ky*Py*beta)**2+(kz*Pz*beta)**2))))
    
    return vecout
    
    
def twobandphon_vec(vrs,command,qpoints,qbands): 
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Determine the velocity of the phonons for a two band model
    
    Input variables: vrs     - List of input variables from main_transport.py
                     qpoints - qpoint grid
                     command - user input commands
                     qbands  - number of phonon bands
                     
    Output variables: vec - array of velocties as functions of qpoint and band 
                            index
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import numpy.linalg as la
    
    N1      = command[7] 
    N2      = command[8]
    N3      = command[9]
    mone   = vrs[14]
    mtwo   = vrs[15]
    keff   = vrs[36]
    alat   = vrs[3][0] #only uses the a lattice parameter
    c = 0 #counts from 0 until N1*N2*N3-1
    
    if len(qpoints) <=3:
        q = la.norm(qpoints) #magnitude of qvec
                
        if np.cos(q*alat) ==0 or q ==0:
            vec1 = 0.0
            vec2 = 0.0
            vec3 = 0.0
            vec4 = 0.0
            vec5 = 0.0
            vec6 = 0.0
        else:
            omenergy1 = np.sqrt((1.0/mone+1.0/mtwo)**2-4.0*np.sin(q*alat)**2/(mone*mtwo))
                
            vec1 = (-2.0*alat*keff*np.sin(alat*q)*np.cos(q*alat)
                   /(mone*mtwo*omenergy1*np.sqrt(keff*(1.0/mone+1.0/mtwo)
                   +keff*omenergy1)))
            vec2 = (-2.0*alat*keff*np.sin(alat*q)*np.cos(q*alat)
                   /(mone*mtwo*omenergy1*np.sqrt(keff*(1.0/mone+1.0/mtwo)
                   +keff*omenergy1)))
            vec3 = (-2.0*alat*keff*np.sin(alat*q)*np.cos(q*alat)
                   /(mone*mtwo*omenergy1*np.sqrt(keff*(1.0/mone+1.0/mtwo)
                   +keff*omenergy1)))
            if (mone*mtwo*omenergy1*np.sqrt(keff*(1.0/mone+1.0/mtwo)
                   -keff*omenergy1)) == 0:
                vec4 = 0.0
                vec5 = 0.0
                vec6 = 0.0
            else:
        
                vec4 = (2.0*alat*keff*np.sin(alat*q)*np.cos(q*alat)
                   /(mone*mtwo*omenergy1*np.sqrt(keff*(1.0/mone+1.0/mtwo)
                   -keff*omenergy1)))
                vec5 = (2.0*alat*keff*np.sin(alat*q)*np.cos(q*alat)
                   /(mone*mtwo*omenergy1*np.sqrt(keff*(1.0/mone+1.0/mtwo)
                   -keff*omenergy1)))
                vec6 = (2.0*alat*keff*np.sin(alat*q)*np.cos(q*alat)
                    /(mone*mtwo*omenergy1*np.sqrt(keff*(1.0/mone+1.0/mtwo)
                    -keff*omenergy1)))
       
        vec = np.array([vec1,vec2,vec3,vec4,vec5,vec6])
        
    else:
        vec = np.empty(shape=(N1,N2,N3,qbands,3))
        for i in range(N1):
            for j in range(N2):
                for l in range(N3):
                    qvec = np.array([qpoints[c][0],qpoints[c][1],qpoints[c][2]])
                    q = la.norm(qvec) #magnitude of qvec
                    
                    omenergy1 = np.sqrt((1.0/mone+1.0/mtwo)**2-4.0*np.sin(q*alat)**2/(mone*mtwo))
                    vec[i][j][l][0][0] = (2.0*alat*keff*np.sin(alat*q)
                                         *np.cos(q*alat)/(mone*mtwo*omenergy1
                                         *np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                         -keff*omenergy1)))
                    vec[i][j][l][0][1] = (2.0*alat*keff*np.sin(alat*q)
                                         *np.cos(q*alat)/(mone*mtwo*omenergy1
                                         *np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                         -keff*omenergy1)))
                    vec[i][j][l][0][2] = (2.0*alat*keff*np.sin(alat*q)
                                          *np.cos(q*alat)/(mone*mtwo*omenergy1
                                          *np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                          -keff*omenergy1)))
                    
                    vec[i][j][l][1][0] = (-2.0*alat*keff*np.sin(alat*q)
                                         *np.cos(q*alat)/(mone*mtwo*omenergy1
                                         *np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                         +keff*omenergy1)))
                    vec[i][j][l][1][1] = (-2.0*alat*keff*np.sin(alat*q)
                                          *np.cos(q*alat)/(mone*mtwo*omenergy1
                                          *np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                          +keff*omenergy1)))
                    vec[i][j][l][1][2] = (-2.0*alat*keff*np.sin(alat*q)
                                          *np.cos(q*alat)/(mone*mtwo*omenergy1
                                          *np.sqrt(keff*(1.0/mone+1.0/mtwo)
                                          +keff*omenergy1)))
                    c+=1
                    
    return vec

def INTERPOLATION(vrs,commands,filenames,mpname,eptype):
    """
    Author: Nicholas Pike and Matteo Giantomassi
    Email : Nicholas.pike@ulg.ac.be and matteo.giantomassi@uclouvain.be
    
    Runs interpolation scheme implemented in abipy to calculate the electron 
    energies and velocities on a course grid of points from a IRwedge or
    line of energies (for a bandstructure).
    
    Args:     vrs       - list of input variables defined by user
              commands  - user issued commands
              filenames - names of input and log files
              mpname    - mp number for materials project
              eptype    - electron bands or phonon bands
              
    Output:   kpt       - full array of k-points
              eigs      - eigenvalues on full grid
              vec       - velocity on full grid
              nband     - number of bands
    """
    import time
    import sys
    import numpy as np
    import file_manager as fm
    import cbes_timer as ct
    import grid_generator as gg
    from abipy import abilab

    timein    = time.time()
    #Setting up calculation for interpolation
    lpratio  = vrs[55]
    kmesh = [commands[7],commands[8],commands[9]]
    
    #generate kpoint gird of same dimensions as the interporlated grid
    kptfullred = gg.monkpackfrac(vrs,commands) 
        
    #first step: Determine if electron or phonon calculation
    if eptype == 'electron':
        #get electronic bands from material project
        ebands = abilab.ElectronBands.from_material_id(mpname,api_key=filenames[13])
        nband  = ebands.nband  #set number of electron bands

        #Now we prune the k-point mesh because there could be duplicates
        ebands = ebands.new_with_irred_kpoints(prune_step=2)
        timeout = time.time()
        ct.time_out(timeout-timein,'partial',filenames)    
        
        timein = time.time()
        fm.print_log(filenames,'','Starting interpolation of energies and velocities on mesh for electrons.')
        #now get energy bands and velocities        
        output= ebands.interpolate(lpratio=lpratio, kmesh=kmesh,verbose=0)
        results = output.interpolator.interp_kpts(kptfullred,dk1=True,dk2=False)
        vecs = results.dedk # shaped as [self.nsppol, len(kfrac_coords), self.nband, 3)]
        eigs = results.eigens # shaped as [nsppol, len(kfrac_coords), nband]
    
        fm.print_log(filenames,'','Finished interpolation of energies and velocities on mesh for electrons.')
        timeout =time.time()
        ct.time_out(timeout-timein,'partial',filenames)
           
    elif eptype == 'netcdf_electrons':
        #get electronic bands from netcdf
        ebands = abilab.ElectronBands.from_file(filenames[2])
        
        truth = np.empty(shape= (ebands.eigens.shape[0],ebands.eigens.shape[1]))
        erange = vrs[56]
        bandnum = []
        for k in range(ebands.eigens.shape[2]):
            for i in range(ebands.eigens.shape[0]):
                for j in range(ebands.eigens.shape[1]):
                    if ebands.eigens[i][j][k] <= ebands.fermie+erange and ebands.eigens[i][j][k] >= ebands.fermie-erange:
                        truth[i][j] = True
                if truth.all() == True:
                    bandnum = np.append(bandnum,k)
        #number of bands kept
        nband = int(bandnum.max() - bandnum.min())+1   
        
        #Now we can use only the bands in bandnum for the rest of the calculation
        clipped_eigs = np.empty(shape=(ebands.eigens.shape[0],ebands.eigens.shape[1],nband))
        clipped_occs = np.empty(shape=(ebands.eigens.shape[0],ebands.eigens.shape[1],nband))
        c = -1
        for k in bandnum:
            c+= 1
            for i in range(ebands.eigens.shape[0]):
                for j in range(ebands.eigens.shape[1]):
                    clipped_eigs[i][j][c] = ebands.eigens[i][j][int(k)]
                    clipped_occs[i][j][c] = ebands.occfacts[i][j][int(k)]
                    
        # create new instance of ElectronBands with the new eigens, occupation
        # numbers, and number of bands
        newebands = abilab.ElectronBands(ebands.structure,ebands.kpoints,
                                         clipped_eigs,ebands.fermie,clipped_occs,
                                         vrs[41],ebands.nspinor,ebands.nspden,
                                         nband_sk=None,smearing=None)
        
        #Now we prune the k-point mesh because there could be duplicates
        newebands = newebands.new_with_irred_kpoints(prune_step=2)
           
        #no need to check for duplicates if you use an abinit GS calculation
        fm.print_log(filenames,'','Starting interpolation of energies and velocities on mesh for electrons.')
        #now get energy bands and velocities        
        output  = newebands.interpolate(lpratio=lpratio, kmesh=kmesh,verbose=0)
        results = output.interpolator.interp_kpts(kptfullred,dk1=True,dk2=False)
        vecs = results.dedk # shaped as [self.nsppol, len(kfrac_coords), self.nband, 3)]
        eigs = results.eigens # shaped as [nsppol, len(kfrac_coords), nband]
    
        fm.print_log(filenames,'','Finished interpolation of energies and velocities on mesh for electrons.')
        timeout =time.time()
        ct.time_out(timeout-timein,'partial',filenames)
        
    elif eptype == 'netcdf_phonons':
       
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
        
        #Now we prune the k-point mesh because there could be duplicates
        newpbands = newpbands.new_with_irred_kpoints(prune_step=2)
        
        fm.print_log(filenames,'','Starting interpolation of energies and velocities on mesh for phonons.')
        #now get energy bands and velocities        
        output= newpbands.interpolate(lpratio=lpratio, kmesh=kmesh,verbose=0)
        results = output.interpolator.interp_kpts(kptfullred,dk1=True,dk2=False)
        vecs = results.dedk # shaped as [self.nsppol, len(kfrac_coords), self.nband, 3)]
        eigs = results.eigens # shaped as [nsppol, len(kfrac_coords), nband]
    
        fm.print_log(filenames,'','Finished interpolation of energies and velocities on mesh for phonons.')
        timeout =time.time()
        ct.time_out(timeout-timein,'partial',filenames)
                   
    elif eptype == 'phonon':
        fm.print_log(filenames,'warning','Function does not exist. Aborting')
        sys.exit()
        
        pbands = abilab.PhononBands.from_material_id(mpname,api_key=filenames[13]) #function does not exist...
        nband  = pbands.num_branches  #set number of phonon bands
        
        #Now we prune the k-point mesh because there could be duplicates
        pbands = pbands.new_with_irred_kpoints(prune_step=2)
        
        fm.print_log(filenames,'','Starting interpolation of energies and velocities on mesh.')
        #now get energy bands and velocities        
        output= pbands.interpolate(lpratio=lpratio, kmesh=kmesh,verbose=0)
        results = output.interpolator.interp_kpts(kptfullred,dk1=True,dk2=False)
        vecs = results.dedk # shaped as [self.nsppol, len(kfrac_coords), self.nband, 3)]
        eigs = results.eigens # shaped as [nsppol, len(kfrac_coords), nband]
         
        fm.print_log(filenames,'','Finished interpolation of energies and velocities on mesh.')
        timeout =time.time()
        ct.time_out(timeout-timein,'partial',filenames)


    return eigs,vecs,nband