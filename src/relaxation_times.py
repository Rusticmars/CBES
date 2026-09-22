# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 10:30:09 2016

@author: Nicholas Pike
@email : Nicholas.pike@ulg.ac.be

Purpose: Provides Modules for the relaxation time of electrons and phonons

Definations: tauelec()
             tauelecfile()
             relaxdefpot()
             relaxpiezo()
             relaxelecimp()
             relaxelecneutral()
             relaxelecpolar()
             relaxelecphon()
             relaxconst()
             relaxblochgruneisen()
             tauphon()
             relaxphonimp()
             relaxphonumklappcubic()
             relaxphonumklapp()
             relaxphonnormal()
             relaxphonboundary()
             relaxphonelectron()

Import as: import relaxation_times as rt
"""

"""
=============BEGIN MODULES====================
"""

def tauelec(vrs,command,choice,grid,phon_grid,qptgrid,filesin,omenergy,temp,
            nband,qband,mu):
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
        
    Determines the relaxation rate of electrons after the user selects which 
    menu option, and thus what calculation to run.
    
    Start by generating the menu and then calling the appropiate definations
    
    Input variables: vrs       - Input variables from main_transport.py
                     command   - user input choices for calculation
                     constants - python supplied constants
                     grid      - kpoints near fermi energy and associated 
                                 energies and velocities
                     phon_grid - qpoints, energies and velocities
                     qptgrid   - hightly reduced q-point gird
                     filesin   - list of input file names 
                     omenergy  - phonon energy
                     temp      - temperature of calculation
                     mu        - chemical potential at T
                         
    Output variables: tauelecarray - outputs an array of relaxation rates 
                                     calculated after the user selects which
                                     relaxation they want to include.
    
    Children: tauelecfile(filetelec)
              check_file(filetelec)
              relaxdefpot(vrs,command,grid) 
              relaxpiezo()
              relaxelecimp()
              relaxelecphon()
              relaxelecpolar()
              relaxconst()
              relaxelecneutral()
    """
    #The following information is required from the python distribution
    import numpy as np
    import file_manager as fm
    
   
    tauelecarray = np.empty(shape=(len(grid),0))
    if choice == 0:
        print("LOOK A GHOST!!!")
    elif choice== 1:
        check1 = fm.check_file(filesin[3])
        if check1 == True:
            tauelecarray= tauelecfile(command,filesin[3]) 
        else:
            fm.print_log('warning','The relaxation file was not found in the '\
                                'root directory.\n Please correct this.')
    elif choice == 2:
        tauelecarray = relaxdefpot(vrs,command,grid,temp) #acoustic phonon 
                                                          #deformation scattering
    elif choice == 3:
        tauelecarray = relaxpiezo(vrs,command,grid,temp) #piezoelectric scattering
    elif choice == 4:
        tauelecarray = relaxelecimp(vrs,command,grid,temp) #electron-impurity 
                                                           #scattering
    elif choice == 5:
        tauelecarray = relaxelecphon(vrs,command,grid,qptgrid,temp,nband,qband,mu) 
                                                    #electron-phonon scattering
    elif choice == 6:
        tauelecarray = relaxelecpolar(vrs,command,grid,qptgrid,temp,qband) 
                                           #electron-polar acoustic scattering
    elif choice == 7:
        tauelecarray = relaxconst(vrs,command,grid) #constant relaxation time
    elif choice == 8:
        tauelecarray = relaxelecneutral(vrs,command,grid,temp)
                                        #electron-neutral impurity scattering
    elif choice == 9:
        tauelecarray = relaxblochgruneisen(vrs,command,grid,temp)
                                        #isotropic Bloch-Gruneisen
                                        #phonon-limited scattering (metals)
    else:
        fm.print_log('warning','The flag tyrlax gave an incorrect option.'\
                               'Please correct\n the input file.')

    return tauelecarray

def tauelecfile(command, filename):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Creates an array of electron or phonon relaxation times from abinit data
    
    Input variables: command   - list of user supplied commands
                     filename  - name of the relaxation file
    
    Output variables: relax - an array of relaxation times
    
    *** NEEDS TO BE TESTED AND FIXED
       
    Children: None.              
    """     
    #The following information is required from the python distribution
    import numpy as np
    import file_manager as fm
    
    #First read in the data from the file into a very large array
    c = 0
    for line in open(filename):
            li=line.strip('\n')        #Removes any newline command
            if li.startswith("relaxinfo"):
                l=li.split(' ')
                N1 = int(l[1])
                N2 = int(l[2])
                N3 = int(l[3])
                nband  = int(l[4])
                relax = np.zeros(shape=(N1*N2*N3,nband))
            elif not li.startswith("#"): #Checks if the line does not start 
                                         #with a # character
                l = li.split(' ')      # splits the line at the space command   
                if not l[0] == '':
                    for i in range(nband):
                        relax[c][i] = float(l[i])
                    c+=1       
   
    #For debugging 
    if not command[11] == "no":
        fm.Print_out(relax,'energy_abinit','w',nband)
    #Debugging
    
    return relax
    
def relaxdefpot(vrs,command,grid,temp):
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
        
    Calculates the relaxation rate due to deformation-potential scattering by 
    acoustic modes assuming a non-spherical energy band with Kane energies
    as a function of k-point, temperature, and band index. Relaxation rate are
    taken from calculations with non-parabolic bands from 
    D. Rode PRB 3 3287 (1971).
     
    Input variables: vrs     - user supplied input variables
                     command - user commands from input file
                     grid    - grid of k-points
                     temp    - temperature of calculation
                     
    Output variables: taueff - gives the relaxation rate as a function of 
                               k-point
             
    Children: None.
    """
    #The following information is required from the python distribution
    import scipy.constants as sc
    import numpy as np
    import transport_coeffs as tc
    ms = sc.m_e
    kb = sc.k
    hbar = sc.hbar
    
    meff    = vrs[32]*ms  
    E1      = float(vrs[10])
    cl      = float(vrs[11])
    taueff  = np.empty(shape=(len(grid),1))
    
    Eg      = tc.get_energy_gap(vrs,command,temp)
    
    for i in range(len(grid)):
        kx = float(grid[i][0])
        ky = float(grid[i][1])
        kz = float(grid[i][2])
        k=np.sqrt(kx**2+ky**2+kz**2)
        Ezero = (hbar**2*k**2)/(2.0*ms)
                
        #Determine the relative weight of S and P components              
        alpha =np.sqrt(1.0+4.0*Ezero*(ms-meff)/(meff*Eg))
        a = np.sqrt(1.0/2.0*(1.0 + 1.0/alpha))
        d = 1.0/(1.0+(ms-meff)/(meff*alpha))
        if np.isnan(np.sqrt(1.0-a**2)):
            c = 0 
        else:
            c = np.sqrt(1.0-a**2)
        
              
        taueff[i][0] =((kb*temp*E1**2*ms*d*k)/(3.0*np.pi*hbar**3*cl)
                       *(3.0-8.0*c**2+6.0*c**4))
    
    return taueff
    
def relaxpiezo(vrs,command,grid,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Calculates the relaxation rate due to piezoelectric scattering.  Assuming 
    a non-spherical energy band with Kane energies as a function of k-point,
    temperature, and band index. Relaxation rate is taken from calculations 
    with non-parabolic bands from 
    D. Rode PRB 3 3287 (1971).
    
    Input variables: vrs     - user supplied input variables
                     command - user commands from input file
                     grid    - grid of k-points
                     temp    - temperature of calculation
                     logfile - name of log file
    
    Output variables: taueff - gives the relaxation rate as a function of k-point,
                               band index, and temperature
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    import transport_coeffs as tc
    
    ms = sc.m_e
    echarge = sc.elementary_charge
    epsnot = sc.epsilon_0
    hbar = sc.hbar
    kb = sc.k
    
    meff    = vrs[32]*ms
    eps     = float(vrs[2])
    P       = float(vrs[13])
    taueff = np.empty(shape=(len(grid),1))
    
    Eg    = tc.get_energy_gap(vrs,command,temp)
    
    for i in range(len(grid)):
        kx = grid[i][0]
        ky = grid[i][1]
        kz = grid[i][2]
        k=np.sqrt(kx**2+ky**2+kz**2)
        Ezero = (hbar**2*k**2)/(2.0*ms)
               
        #Determine the relative weight of S and P components              
        alpha =np.sqrt(1.0+4.0*Ezero*(ms-meff)/(meff*Eg))
        a = np.sqrt(1.0/2.0*(1.0 + 1.0/alpha))
        if np.isnan(np.sqrt(1.0-a**2)):
            c = 0 
        else:
            c = np.sqrt(1.0-a**2) 
        d = 1.0/(1.0+(ms-meff)/(meff*alpha))

    taueff[i][0] =((echarge**2*kb*temp*P**2*ms*d)
                   /(6.0*np.pi*hbar**3*k*eps*epsnot)*(3.0-6.0*c**2+4.0*c**4))

    return taueff
    
def relaxelecimp(vrs,command,grid,temp): 
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
        
    Calculates the relaxation rate due to impurity scattering.  Assuming 
    a non-spherical energy band with Kane energies as a function of k-point,
    temperature, and band index. Relaxation rate is taken from calculations 
    with non-parabolic bands from 
    D. Rode PRB 3 3287 (1971).
    D. Rode PRB 3 2534 (1971).
    
    Input variables: vrs     - array of variables from user input file
                     command - array of input commands from user input file
                     grid    - grid of k-points, energies, and velocities  
                     temp    - temperature of calculation
                     logfile - the name of the log file
    
    Output variables: taueff - gives the relaxation rate as a function of k-point,
                               band index, and temperature
    
    ***ADD CHEMICAL POTENTIAL DEPENDENT RELAXATION LENGTH
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    import transport_coeffs as tc
    ms = sc.m_e
    hbar = sc.hbar
    epsnot = sc.epsilon_0
    echarge = sc.elementary_charge
    kb = sc.k
        
    meff    = vrs[32]*ms
    eps     = float(vrs[2])
    density = float(vrs[22])
    taueff  = np.empty(shape=(len(grid),1))   
    
    Eg    = tc.get_energy_gap(vrs,command,temp)
    
    for i in range(len(grid)):
        #Determining the k-dependent quantities                
        kx = grid[i][0]
        ky = grid[i][1]
        kz = grid[i][2]
        k=np.sqrt(kx**2+ky**2+kz**2)
        Ezero = (hbar**2*k**2)/(2.0*ms)
                
        #Determine the relative weight of S and P components              
        alpha =np.sqrt(1.0+4.0*Ezero*(ms-meff)/(meff*Eg))
        a = np.sqrt(1.0/2.0*(1.0 + 1.0/alpha))
        
        #check if c is zero or not a number.  An nan error occurs when the sqrt 
        # is below computational accuracy.
        if np.isnan(np.sqrt(1.0-a**2)):
            c = 0 
        else:
            c = np.sqrt(1.0-a**2)
            
        d = 1.0/(1.0+(ms-meff)/(meff*alpha))
        
        Beta   = np.sqrt((echarge**2*density)/(epsnot*eps*kb*temp))
        D      = 1.0+2.0*(Beta*c/k)**2+3.0/4.0*(Beta*c/k)**4
        B      = ((4.0*k**2+8.0*c**2*(Beta**2+2.0*k**2)
                 +(3.0*Beta**4+6.0*(Beta*k)**2-8.0*k**4)*c**4/k**2)
                 /(Beta**2+4.0*k**2))
        square = (D*np.log(1.0+4.0*k**2/Beta**2)-B)
                                
        taueff[i][0] = (square*(echarge**4*density*ms*d)
                         /(8.0*np.pi*(epsnot*eps)**2*hbar**3*k**3))

    return taueff

def relaxelecneutral(vrs,commands,grid,temp):
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
    
    Calculation of the scattering rate due to Neutral impurity atoms based off 
    work by C. Erginsoy Phy. Rev. 79, 1013 (1950).
    
    Input variables: vrs       - input variables from user input
                     commands  - list of user supplied commands
                     grid      - k points used 
                     temp      - temperature
                     logfile   - name of the log file
                     
    Output variables: taueff  - relaxation time

    Children: None.                     
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    hbar = sc.hbar
    epsnot = sc.epsilon_0
    echarge = sc.elementary_charge
    me = sc.m_e

    mass    = vrs[32]*me #effective mass of conduction electron
    eps     = float(vrs[2])
    density = float(vrs[37]) #density of neutral atoms
    taueff  = np.empty(shape=(len(grid),1))   
    
    for i in range(len(grid)):
        taueff[i][0] = 20.0*hbar**3*eps*epsnot*density/(mass**2*echarge**2)
        
    return taueff    
    
def relaxelecpolar(vrs,command,grid,qptgrid,temp,qband):
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
    
    Calculation of the electron-polar acoustic mode scattering as given by
    D. Rode PRB 3 3287 (1971). Which assumes non-spherical energy bands and 
    produces a relaxation time as a function of temperature.
    
    Input variables: vrs       - input variables from user input
                     command   - list of user supplied commands
                     grid      - k points, energy, and velocity array
                     qptgrid   - hightly reduced grid of q-points 
                     temp      - temperature
                     qband     - number of phonon bands
                     
    Output variables: taueff   - relaxation time
        
    Children: None.    
    """
    #The following information is required from the python distribution
    import numpy as np
    import numpy.linalg as la
    import scipy.constants as sc
    import transport_coeffs as tc
    import energy_calls as ec
    ms = sc.m_e
    hbar = sc.hbar
    echarge = sc.elementary_charge
    epsnot = sc.epsilon_0
    
    meff    = vrs[32]*ms    
    epsinf  = float(vrs[1])
    eps     = float(vrs[2])
    Eg      = tc.get_energy_gap(vrs,command,temp)
    
    taueff = np.zeros(shape = (len(grid),1))
    lambdapluso = 0
    lambdaplusi = 0
    lambdaminuso = 0
    lambdaminusi = 0
    
    for i in range(grid.shape[0]): #loop over k points
        #Determining the k-dependent quantities                
        kpt       = np.array([grid[i][0],grid[i][1],grid[i][2]])   #kpoint
        Ezero      = (hbar**2*la.norm(kpt)**2)/(2.0*ms)
        alpha      = np.sqrt(1.0+4.0*Ezero*(ms-meff)/(meff*Eg))
        a          = np.sqrt(1.0/2.0*(1.0 + 1.0/alpha))
        if np.isnan(np.sqrt(1.0-a**2)):
            c = 0 
        else:
            c = np.sqrt(1.0-a**2)
        
        for j in range(grid.shape[0]): #loop over k-prime
            kppt  = np.array([grid[j][0],grid[j][1],grid[j][2]]) #vector of kp point
            
            #Now find the q-point
            qvec = kppt-kpt
            
            #Calculate the energy and velocity of this q-point which depends if 
            #the calculation is analytical or from abinit.
            c= 0
            if command[15] ==2:
                phon  =np.array([0,0])
                pvec = np.array ([ 0,0,0,0,0,0])
                for l in range(len(qptgrid)):
                    if qvec[0] == qptgrid[l][0] and qvec[1]==qptgrid[l][1]\
                        and qvec[2] == qptgrid[l][2] and c <2:
                        phon[c] = qptgrid[l][3]
                        pvec[3*c+0] = qptgrid[l][4]
                        pvec[3*c+1] = qptgrid[l][5]
                        pvec[3*c+2] = qptgrid[l][6]
                        c+=1                     
                
            else:
                fill = ''
                phon,pvec,qbands = ec.PHON_ENERGY_CALC(vrs,command,qvec,fill)
                
            for n in range(qbands):
                omega = phon[n]
            
                if la.norm(kppt) > la.norm(kpt):
                    kplus = kppt
                    Ezeroplus  = (hbar**2*la.norm(kplus)**2)/(2.0*ms)
                    alphaplus  = np.sqrt(1.0+4.0*Ezeroplus*(ms-meff)/(meff*Eg))
                    aplus  = np.sqrt(1.0/2.0*(1.0 + 1.0/alphaplus))
                    dplus = 1.0/(1.0+(ms-meff)/(meff*alphaplus))
                    
                    if np.isnan(np.sqrt(1.0-aplus**2)):
                        cplus = 0 
                    else:
                        cplus = np.sqrt(1.0-aplus**2)
                        
                    betaplus  = ((echarge**2*omega*ms*dplus)
                                /(4.0*np.pi*epsnot*hbar**2*la.norm(kpt))
                                *(1.0/epsinf-1.0/eps))
                                
                    Aplus = (a*aplus + (la.norm(kplus)**2+la.norm(kpt)**2)
                             /(2.0*la.norm(kplus)*la.norm(kpt))*c*cplus)

                    lambdapluso  += (betaplus*(Aplus**2
                                    *np.log(la.norm(kplus -kpt)/(la.norm(kplus-kpt)))
                                    -Aplus*c*cplus-a*aplus*c*cplus))
                    lambdaplusi  += (betaplus*(((la.norm(kplus)**2
                                    +la.norm(kpt)**2)/(2.0*la.norm(kplus)
                                    *la.norm(kpt)))*Aplus**2
                                    *np.log(la.norm(kplus+kpt)/la.norm(kplus-kpt))
                                    -Aplus**2-1.0/3.0*c**2*cplus**2))
                    lambdaminuso += 0.0
                    lambdaminusi += 0.0            

                elif la.norm(kppt)< la.norm(kpt):
                    kminus = kppt
                    Ezerominus = (hbar**2*la.norm(kminus)**2)/(2.0*ms) 
                    alphaminus = np.sqrt(1.0+4.0*Ezerominus*(ms-meff)/(meff*Eg))
                    aminus = np.sqrt(1.0/2.0*(1.0 + 1.0/alphaminus))
                    dminus= 1.0/(1.0+(ms-meff)/(meff*alphaminus))
                    if np.isnan(np.sqrt(1.0-aminus**2)):
                        cminus = 0 
                    else:
                        cminus = np.sqrt(1.0-aminus**2) 
                    betaminus = ((echarge**2*omega*ms*dminus)
                                /(4.0*np.pi*epsnot*hbar**2*la.norm(kpt))
                                *(1.0/epsinf-1.0/eps))
                                
                    Aminus = (a*aminus + (la.norm(kminus)**2
                             +la.norm(kpt)**2)/(2.0*la.norm(kminus)
                             *la.norm(kpt))*c*cminus)
                        
                    lambdaminuso += (betaminus*(Aminus**2
                                    *np.log(la.norm(kminus -kpt)
                                    /(la.norm(kminus-kpt)))-Aminus*c*cminus
                                    -a*aminus*c*cminus))
                    lambdaminusi += ((betaminus*(((la.norm(kminus)**2
                                      +la.norm(kpt)**2)/(2.0*la.norm(kminus)
                                      *la.norm(kpt)))*Aminus**2
                                      *np.log(la.norm(kminus+kpt)
                                      /la.norm(kminus-kpt))-Aminus**2
                                      -1.0/3.0*c**2*cminus**2)))
                    lambdapluso += 0 
                    lambdaplusi += 0                

                else: # if kpt2 and k are the same, then no phonons!
                    lambdaminuso += 0
                    lambdaminusi += 0
                    lambdapluso += 0 
                    lambdaplusi += 0
            
        taueff[i][0] = (lambdapluso-lambdaplusi)+(lambdaminuso-lambdaminusi)

    return taueff

def relaxelecphon(vrs,command,grid,qptgrid,temp,nband,qbands,mu):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Calculates the relaxation rate due of the electron-phonon interaction due to 
    to outgoing and incoming phonons which are emitted or absorbed. This 
    relaxation rate is taken from calculations with parabolic bands from 
    Himmetoglu et al PRB 90, 241204(R) (2014).
    
    Input variables: vrs       - input variables from main_transport.py]
                     command   - user commands from input file
                     grid      - k-point, energy and velocity array
                     qptgrid   - highly reduced q-point grid
                     qbands    - number of phonon bands
                     temp      - temperature of calculation
                     nband     - number of electron bands
                     qband     - number of phonon bands
                     mu        - value of the chemical potential at temp
                     
    Output variables: relaxphon - array of relaxation rates as a function of 
                                  temperature
                                  
    TODO: modify for materials project phonons and netcdf phonons
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    import energy_calls as ec
    import numpy.linalg as la
    echarge = sc.elementary_charge
    epsnot = sc.epsilon_0
    kb = sc.k
    ev_to_J = sc.eV
    hbar = sc.hbar
        
    epsinf = float(vrs[1])
    eps    = float(vrs[2])
    vol    = vrs[51]
    theta  = echarge**2*np.pi/(vol*epsnot)*(1.0/epsinf-1.0/eps) #constant part
                                                                #of the 
                                                                #relaxation rate
    relaxphon = np.zeros(shape = (len(grid),1))
    beta = 1/(kb*temp)
    sigma  = 0.05*ev_to_J        #energy spread of delta function 
    
    for i in range(grid.shape[0]): # loop over k points
        #Determine all k-dependent quantities
        kpt  = np.array([grid[i][0],grid[i][1],grid[i][2]]) # vector of k point
        velk = np.array([grid[i][4],grid[i][5],grid[i][6]]) # vector v_k
        Ek   = grid[i][3]  # Energy of k point
        intsum = 0 #resets intsum counter
        
        for j in range(grid.shape[0]): #loop over kp point
            kppt  = np.array([grid[j][0],grid[j][1],grid[j][2]]) #vector of kp 
                                                                 #point
            Ekp   = grid[j][3]
            velkq = np.array([grid[j][4],grid[j][5],grid[j][6]]) # vector of v_kp
            
            #Catch out of bounds errors on the Fermi function for the k prime 
            #point            
            if (Ekp-mu)>= 10.0*kb*temp:
                Fnkp = 0.0
            elif (Ekp-mu)<= 10.0*kb*temp:
                Fnkp = 1.0
            else:
                Fnkp  = 1.0/(np.exp(beta*(Ekp-mu))+1.0)

            #Now find the q-point
            qvec = kppt - kpt
            
            #Calculate the energy and velocity of this q-point which depends if 
            #the calculation is analytical or from abinit.
            c= 0
            if command[15] ==2:
                phon  =np.array([0,0])
                pvec = np.array ([ 0,0,0,0,0,0])
                for l in range(len(qptgrid)):
                    if np.abs(qvec[0]-qptgrid[l][0])<= 1e-5 \
                        and np.abs(qvec[1]-qptgrid[l][1])<= 1e-5  \
                        and np.abs(qvec[2]-qptgrid[l][2])<= 1e-5 and c <2:
                        phon[c] = qptgrid[l][3]
                        pvec[3*c+0] = qptgrid[l][4]
                        pvec[3*c+1] = qptgrid[l][5]
                        pvec[3*c+2] = qptgrid[l][6]
                        c+=1          
                    else:
                        phon[c] = 0.0
                        pvec[3*c+0] = 0.0
                        pvec[3*c+1] = 0.0
                        pvec[3*c+2] = 0.0
            else:
                phon,pvec,qband = ec.PHON_ENERGY_CALC(vrs,command,qvec,'')
            
            for n in range(qbands):
                omega = phon[n]   #energy of phonon at point q for the nth band            
                
                #Catch q=0 which would give infinite results!
                if la.norm(qvec) == 0 or omega ==0:
                    intsum+=0  # Should skip this point as q =0
                else:
                    Nqv     = 1.0/(np.exp(hbar*omega*beta)-1.0)          
                
                    if la.norm(kppt) >la.norm(kpt):
                        #phonon is absorbed
                        Wp      = Ekp+hbar*omega
                        gauss2  = (1.0/(np.sqrt(2.0*np.pi)*sigma)
                                   *np.exp(-(Ek -Wp)**2/(2.0*sigma**2)))
                        step    = (omega/np.dot(qvec,qvec)
                                   *(1.0-np.dot(velk,velkq)/(la.norm(velk)
                                   *la.norm(velkq)))*(1.0+Nqv-Fnkp)*gauss2)
                        
                    elif la.norm(kppt)<la.norm(kpt):
                        #phonon is emitted
                        Wm      = Ekp-hbar*omega
                        gauss1  = (1.0/(np.sqrt(2.0*np.pi)*sigma)
                                  *np.exp(-(Ek -Wm)**2/(2.0*sigma**2)))
                        step    = (omega/np.dot(qvec,qvec)
                                  *(1.0-np.dot(velk,velkq)/(la.norm(velk)
                                  *la.norm(velkq)))*(Nqv+Fnkp)*gauss1)                    

                    else:
                        #Nothing should happen as q = 0
                        step = 0.0

                    intsum+=step              
                
        relaxphon[i][0] = intsum*theta
        
    return relaxphon

def relaxconst(vrs,command,grid):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be

    Calculates the relaxation RATE (1/tau, matching every other relax*
    function here -- see tauelec()'s "tauelec is calculated as a rate!!"
    comment in parallel_calls.py) assuming a constant, user-supplied
    relaxation TIME (tauconst, in seconds, vrs[57]).

    Input variables: vrs     - user supplied input variables (vrs[57] =
                               tauconst, in seconds)
                     command - input commands from user input file
                     grid    - grid of k-points that meet energy conditions

    Output variables: tauratearray - array of relaxation RATEs (1/s)

    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np

    tauconst = vrs[57]
    tauratearray = np.full(shape=(len(grid),1), fill_value=1.0/tauconst)

    return tauratearray


def relaxblochgruneisen(vrs,command,grid,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be

    Calculates the relaxation RATE (1/tau, matching every other relax*
    function here) for ISOTROPIC Bloch-Gruneisen phonon-limited electron
    scattering -- the standard acoustic-phonon-limited-resistivity model
    for a simple metal (Ziman; Ashcroft & Mermin), giving the textbook
    T^5 (T << debye) to linear-T (T >> debye) crossover:

        rho(T) = A * (T/debye)^5 * integral_0^(debye/T) of
                 t^5 / [(e^t - 1)(1 - e^-t)] dt

    This is an ISOTROPIC approximation: the rate returned is the SAME at
    every k-point in `grid` (it varies only with `temp`), obtained by
    inverting the simple Drude relation rho = meff/(n*e^2*tau) using this
    material's own electron density (elecden) and effective mass
    (masseff) -- it does NOT model any anisotropy in the scattering
    process itself (any anisotropy in the resulting conductivity tensor
    still comes entirely from the real band velocities in `grid`). The
    coupling constant that sets the overall magnitude (bgcoupling,
    vrs[60]) is NOT derived here from first principles -- a true ab
    initio value needs real electron-phonon matrix elements this
    codebase doesn't compute -- so it must be supplied directly, playing
    the same role E1 (defeng) plays for relaxdefpot. In the T >> debye
    limit this reduces to rho(T) -> A*T/(4*debye), so A equals 4*debye
    times the material's high-T linear resistivity slope.

    Input variables: vrs     - user supplied input variables (vrs[42] =
                               debye temperature, K; vrs[32] = masseff,
                               units of the free-electron mass; vrs[21] =
                               elecden, m^-3; vrs[60] = bgcoupling, Ohm*m)
                     command - input commands from user input file
                     grid    - grid of k-points that meet energy conditions
                     temp    - temperature of calculation (K)

    Output variables: tauratearray - array of relaxation RATEs (1/s),
                                     identical at every grid point

    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    from scipy.integrate import quad
    import scipy.constants as sc

    ms = sc.m_e
    echarge = sc.e

    debye      = float(vrs[42])
    meff       = float(vrs[32])*ms
    density    = float(vrs[21])
    coupling_A = float(vrs[60])

    def integrand(t):
        return t**5 / ((np.exp(t) - 1.0) * (1.0 - np.exp(-t)))

    x_max = debye / max(temp, 1E-3)  # guard only against temp==0/negative
    integral, _ = quad(integrand, 1E-10, x_max)

    resistivity = coupling_A * (temp / debye)**5 * integral
    rate = density * echarge**2 * resistivity / meff

    tauratearray = np.full(shape=(len(grid), 1), fill_value=rate)

    return tauratearray


def tauphon(vrs,commands,choice,grid,filesin,omergy,mu,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Calculates the phonon relaxation rates from either abinit data or analytic 
    functions selected by the user vai the input file.
    
    Input variables: vrs       - Input variables from user input file
                     commands  - user input chpices for calculation
                     grid      - qpoints energies and velocities
                     filesin   - name of input file for abinit data
                     omergy    - array of phonon energies
                     mu        - chemical potential
                     temp      - temperature
    
    Output variables: tauphonarray - outputs an array as a function of temperature,
                                     q-point, and band index
       
    Children: check_file()
              tauelecfile()
              relaxphonimp()
              relaxphonumklappcubic()
              relaxboundary()
              relaxconst()
              relaxphonnormal()
              relaxphonumlkapp()
              relaxphonelectron()
    """
    #The following information is required from the python distribution
    import numpy as np
    import file_manager as fm
    
    tauphonarray = np.empty(shape=(len(grid),0))
    if choice == 0:
        print("I see dead people!!!")
    elif choice ==1:
        check1 =fm.check_file(filesin[4])
        if check1 == True:
            tauphonarray= tauelecfile(commands,filesin[3])  
        else:
            fm.print_log('warning','The file for the phonon relaxation times was'\
                                 'not found.\n Please correct this.')
            
    elif choice == 2:
        tauphonarray = relaxphonimp(vrs,commands,grid,temp) 
                                                  #phonon -impurity scattering
    elif choice == 3:
        tauphonarray = relaxphonumklappcubic(vrs,commands,grid,temp) 
                                 #phonon-Umklapp Scattering for cubic structure
    elif choice == 4:
        tauphonarray = relaxphonboundary(vrs,commands,grid,temp) #phonon boundary 
    elif choice == 5:
        tauphonarray = relaxconst(vrs,commands,grid) #Constant Phonon Relaxation time
    elif choice ==6:
        tauphonarray = relaxphonnormal(vrs,commands,grid,temp) 
                                                     #Normal phonon scattering
    elif choice ==7:
        tauphonarray = relaxphonumklapp(vrs,commands,grid,temp)
                                                    #phonon-umklapp scattering 
    elif choice ==8:
        tauphonarray = relaxphonelectron(vrs,commands,grid,mu,temp) 
                                                  #phonon-electron scattering 
        
    else:
        fm.print_log('warning','The user supplied input variable, typrlax,'\
                                'is set to\n an unexceptable value. Please'\
                                'correct this.')
        
    return tauphonarray

def relaxphonimp(vrs,command,grid,temp):
    """
    Author: Nicholas Pike
    Email:  Nicholas.pike@ulg.ac.be
        
    Determines the relaxation time as a function of q and band 
    using an analytic model for phonon relaxation due to impurities.  Model 
    taken from Klemens Phys. Rev. 119, 507 (1960).
    
    Input variables: vrs     - input variables supplied by the user
                     command - user supplied input commands
                     grid    - an array of q-points, energies, and velocities
                     temp    - calculation temperature
    
    Output variables: taueff - Relaxation time as a function of q-point and 
                               band index.
       
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    hbar = sc.hbar
    vol    = vrs[51]


    mion   = vrs[34]  #mass of ion
    taueff = np.empty(shape=(len(grid),1))
    M = 0
    ratio = 0

    if isinstance(vrs[33],np.ndarray):
        for i in range(vrs[33].shape[0]):
            mimp = vrs[33][i][0]
            f = vrs[33][i][1]
            #Determine mass ratio
            M += f*mimp+(1.0-f)*mion
            ratio += f*(mimp-M)**2/M**2+(1.0-f)*(mion-M)**2/M**2
    else:
        mimp   = vrs[33]  #mass of impurity
        f      = vrs[35]  #concentration of impuritites 
        #Determine mass ratio
        M = f*mimp+(1.0-f)*mion
        ratio = f*(mimp-M)**2/M**2+(1.0-f)*(mion-M)**2/M**2

    for i in range(len(grid)):
        En = grid[i][3]/hbar
        vx = grid[i][4]
        vy = grid[i][5]
        vz = grid[i][6]
               
        vec = np.sqrt(vx**2+vy**2+vz**2)
        #Determine frequency dependent constant                    
        A = vol*En**4/(4.0*np.pi*vec**3)

        #Now calculate the relaxation time
        tauimp = A*ratio  
        
        taueff[i][0] = tauimp
    
    return taueff  
    
def relaxphonumklappcubic(vrs,command,grid,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Determines the relaxation time as a function of temperature and energy 
    using an analytic model for umklapp scattering.
    From Julian Phys. Rev. 137, 128 (1965)
    
    Input variables: vrs      - input variables supplied by the user
                     command  - user supplied input commands
                     grid     - an array of q-points, energies, and velocities
                     temp     - calculation temperature
    
    Output variables:  taueff - relaxation time as a function of temperature
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    kb = sc.k
    
    Debye = vrs[42] # Debye temperature of material
    avgm  = vrs[28] # Average mass of material
    grun  = vrs[44] # grunesien parameter which is mode dependent.
    vol   = vrs[51]
    
    taueff = np.empty(shape=(len(grid),1))
    
    constant = kb*Debye*avgm*np.power(vol,3.0/2.0)/(grun**2)
    grun_func = 0.1287/(1.0-0.514*1.0/grun+0.228*1.0/grun**2)
    
    for i in range(len(grid)):
        En = grid[i][3]
        taueff[i][0] = (Debye/(En**2*temp)*np.exp((Debye/temp-1.0)/3.0)
                      *grun_func*constant)
    
    return taueff   
    
def relaxphonumklapp(vrs,command,grid,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Determines the relaxation time as a function of temperature and energy 
    using an analytic model for umklapp scattering.
    From G. A. Slack,The Thermal Conductivity of Nonmetallic Crystals.
    Elsevier (1979)
    
    Input variables: vrs      - input variables supplied by the user
                     command  - user supplied input commands
                     grid     - an array of q-points, energies, and velocities
                     temp     - calculation temperature
    
    Output variables:  taueff - relaxation time as a function of temperature
        
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    NA = sc.N_A
    kb = sc.k
    hbar = sc.hbar
    
    alat  = vrs[3][0] #use only the first dimension
    Debye = vrs[42] # Debye temperature of material
    massone = vrs[14] 
    masstwo = vrs[15]
    grun  = vrs[44] # grunesien parameter which is mode dependent.
    beta  = 2.0
    taueff = np.empty(shape=(len(grid),1))

    
    Const = (20.0*np.pi/3.0*NA*hbar*np.power(6.0*np.pi**2/4.0,1.0/3.0)
             *((1.0+5.0/9.0*beta)/(1+beta)) *grun**2
             /(np.abs(massone-masstwo)*alat**2))
    
    for i in range(len(grid)):
        En = grid[i][3]
        taueff[i][0]= Const*(temp/Debye)*np.power(En/kb*temp,2.0)
    
    taueff = np.empty(shape=(len(grid),1))

    return taueff  
    
def relaxphonnormal(vrs,command,grid,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Determines the relaxation time as a function of temperature and energy 
    using an analytic model for Normal scattering
    
    Input variables: vrs      - input variables supplied by the user
                     command  - user supplied input commands
                     grid     - an array of q-points, energies, and velocities
                     temp     - calculation temperature
    
    Output variables:  taueff - relaxation time as a function of temperature
        
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    
    taueff = np.empty(shape=(len(grid),1))
    c= 0
    for i in range(len(command[14])):
        if command[14][i] == 3 and c==0:
            tauuk = relaxphonumklappcubic(vrs,command,grid,temp)
            c = 1
        elif command[14][i] == 7 and c==0:
            tauuk = relaxphonumklapp(vrs,command,grid,temp)
            c = 1
        else:
            tauuk = 0.0
    
    taueff = 1/2.0*tauuk 
    
    return taueff
    
def relaxphonboundary(vrs,commands,grid,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Determines the relaxation time as a function of temperature and energy 
    using an analytic model for boundary scattering
    From Lasse Bjerg, PHD Thesis page 21
    
    Input variables: vrs     - list of input variables from user input
                     command - list of user supplied commands
                     grid    - grid of k-points near the Fermi-energy
                     temp    - temperature of calculation
                     
    Output variables: taueff - array of relaxation times
    
    Children: None.                   
    """
    #The following information is required from the python distribution
    import numpy as np
    import numpy.linalg as la
    
    lx = vrs[18]
    ly = vrs[19]
    lz = vrs[20]   
    taueff = np.empty(shape=(len(grid),1))
    #Determine smallest dimension using built in function from numpy package
    length = [lx,ly,lz]
    minlength = np.amin(length)    
    for i in range(len(grid)):
        #determine the magnitude of a vector using numpy.la package
        vec = [grid[i][4],grid[i][5],grid[i][6]]
        vecnorm = la.norm(vec)
        
        taueff[i][0] = vecnorm/minlength
        
    return taueff
    
def relaxphonelectron(vrs,commands,phongrid,grid,chem,temp): 
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
    
    Determines the relaxation time as a function of temperature and energy 
    using an analytic model for phonon-electron scattering.  From Ziman 2001
    
    Input variables: vrs      - list of input variables from user input
                     command  - list of user supplied commands
                     phongrid - grid of q-points, energies and velocities
                     grid     - reduced grid of k-points, energies, and velocities 
                     chem     - chemical potential
                     temp     - temperature of calculation
                     
    Output variables: taueff - array of relaxation times
    
    Children: None.                   
    """
    #The following information is required from the python distribution
    import numpy as np
    import numpy.linalg as la
    import scipy.constants as sc
    hbar = sc.hbar
    ms = sc.m_e
    kb = sc.k
    
    adef = vrs[10]
    meff = vrs[32]*ms
    d    = vrs[7] #density of material
    
    const = adef**2.0*meff**3.0/(4.0*np.pi*hbar**4.0*d)
    taueff = np.empty(shape=(len(phongrid),1))
    
    for i in range(len(phongrid)):
        x  = phongrid[i][3]/(kb*temp)  #reduced phonon energy
        for j in range(len(grid)):
            vec = la.norm([grid[j][4],grid[j][5],grid[j][6]]) #electron velocity
            Er = grid[j][3]/(kb*temp) #reduced electron energy
                        
            mu = chem/(kb*temp)        #reduced chemical energy
            x_func = x /(1.0-np.exp(-x))
        
            taueff[i][0] += (const*(vec/Er)*x_func
                            *(x-np.log((1.0+np.exp(Er-mu+x**2.0/(16.0*Er)+x/2.0)
                            /(1.0+np.exp(Er-mu+x**2.0/(16.0*Er)-x/2.0))))))
    
    return taueff
    