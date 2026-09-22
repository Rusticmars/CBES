# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 10:32:07 2016

@author: Nicholas Pike
@email: Nicholas.pike@ulg.ac.be

Purpose: Modules and definations needed for the calculation of the transport
        coefficients including the parameters controlling the calculation such 
        as the temperature spread and energy gap as a function of temperature
        
Defination: get_temperature()
            get_energy_gap()
            OnsagerT()
            OnsagerT1()
            TRANSPORT_COEFFS()
            T_LOOP()

Import as: import transport_coeffs as tc
"""
"""
============BEGIN MODULES =======================
"""
def get_temperature(command,index):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Calculates a temperature scale with linear or logrithmic spacing
    
    Input variables: command - list of user supplied commands
                     index - temperature being calculated
                     
    Output variables: Temp  - the temperature
        
    Children: None.    
    """
    Tstep   = command[4]
    Tmin    = command[5]
    Tmax    = command[6]
    temp = 0.0
    if command[17] == 1:
        #linear temperature spacing
        temp = Tmin+float(index)*(Tmax-Tmin)/Tstep
    elif command[17] == 2:
        #log spacing of the temperature
        temp = Tmin+Tmax**(float(index)/(Tstep-1.0))
    
    return temp
    
def get_energy_gap(vrs,command,temp):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Calculate the energy gap for the relaxation calculations using two different models
    
    Input variables:  vrs     - list of user supplied input variables
                      command - array of user commands
                      temp    - temperature being calculated
                      
    Output variables: Egapt   - energy gap at temperature T
    
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    kb = sc.k
    
    egapt     = 0
    egap      = vrs[4]
    valpha    = vrs[17]
    vbeta     = vrs[45]
    sdonnel   = vrs[46]
    avgdonnel = vrs[47] 
    alpha     = vrs[48]
    egapp     = vrs[49]
    kappa     = vrs[50]
    
    if command[18] == 1:
        #use the varshni equation to give the temperature dependence of the 
        #band gap
        egapt = egap - valpha*temp**2/(temp+vbeta)
    elif command[18] == 2: 
        #use the method proposed by o'Donnell and Chen
        x     = avgdonnel/(2.0*kb*temp)
        egapt = (egap - sdonnel*avgdonnel
                 *((1.0+np.exp(-2.0*x))/(1.0-np.exp(-2.0*x))-1.0))
    elif command[18] == 3:
        #use method proposed by thermal expansion
        egapt = egap -3.0*alpha*temp*egapp/kappa
        
    else:
        #Program should never get to this point
        print( "Ghost call in get_energy_gap.  Contact developer.")
        
    return egapt
    
def OnsagerT(vrs,command,grid,phon_grid,tauelec,tauphon,filesin,temp,mu): 
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be  
    
    Calculates all the onsager coefficients (to zero order) at a set temperature.
    
    Input variables: vrs       - input variables from main_transport.py                 
                     command   - user supplied input commands
                     grid      - grid if used k-points, energies, and velocities
                     phon_grid - grid of q-points, energies, and velocities
                     tauelec   - electron relaxation time as a function of
                                 k-point, band index, and temperature
                     tauphon   - phonon relaxation time as a function of 
                                 q-point, band index, and temperature 
                     filesin   - name of output and log file
                     temp      - temperature of calculation
                     mu        - chemical potential
    
    Output variables: onsager_out - single vector containing all the onsager 
                                    coefficients to zeroth order
        
    Children: print_out   
    """
    #The following information is required from the python distribution
    import numpy as np
    import scipy.constants as sc
    import file_manager as fm
    import grid_generator as gg
    
    kb      = sc.k #J per K
    echarge = sc.elementary_charge # coloumbs
    N       = command[7]*command[8]*command[9]
    # Electron spin degeneracy (vrs[59]): 2.0 for a non-spin-polarized grid
    # (each band assumed doubly occupied by both spins, the original/only
    # behavior), 1.0 when READ_FERMI_SURFACE_GRID has already concatenated
    # genuinely distinct up/down bands -- see that function and vrs[59]'s
    # own comment in input_check.py's varsl default list.
    spin_degeneracy = vrs[59]

    beta   = 1.0/(kb*temp)
    onsager_out = np.empty(shape=(6,3,3))
        
    # Get rotation grid to rotate velocities, which are along kx,ky,kz of the lattice 
    # to lie along the x,y,z cartesian directions in the lab frame.
    rep_mat,tmat,vol = gg.get_lattice(vrs,command,filesin)                                           
    
    lee   = np.zeros(shape=(3,3))
    leq   = np.zeros(shape=(3,3))
    lqe   = np.zeros(shape=(3,3))
    lqq   = np.zeros(shape=(3,3))
    lqpq  = np.zeros(shape=(3,3))
    lqpe  = np.zeros(shape=(3,3))

    
    dfelec = 0.0
    dfphon = 0.0
        
    vvtdf = np.empty(shape=(3,3))
    vvtdn = np.empty(shape=(3,3))

    for i in range(grid.shape[0]): #counts over k points
        En = grid[i][3]  #electron energy
        vecarr = np.array([grid[i][4],grid[i][5],grid[i][6]])  
        
        #rotate velocities
        vecarr = np.dot(vecarr,np.transpose(tmat))
                   
        dfelec = -beta*np.exp(beta*(En-mu))/(np.exp(beta*(En-mu))+1.0)**2.0
                #derivative of the fermi function with respect to energy

        if np.dot(vecarr, vecarr) == 0.0:
            # Group velocity is exactly zero at this k-point -- a band
            # extremum (e.g. Gamma, common for a VBM/CBM). Deformation-
            # potential scattering (relaxdefpot) has an explicit factor of
            # k, so its rate ALSO vanishes there, giving tau=1/rate -> inf.
            # The true physical contribution v^2*tau ~ k^2*(1/k) = k -> 0
            # in this limit (v ~ k near a parabolic band extremum) -- a
            # well-defined ZERO, not an indeterminate form. Evaluating
            # vecarr(=0) * tauelec(=inf) naively gives 0*inf = NaN, which
            # then poisons lee/leq/lqe/lqq (running sums over ALL k-points)
            # for the entire temperature point. Skip explicitly instead
            # (equivalent to contributing the zero matrix, the correct
            # physical limit) rather than let one grid point's NaN corrupt
            # every Onsager coefficient.
            vvtdf = np.zeros(shape=(3,3))
        else:
            vvtdf  = np.outer(vecarr,vecarr)*tauelec[i][0]*dfelec

        #onsager matrix elements
        lee += vvtdf*echarge**2.0*spin_degeneracy/(N*vol)
        leq += vvtdf*(En-mu)/temp*echarge*spin_degeneracy/(N*vol)
        lqe += vvtdf*(En-mu)*echarge*spin_degeneracy/(N*vol)
        lqq += vvtdf*(En-mu)**2.0/temp*spin_degeneracy/(N*vol)

        #print out electron velocity elements for each k-point
        fm.Print_out(vvtdf,'elec_vvtdf','a',5)

    for i in range(phon_grid.shape[0]):
        En = phon_grid[i][3]
        vecs  = np.array([phon_grid[i][4],phon_grid[i][5],phon_grid[i][6]]) 
        
        #rotate velocities
        vecs = np.dot(vecs,np.transpose(tmat))
    
        #dfphon  = -beta*np.exp(beta*En)/(np.exp(beta*En)-1.0)**2.0
        if En*beta < 0.0:
            dfphon = 0.0
        elif np.abs(En*beta) >= 710.4:  #any number larger than 710.4 is below the machine limit
            dfphon = 0.0
        elif En*beta == 0.0:
            # cosh(0)-1 == 0 -- a genuine singularity of the Bose-Einstein
            # occupation derivative as En->0, not just a numerical edge
            # case. Reached in practice by the all-zero placeholder q-point
            # PHON_GRID_CONFIGT inserts when there are no real phonon data
            # (this workflow's tycpl=0/no-phonon-data case) -- that entry
            # isn't a real phonon, so its contribution should be exactly
            # zero, not NaN/inf.
            dfphon = 0.0
        else:
            dfphon = -1.0/2.0*beta/(np.cosh(beta*En)-1.0)

        vvtdn = np.outer(vecs,vecs)*tauphon[i][0]*dfphon
                        
        #onsager matrix elements
        lqpq += vvtdn*En*En/temp*2.0/(N*vol)
        
    #output all coefficients
    onsager_out[0][:][:] = -lee
    onsager_out[1][:][:] =  leq
    onsager_out[2][:][:] =  lqe
    onsager_out[3][:][:] = -lqq
    onsager_out[4][:][:] = -lqpq
    onsager_out[5][:][:] =  lqpe
                   
    return onsager_out
           
def OnsagerT1(vrs,commands,grid,qptgrid,telec,tphon,nband,qband,filesin,temp,mu): 
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be  
    
    Calculates all the onsager coefficients (to first order) at a set temperature.
    This is done by looping over all k points and k' points near the Fermi energy.
    Checks are then made on the derivatives of the Fermi function and the Fermi
    Function for possible error messages.  Next, the coupling terms are calculated
    for absorbed or emitted phonons. Finally the onsager coefficients are calculated
    and stored.
    
    Input variables: vrs       - input variables from main_transport.py
                     commands  - user supplied input commands
                     grid      - grid if used k-points, energies, and velocities
                     qptgrid   - hightly reduced grid of qpoints
                     telec     - electron relaxation time as a function of k-point, band index, and temperature
                     tphon     - phonon relaxation time as a function of 1-point, band index, and temperature
                     nband     - number of electron bands
                     qband     - number of phonon bands
                     filesin   - name of output and log file
                     temp      - temperature of calculation
                     mu        - chemical potential
    
    Output variables: onsager_out - Single vector containting all the onsager
                                    coefficients
       
    Children: get_lattice()
              phon_energy_calls()
    """
    #The following information is required from the python distribution
    import numpy as np
    import numpy.linalg as la
    import scipy.constants as sc
    import energy_calls as ec
    import grid_generator as gg
    
    hbar    = sc.hbar
    kb      = sc.k
    ev_to_J = sc.eV
    echarge = sc.elementary_charge
    epsnot  = sc.epsilon_0
    
    beta   = 1.0/(kb*temp)  
    epsinf = float(vrs[1])
    eps    = float(vrs[2])
    vol    = vrs[51] #This is the volume of a unit cell
    sigma  = 0.05*ev_to_J        #energy spread of delta function
    N      = commands[7]*commands[8]*commands[9]

    
    onsager_out = np.zeros(shape=(6,3,3))
    
    # Get rotation grid to rotate velocities, which are along kx,ky,kz of the lattice 
    # to lie along the x,y,z cartesian directions in the lab frame.
    rep_mat,tmat,vol = gg.get_lattice(vrs,commands,filesin)     
    
    leea   = np.zeros(shape=(3,3))
    leqa   = np.zeros(shape=(3,3))
    lqea   = np.zeros(shape=(3,3))
    lqqa   = np.zeros(shape=(3,3))
    lqpqa  = np.zeros(shape=(3,3))
    lqpea  = np.zeros(shape=(3,3))
    leqb   = np.zeros(shape=(3,3))
    lqqb   = np.zeros(shape=(3,3))
    lqpqb  = np.zeros(shape=(3,3))
    lqpeb  = np.zeros(shape=(3,3))
                     
    for i in range(grid.shape[0]): #counts over k points for first summation
        kpt    = np.array([grid[i][0],grid[i][1],grid[i][2]])  
        En     = grid[i][3]# kpoint energy
        vecarr = np.array([grid[i][4],grid[i][5],grid[i][6]])
        #rotate velocities
        vecarr = np.dot(vecarr,np.transpose(tmat))

        #Catch out of bounds errors for derivative of Fermi function for k
        if (En-mu) >=10.0*kb*temp and (En-mu)<=10.0*kb*temp: 
            dfelec = 0.0
        else:    
            dfelec = -beta*np.exp(beta*(En-mu))/(np.exp(beta*(En-mu))+1.0)**2
                                 
        #Fermi function for k
        if En < mu-10.0*kb*temp:
            felec = 1.0
        elif En <= mu+10.0*kb*temp:
            felec = 1.0/(1.0+np.exp(beta*(En-mu))) 
        else: 
            felec  = 0.0
            
        for j in range(grid.shape[0]): #counts over kp points for second summation
                                       # and first correction
            kppt    = np.array([grid[j][0],grid[j][1],grid[j][2]])
            Enp     = grid[j][3] #kprime energy
            vecarrp = np.array([grid[j][4],grid[j][5],grid[j][6]])  
            #rotate velocities
            vecarrp = np.dot(vecarrp,np.transpose(tmat))

            #derivative of Fermi function for k'                    
            if (Enp-mu) >=10.0*kb*temp and (Enp-mu)<=10.0*kb*temp: 
                dfelecp = 0.0
            else:    
                dfelecp = (-beta*np.exp(beta*(Enp-mu))
                           /(np.exp(beta*(Enp-mu))+1.0)**2)
                
            #Fermi function for k'  
            if Enp < mu-10.0*kb*temp:
                felecp = 1.0
            elif Enp <= mu+10.0*kb*temp:
                felecp =  1.0/(1.0+np.exp(beta*(Enp-mu)))
            else: 
                felecp  = 0.0
            
            #Now phonon terms
            qvec = kppt-kpt
            
            #Calculate the energy and velocity of this q-point which depends if 
            #the calculation is analytical or from abinit.
            c= 0
            if commands[15] ==2:
                phon  = np.array(shape=(1,qband))
                pvec  = np.array (shape=(1,3*qband))
                for l in range(len(qptgrid)):
                    if abs(qvec[0] - qptgrid[l][0]) <= 1E-7 and abs(qvec[1]-qptgrid[l][1])<= 1E-7  \
                        and abs(qvec[2] - qptgrid[l][2])<= 1E-7 :
                        phon[c]     = qptgrid[l][3]
                        pvec[3*c+0] = qptgrid[l][4]
                        pvec[3*c+1] = qptgrid[l][5]
                        pvec[3*c+2] = qptgrid[l][6]
                        c += 1                     
                
            else:
                phon,pvec,qbands = ec.PHON_ENERGY_CALC(vrs,commands,qvec,'')
                
            for n in range(qband):
                omega    = phon[n]
                vecarrph = np.array([pvec[3*n+0],pvec[3*n+1],pvec[3*n+2]])
                #rotate velocities
                vecarrph = np.dot(vecarrph,np.transpose(tmat))
                                   
                #derivative of Bose function for q                    
                if hbar*omega >= 5.0*ev_to_J: #cut off at 5eV
                    dphonp = 0.0
                elif hbar*omega <=5.0*ev_to_J:
                    dphonp = 0.0
                else:
                    dphonp  = (-beta*np.exp(beta*hbar*omega)
                              /(np.exp(beta*hbar*omega)-1.0)**2 )
                
                #Catch q=0  and om = 0 
                if omega == 0 or la.norm(qvec) ==0:
                    nphon = 0.0
                    theta = 0.0
                else:
                    nphon   = 1.0/(np.exp(beta*hbar*omega)-1.0)
                    theta   = (np.pi*echarge**2*omega
                              /(vol*epsnot*la.norm(qvec)**2)*(1.0/epsinf-1.0/eps))
                                            
                #Determine if a phonon is emitted or absorbed
                #to calculate Ftwo, Fthree, Gtwo, and Gthree
                if la.norm(kppt) >la.norm(kpt):
                    #phonon is absorbed
                    Wp      = Enp+hbar*omega
                    Wpg     = En-Enp 
                    piplusg = (theta/(np.sqrt(2.0*np.pi)*sigma)
                               *np.exp(-(hbar*omega -Wpg)**2/(2.0*sigma**2)))                  
                    piplus  = (theta*1.0/(np.sqrt(2.0*np.pi)*sigma)
                               *np.exp(-(En -Wp)**2/(2.0*sigma**2)))                  
                    Ftwo    = (nphon+felec)*piplus
                    Fthree  = (felecp-felec)*piplus
                    Gone    = (nphon+1.0-felecp)*piplusg
                    Gtwo    = -(nphon+felec)*piplusg
                                                
                elif la.norm(kppt)<la.norm(kpt):
                    #phonon is emitted
                    Wm       = Enp-hbar*omega
                    Wmg      = Enp-En
                    piminusg = (theta/(np.sqrt(2.0*np.pi)*sigma)
                                *np.exp(-(omega -Wmg)**2/(2.0*sigma**2)))
                    piminus  = (theta*1.0/(np.sqrt(2.0*np.pi)*sigma)
                               *np.exp(-(En -Wm)**2/(2.0*sigma**2)))
                    Ftwo     = (nphon +1.0-felec)*piminus
                    Fthree   = (felecp-felec)*piminus    
                    Gone     = -(nphon +felecp)*piminusg
                    Gtwo     = (nphon+1.0-felec)*piminusg

                else:
                    #Nothing should happen as q = 0
                    Ftwo   = 0.0
                    Fthree = 0.0 
                    Gone   = 0.0
                    Gtwo   = 0.0  
                
                    
                #lee matrix elements
                leea += np.outer(vecarr,vecarrp)*telec[i][0]*telec[j][0]*Ftwo*dfelecp*np.power(echarge,2.0)*(2.0/(N*vol)) 
                leqa += np.outer(vecarr,vecarrp)*telec[i][0]*telec[j][0]*Ftwo*dfelecp*(En-mu)/temp*echarge*(2.0/(N*vol))  
                leqb += np.outer(vecarr,vecarrp)*telec[i][0]*tphon[j][0]*Fthree*dphonp*hbar*omega/temp*echarge*(2.0/(N*vol))  
                lqea += np.outer(vecarr,vecarrp)*telec[i][0]*telec[j][0]*Ftwo*dfelecp*(En-mu)*echarge*(2.0/(N*vol))  
                lqqa += np.outer(vecarr,vecarrp)*telec[i][0]*telec[j][0]*Ftwo*dfelecp*(En-mu)*(Enp-mu)/temp*(2.0/(N*vol)) 
                
                lqqb  += np.outer(vecarr,vecarrph)*telec[i][0]*tphon[j][0]*Fthree*dphonp*(En-mu)*hbar*omega/temp*(2.0/(N*vol))  
                lqpqa += np.outer(vecarr,vecarrph)*omega*hbar*tphon[i][0]*telec[j][0]*dfelec*(En-mu)/temp*Gone*(2.0/(N*vol)) 
                lqpqb += np.outer(vecarr,vecarrph)*omega*hbar*tphon[i][0]*telec[j][0]*dfelec*(En-mu)/temp*Gtwo*(2.0/(N*vol)) 
                lqpea += np.outer(vecarr,vecarrph)*omega*hbar*tphon[i][0]*telec[j][0]*dfelec*Gone*2.0*echarge/(N*vol)
                lqpeb += np.outer(vecarr,vecarrph)*omega*hbar*tphon[i][0]*telec[j][0]*dfelec*Gtwo*2.0*echarge/(N*vol)

                    
    #output all coefficients
    onsager_out[0][:][:] = -leea
    onsager_out[1][:][:] =  (leqa+leqb)
    onsager_out[2][:][:] =  lqea
    onsager_out[3][:][:] = -(lqqa+lqqb)
    onsager_out[4][:][:] = -(lqpqa+lqpqb)
    onsager_out[5][:][:] = -(lqpea+lqpeb)

    return onsager_out
    
def TRANSPORT_COEFFS(vrs,command,chemT,oc0,oc1,filesin):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    This definition calculates the transport coefficients and chooses what 
    coefficients to calculate depending on the type of calculation run by the 
    user. 
    
    Input variables: command - list of user supplied commands
                     vrs     - list of user input variables
                     chemT   - chemical potential as a function of temperature
                     oc0     - array of zero order onsager coefficients
                     oc1     - array of first order onsager coefficients
                    
    Output variables: None.
    
    TODO: Currently uses matrix multiplication to do division A/B = A*B^-1. 
          However, since matrix multiplication is not unique should we check that
          B^-1*A gives the same answer?
          

    Children: print_out()
              print_log()              
    """
    #The following information is required from the python distribution
    import numpy as np
    import os
    import file_manager as fm
    import scipy.constants as sc
    import matplotlib.pyplot as plt
    
    kb      = sc.k
    J_to_eV = 1.0/sc.eV
    echarge = sc.elementary_charge
    leetot  = leqtot = lqetot = lqqtot = lqpqtot = lqpetot = []
    
    #First we will determine the type of calculation, and then determine what 
    #coefficients to calculate.
    outfile = filesin[9]
    
    density = vrs[21]+vrs[22]+vrs[37]
    Tstep   = command[4]
    
    if command[0] != 0: 
        fm.print_log(filesin,'comment','The thermoelectric transport coefficients are'\
                                ' being\n calculated as functions of temperature.')
        
        #create array of temperatures
        temp_array = np.empty(shape=(Tstep))        
        for i in range(Tstep):
            temp_array[i]= get_temperature(command,i)
        
        #create an array of each onsager matrix element
        lee0  = oc0[:,0,:,:] # lee0 had dimensions (number_t_steps, 3,3)        
        leq0  = oc0[:,1,:,:]
        lqe0  = oc0[:,2,:,:]
        lqq0  = oc0[:,3,:,:]
        lqpq0 = oc0[:,4,:,:]
        lqpe0 = oc0[:,5,:,:]
        lee1  = oc1[:,0,:,:]
        leq1  = oc1[:,1,:,:]
        lqe1  = oc1[:,2,:,:]
        lqq1  = oc1[:,3,:,:]
        lqpq1 = oc1[:,4,:,:]
        lqpe1 = oc1[:,5,:,:]
        
        fileonscof     = outfile+'.onsagercofs'
        onsagcofs      = np.zeros(shape=(temp_array.shape[0],110))
        
        #fill onsagcofs array
        for i in range(temp_array.shape[0]):
            onsagcofs[i,0] = temp_array[i]
            onsagcofs[i,1:10]    = lee0[i].flatten()
            onsagcofs[i,10:19]   = leq0[i].flatten()
            onsagcofs[i,19:28]   = lqe0[i].flatten()
            onsagcofs[i,28:37]   = lqq0[i].flatten()
            onsagcofs[i,37:46]   = lqpq0[i].flatten()
            onsagcofs[i,46:55]   = lqpe0[i].flatten()
            onsagcofs[i,55:64]   = lee1[i].flatten()
            onsagcofs[i,64:73]   = leq1[i].flatten()
            onsagcofs[i,73:82]   = lqe1[i].flatten()
            onsagcofs[i,82:91]   = lqq1[i].flatten()
            onsagcofs[i,91:100]  = lqpq1[i].flatten()
            onsagcofs[i,100:109] = lqpe1[i].flatten()
            
        #print array of onsager matrix elements
        fm.Print_out(onsagcofs,fileonscof,'w',110)

        # Create empty arrays
        kappatot   = kappazero   = np.empty(shape=(temp_array.shape[0],3,3))
        seebecktot = seebeckzero = np.empty(shape=(temp_array.shape[0],3,3))
        pelttot    = peltzero    = np.empty(shape=(temp_array.shape[0],3,3))
        peltphtot  = peltphzero  = np.empty(shape=(temp_array.shape[0],3,3))
        condtot    = condzero    = np.empty(shape=(temp_array.shape[0],3,3))
        kappaphtot = kappaphzero = np.empty(shape=(temp_array.shape[0],3,3))
        mobtot     = mobzero     = np.empty(shape=(temp_array.shape[0],3,3))
        ZTtot      = ZTzero      = np.empty(shape=(temp_array.shape[0],3,3))
        lorenztot  = lorenzzero  = np.empty(shape=(temp_array.shape[0],3,3))
        phondrag   = mat1        = np.empty(shape=(temp_array.shape[0],3,3))
        mat2       = mat3        = np.empty(shape=(temp_array.shape[0],3,3))
        mat4       = leetot      = np.empty(shape=(temp_array.shape[0],3,3))
        leqtot     = lqetot      = np.empty(shape=(temp_array.shape[0],3,3))
        lqqtot     = lqpqtot     = np.empty(shape=(temp_array.shape[0],3,3))
        lqpetot                  = np.empty(shape=(temp_array.shape[0],3,3))
        
        Lor_zero  = np.pi**2.0/3.0*(kb/echarge)**2.0        
        
        for i in range(temp_array.shape[0]):
            #preprocess zeroth and first order arrays by element-wise addition
            leetot[i,:,:]  = np.add(lee0[i],lee1[i])
            leqtot[i,:,:]  = np.add(leq0[i],leq1[i])
            lqetot[i,:,:]  = np.add(lqe0[i],lqe1[i])
            lqqtot[i,:,:]  = np.add(lqq0[i],lqq1[i])
            lqpqtot[i,:,:] = np.add(lqpq0[i],lqpq1[i])
            lqpetot[i,:,:] = np.add(lqpe0[i],lqpe1[i])
        
            # Calculate the thermoelectric transport coefficients to zeroth and first 
            # order
            kappazero[i,:,:]    = np.multiply(np.subtract(np.multiply(lee0[i],lqq0[i]),np.multiply(leq0[i],lqe0[i])),np.linalg.inv(lee0[i]))
            kappatot[i,:,:]     = np.multiply(np.subtract(np.multiply(leetot[i],lqqtot[i]),np.multiply(leqtot[i],lqetot[i])),np.linalg.inv(leetot[i]))
            seebeckzero[i,:,:]  = np.multiply(leq0[i],np.linalg.inv(lee0[i]))
            seebecktot[i,:,:]   = np.multiply(leqtot[i],np.linalg.inv(leetot[i]))
            phondrag[i,:,:]     = np.subtract(seebecktot[i],seebeckzero[i])  
            peltzero[i,:,:]     = np.multiply(lqe0[i],np.linalg.inv(lee0[i])) 
            pelttot[i,:,:]      = np.multiply(lqetot[i],np.linalg.inv(leetot[i]))
            peltphzero[i,:,:]   = np.zeros(shape=(3,3)) # np.divide(lqpq0,lqpe0)  division by zero error!
                                                    # Since lqpe is not defined at zeroth order
            peltphtot[i,:,:]   = np.multiply(lqpetot[i],np.linalg.inv(leetot[i]))
            condzero[i,:,:]    = lee0[i]
            condtot[i,:,:]     = leetot[i]
            kappaphzero[i,:,:] = np.multiply(np.subtract(np.multiply(lee0[i],lqpq0[i]),np.multiply(leq0[i],lqpe0[i])),np.linalg.inv(lee0[i]))
            kappaphtot[i,:,:]  = np.multiply(np.subtract(np.multiply(leetot[i],lqpqtot[i]),np.multiply(leqtot[i],lqpetot[i])),np.linalg.inv(leetot[i]))
            mobzero[i,:,:]     = condzero[i]/(echarge*density)        
            mobtot[i,:,:]      = condtot[i]/(echarge*density)
            #needed to be pre-calculated
            mat1[i,:,:]        = np.multiply(np.multiply(condzero[i],np.multiply(seebeckzero[i],seebeckzero[i])),np.linalg.inv(np.add(kappazero[i],kappaphzero[i])))
            mat2[i,:,:]        = np.multiply(np.multiply(condtot[i],np.multiply(seebecktot[i],seebecktot[i])),np.linalg.inv(np.add(kappatot[i],kappaphtot[i])))
            mat3[i,:,:]        = np.multiply(kappazero[i],np.linalg.inv(condzero[i]))
            mat4[i,:,:]        = np.multiply(kappatot[i],np.linalg.inv(condtot[i]))
            for i in range(Tstep):
                ZTzero[i,:,:]      = mat1[i,:,:]*temp_array[i]
                ZTtot[i,:,:]       = mat2[i,:,:]*temp_array[i]
                lorenzzero[i,:,:]  = mat3[i,:,:]/(Lor_zero*temp_array[i])
                lorenztot[i,:,:]   = mat4[i,:,:]/(Lor_zero*temp_array[i])
        
        #Now we store the data from each of the thermoelectric coefficients to each order
        filecondtot    = outfile+'.cond'
        filekapptot    = outfile+'.kappa'
        fileseebtot    = outfile+'.seeb'
        filepelttot    = outfile+'.pelt'
        filepeltphtot  = outfile+'.peltph'
        filekappphtot  = outfile+'.kappaph'
        filemobtot     = outfile+'.mobility'
        filezttot      = outfile+'.ZT'
        filelorztot    = outfile+'.Lorenz'
        filecondzero   = outfile+'.condzero'
        filekappzero   = outfile+'.kappazero'
        fileseebzero   = outfile+'.seebzero'
        filepeltzero   = outfile+'.peltzero'
        filepeltphzero = outfile+'.peltphzero'
        filekappphzero = outfile+'.kappaphzero'
        filemobzero    = outfile+'.mobilityzero'
        fileztzero     = outfile+'.ZTzero'
        filelorzzero   = outfile+'.Lorenzzero'
        filephdrag     = outfile+'.phondrag'
        filechempot    = outfile+'.chempot'
        
        #declare arrays for thermoelectric plots         
        kappatotpt   = kappazeropt   = np.zeros(shape=(temp_array.shape[0],7))
        seebecktotpt = seebeckzeropt = np.zeros(shape=(temp_array.shape[0],7))
        pelttotpt    = peltzeropt    = np.zeros(shape=(temp_array.shape[0],7))
        peltphtotpt  = peltphzeropt  = np.zeros(shape=(temp_array.shape[0],7))
        condtotpt    = condzeropt    = np.zeros(shape=(temp_array.shape[0],7))
        kappaphtotpt = kappaphzeropt = np.zeros(shape=(temp_array.shape[0],7))
        mobtotpt     = mobzeropt     = np.zeros(shape=(temp_array.shape[0],7))
        ZTtotpt      = ZTzeropt      = np.zeros(shape=(temp_array.shape[0],7))
        lorenztotpt  = lorenzzeropt  = np.zeros(shape=(temp_array.shape[0],7))
        phondragpt                   = np.zeros(shape=(temp_array.shape[0],7)) 
        chempotpt                    = np.zeros(shape=(temp_array.shape[0],2)) 
        
        #set first column to the temperature
        kappatotpt[:,0]   = kappazeropt[:,0]   = temp_array[:]
        seebecktotpt[:,0] = seebeckzeropt[:,0] = temp_array[:]
        pelttotpt[:,0]    = peltzeropt[:,0]    = temp_array[:]
        peltphtotpt[:,0]  = peltphzeropt[:,0]  = temp_array[:]
        condtotpt[:,0]    = condzeropt[:,0]    = temp_array[:]
        kappaphtotpt[:,0] = kappaphzeropt[:,0] = temp_array[:]
        mobtotpt[:,0]     = mobzeropt[:,0]     = temp_array[:]
        ZTtotpt[:,0]      = ZTzeropt[:,0]      = temp_array[:]
        lorenztotpt[:,0]  = lorenzzeropt[:,0]  = temp_array[:]
        phondragpt[:,0]   = chempotpt[:,0]     = temp_array[:]
        
        #fill in the rest of the matrix with the transport coefficients
        for i in range(Tstep):
            chempotpt[i,1] =chemT[i]
            for j in range(1,7):
                kappazeropt[i,j]   = kappazero[i][np.triu_indices(3)][int(j-1)]
                kappatotpt[i,j]    = kappatot[i][np.triu_indices(3)][int(j-1)]
                seebeckzeropt[i,j] = seebeckzero[i][np.triu_indices(3)][int(j-1)]
                seebecktotpt[i,j]  = seebecktot[i][np.triu_indices(3)][int(j-1)]
                phondragpt[i,j]    = phondrag[i][np.triu_indices(3)][int(j-1)]
                peltzeropt[i,j]    = peltzero[i][np.triu_indices(3)][int(j-1)]
                pelttotpt[i,j]     = pelttot[i][np.triu_indices(3)][int(j-1)]
                peltphzeropt[i,j]  = peltphzero[i][np.triu_indices(3)][int(j-1)]
                peltphtotpt[i,j]   = peltphtot[i][np.triu_indices(3)][int(j-1)]
                condzeropt[i,j]    = condzero[i][np.triu_indices(3)][int(j-1)]
                condtotpt[i,j]     = condtot[i][np.triu_indices(3)][int(j-1)]
                kappaphzeropt[i,j] = kappaphzero[i][np.triu_indices(3)][int(j-1)]
                kappaphtotpt[i,j]  = kappaphtot[i][np.triu_indices(3)][int(j-1)]
                mobzeropt[i,j]     = mobzero[i][np.triu_indices(3)][int(j-1)]
                mobtotpt[i,j]      = mobtot[i][np.triu_indices(3)][int(j-1)]
                ZTzeropt[i,j]      = ZTzero[i][np.triu_indices(3)][int(j-1)]
                ZTtotpt[i,j]       = ZTtot[i][np.triu_indices(3)][int(j-1)]
                lorenzzeropt[i,j]  = lorenzzero[i][np.triu_indices(3)][int(j-1)]
                lorenztotpt[i,j]   = lorenztot[i][np.triu_indices(3)][int(j-1)]

        #print all information to data files
        fm.Print_out(condtotpt,filecondtot,'w',6)
        fm.Print_out(kappatotpt,filekapptot,'w',6)
        fm.Print_out(seebecktotpt,fileseebtot,'w',6)
        fm.Print_out(pelttotpt,filepelttot,'w',6) 
        fm.Print_out(peltphtotpt,filepeltphtot,'w',6)
        fm.Print_out(kappaphtotpt,filekappphtot,'w',6)
        fm.Print_out(mobtotpt,filemobtot,'w',6) 
        fm.Print_out(ZTtotpt,filezttot,'w',6)        
        fm.Print_out(lorenztotpt,filelorztot,'w',6)   
        fm.Print_out(condzeropt,filecondzero,'w',6)
        fm.Print_out(kappazeropt,filekappzero,'w',6)
        fm.Print_out(seebeckzeropt,fileseebzero,'w',6)
        fm.Print_out(peltzeropt,filepeltzero,'w',6) 
        fm.Print_out(peltphzeropt,filepeltphzero,'w',6)
        fm.Print_out(kappaphzeropt,filekappphzero,'w',6)
        fm.Print_out(mobzeropt,filemobzero,'w',6) 
        fm.Print_out(ZTzeropt,fileztzero,'w',6)        
        fm.Print_out(lorenzzeropt,filelorzzero,'w',6)  
        fm.Print_out(phondragpt,filephdrag,'w',6)  
        fm.Print_out(chempotpt,filechempot,'w',2) 

        fm.print_log(filesin,'comment','The thermoelectic coefficients are stored in'\
                               ' the\n output files similar to %s'\
                               %filecondtot)
        
        if any('SPYDER' in name for name in os.environ):
            #Now plot the files to the spyder terminal
            plt.figure(figsize=(12,12))
            plt.subplot(5,2,1)
            plt.plot(condtotpt[:,0],condtotpt[:,1],'-b',\
                     condzeropt[:,0],condzeropt[:,1],'-or')
            plt.ylabel('Conductivity [1/$\Omega m$]')
            plt.xlabel('Temperature [K]')
        
            plt.subplot(5,2,2)
            plt.plot(mobtotpt[:,0],mobtotpt[:,1],'-b',\
                     mobzeropt[:,0],mobzeropt[:,1],'-or')
            plt.ylabel('Mobility [$m^2/Vs$]')
            plt.xlabel('Temperature [K]')
        
            plt.subplot(5,2,3)
            plt.plot(kappatotpt[:,0],kappatotpt[:,1],'-b',\
                     kappazeropt[:,0],kappazeropt[:,1],'-or')
            plt.ylabel('Thermal Electrons [$W/mK$]')
            plt.xlabel('Temperature [K]')

            plt.subplot(5,2,4)
            plt.plot(kappaphtotpt[:,0],kappaphtotpt[:,1],'-b',\
                     kappaphzeropt[:,0],kappaphzeropt[:,1],'-or')
            plt.ylabel('Thermal Phonons [$W/mK$]')
            plt.xlabel('Temperature [K]')
        
            plt.subplot(5,2,5)
            plt.plot(seebecktotpt[:,0],seebecktotpt[:,1],'-b',\
                     seebeckzeropt[:,0],seebeckzeropt[:,1],'-or',\
                     phondragpt[:,0],phondragpt[:,1],'-og')
            plt.ylabel('Seebeck [$V/K$]')
            plt.xlabel('Temperature [K]')
                        
            plt.subplot(5,2,6)
            plt.plot(chempotpt[:,0],chempotpt[:,1]*J_to_eV,'-b')
            plt.ylabel('Chemical Potential [$eV$]')
            plt.xlabel('Temperature [K]')
            
            plt.subplot(5,2,7)
            plt.plot(pelttotpt[:,0],pelttotpt[:,1],'-b',\
                     peltzeropt[:,0],peltzeropt[:,1],'-or')
            plt.ylabel('Peltier_ele [$V$]')
            plt.xlabel('Temperature [K]')        
            
            plt.subplot(5,2,8)
            plt.plot(peltphtotpt[:,0],peltphtotpt[:,1],'-b',\
                     peltphzeropt[:,0],peltphzeropt[:,1],'-or')
            plt.ylabel('Peltier_ph [$V$]')
            plt.xlabel('Temperature [K]')    
            
            plt.subplot(5,2,9)
            plt.plot(ZTtotpt[:,0],ZTtotpt[:,1],'-b',\
                     ZTzeropt[:,0],ZTzeropt[:,1],'-or')
            plt.ylabel('ZT []')
            plt.xlabel('Temperature [K]')  
    
            plt.subplot(5,2,10)
            plt.plot(lorenztotpt[:,0],lorenztotpt[:,1],'-b',\
                     lorenzzeropt[:,0],lorenzzeropt[:,1],'-or')
            plt.ylabel('$L/L_0$ []')
            plt.xlabel('Temperature [K]')
        else: 
           fm.print_log(filesin,'comment','Data not plotted since you are using'\
                        ' a terminal or a script.')
           
    return 
 
def T_LOOP(vrs,commands,filesin,kpt,grid,phon_grid,omenergy,pvec,nband,qband,chem):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Run the program, which gets called for each temperature, and calculate all the important 
    quantities for each individual temperature. This includes the relaxation rates and Onsager 
    coefficients.
    
    Input variables: vrs       - user supplied variables for the calculation
                     commands  - list of file commands from user input
                     filesin   - list of input files
                     temp      - temperature
                     kpt       - kpoint gird
                     grid      - reduced k-point grid
                     phon_grid - reduced q-point grid
                     omenergy  - phonon energy array
                     pvec      - phonon velocities
                     nband     - number of electron bands
                     qband     - number of phonon bands
                     chem      - chemical potential at all temperatures
                     
    Output variables: output  - array of all onsager coefficients at all temperatures   
    
    Children:  parallel_over_temp()
               print_log()
    """
    #The following information is required from the python distribution
    import file_manager as fm
    import parallel_calls as pc 
    import grid_config as gc
    
    Tstep   = commands[4]     
    
    fm.print_log(filesin,'','\nCalculating the Onsager matrix elements.\n')
    
    if commands[15] == 2:
        qptgrid = gc.search_phon_grid(vrs,commands,filesin,grid)
        
    else: 
        qptgrid = []
               
    output0,output1  = pc.parallel_over_temp(Tstep,vrs,commands,filesin,kpt,grid,
                                             phon_grid,qptgrid,omenergy,nband,
                                             qband,chem)
           
    return output0,output1
    
