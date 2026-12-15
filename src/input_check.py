# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 10:22:07 2016

@author: Nicholas Pike
@email : Nicholas.pike@ulg.ac.be

Purpose: Declare modules which relate to the reading in and checking of the 
         user supplied input file.  This includes modules that check the input
         variables for consistancy and those input variables which control 
         user supplied quantities, such as temperature scale, energy gap type 
         etc.
 
Definations: CHECKRUNTYPE()
             CHECKVERSION()
             PRINT_VARCHECK()
             READ_INPUT

Import as: import as ic
"""
#Global Variables
logfile = ''
max_core_number = 0.0


def get_tycalc_mode(tycalc):
    """Return the calculation workflow selected by a tycalc value."""
    return {
        1: 'model',
        2: 'model',
        3: 'json',
        4: 'netcdf',
        5: 'fermi_surface',
    }.get(tycalc)


"""
============ BEGIN MODULES=============
"""
def CHECKRUNTYPE(tfile):
    """
    Author: Nicholas Pike
    Email:  Nicholas.pike@ulg.ac.be
    
    This defination is the first one read by the program.  It determines where
    the calculation is being run, either on a terminal or from SPYDER and acts
    accordingly.  It also checks that the log file name is unique.  Note that 
    this module sets three global variables that are used by other files. 
    Therefore, these global variables are defined for each of the python files
    used within this program. This declaring of passed variables is done in 
    Read_input() the second defination used in this program.
    
    Input variables: tfile     - name of input file

    
    Output variables: filesin         - name of input file
                      max_core_number - sets maximum number of cores
       
    Children: FIND_LOG()
    """
    #The following information is required from the python distribution
    import os
    import sys
    from multiprocessing import cpu_count
    import file_manager as fm
        
    global max_core_number
    global logfile
    
    if any('SPYDER' in name for name in os.environ):
        with open(tfile) as f:
            lines = f.read().splitlines()
            #Declare default names of input files
            filein      = lines[0]
            filelog     = lines[1]
    else:
        #Determines what the program is to do if it is run from command line
        tfile  = sys.argv[1] #input should be python program_name tfile 
        with open(tfile) as f:
            lines = f.read().splitlines()
            #Declare default names of input files
            filein      = lines[0]
            filelog     = lines[1]
               
    # determine the number of cores and set as a global variable 
    max_core_number = os.environ.get('SLURM_NTASKS')
    if max_core_number == None:
        max_core_number = cpu_count()
    else:
        max_core_number = int(os.environ.get('SLURM_NTASKS'))

    # Creates log file, using the default name "log.txt" and output file called
    # "output.txt" if that file name is taken, then it creates a new log name
    global logfile
    logfile = fm.FIND_LOG(filelog)
                  
    return filein,max_core_number
    
def CHECKVERSION():
    """
    Author: Nicholas Pike
    Email: Nicholas.pike@ulg.ac.be
    
    This function checks that your using the proper version of python, numpy, 
    scipy, and any other required packages.  If the version you are using is
    too old a message is printed to the screen and log file and the program 
    aborts.
    
    Input variables:  None.
    
    Output variables: string_numpy  - string with numpy statement
                      string_python - string with python result
                      stirng_scipy  - string with scipy result
       
    Children: None.
    """
    #The following information is required from the python distribution
    import numpy as np
    import sys
    import scipy as sp
    import mendeleev as mv
    import pymatgen as py
    try:
        import abipy as ab
    except ImportError:
        ab = None

    req_python = '2.7.0'
    req_numpy  = '0.1.8'
    req_scipy  = '0.1.0'
    req_mend   = '0.2.1'
    req_pymat  = '0.0.0'
    req_abipy  = '0.2.0'
    cur_python = sys.version_info #gets current version of python
    cur_numpy  = np.__version__
    cur_scipy  = sp.__version__
    cur_mend   = mv.__version__
    # Newer pymatgen releases dropped the top-level __version__ attribute
    # (version metadata moved to importlib.metadata) -- fall back to that
    # rather than crashing on a version string this check never actually
    # needs beyond printing it in the log header.
    try:
        cur_pymat = py.__version__
    except AttributeError:
        import importlib.metadata
        try:
            cur_pymat = importlib.metadata.version('pymatgen')
        except importlib.metadata.PackageNotFoundError:
            cur_pymat = 'unknown'
    cur_abipy  = ab.__version__ if ab is not None else None
    
    #Check if the python program is the correct version
    if str(cur_python.major)+'.'+str(cur_python.minor)+'.'+str(cur_python.micro) >= req_python :
        string_python = 'Python Version:     %i.%i.%i' %(cur_python.major,\
                                                     cur_python.minor,\
                                                     cur_python.micro)
    else:
        print ("This version of Python is too old.  Aborting calculation.")
        string_python = 'This version of Python is too old.  Please use '\
                        'version %s or greater.'%(req_python)
        sys.exit()
        
    #Check if numpy is the correct version
    if cur_numpy >= req_numpy:
        #previous line skips commas
        string_numpy = "Numpy Version:      %s" %cur_numpy 
    else:
        print ("This version of Numpy is too old.  Aborting calculation.")
        string_numpy = 'This version of Numpy is too old.  Please use version'\
                       '%s or greater.' %(req_numpy)
        sys.exit()
    
    #Check if scipy is the correct version
    if cur_scipy >=req_scipy:
        string_scipy = "Scipy Version:      %s" %cur_scipy
    else:
        print ("This version of Scipy is too old.  Aborting calculation.")
        string_scipy = 'This version of Scipy is too old.  Please use version'\
                        '%s or greater.' %(req_scipy)
        sys.exit()
    
    #Check if mendeleev is the correct version
    if cur_mend>=req_mend:
        string_mend = "Mendeleev Version:  %s" %cur_mend
    else:
        print ("This version of Mendeleev is too old (%s).  Aborting"\
                " calculation."%(cur_mend))
        string_mend = 'This version of Mendeleev is too old.  Please use version'\
                        '%s or greater.' %(req_mend)
        sys.exit()
        
    #Check if pymatgen is the correct version
    if cur_pymat>=req_pymat:
        string_pymat = "Pymatgen Version:   %s" %cur_pymat
    else:
        print ("This version of Pymatgen is too old (%s).  Aborting"\
                " calculation."%(cur_pymat))
        string_pymat = 'This version of Pymatgen is too old.  Please use version'\
                        '%s or greater.' %(req_pymat)
        sys.exit()
        
    #Check if abipy is the correct version -- not installed is fine here:
    #abipy is only needed by CBES's netCDF-based energy/phonon readers, which
    #this run mode (fsgridloc, tyeng=7) never calls.
    if cur_abipy is None:
        string_abipy = "Abipy Version:      not installed (not required for this run mode)"
    elif cur_abipy>=req_abipy:
        string_abipy = "Abipy Version:      %s" %cur_abipy
    else:
        print ("This version of Abipy is too old (%s).  Aborting"\
                " calculation."%(cur_abipy))
        string_abipy = 'This version of Apipy is too old.  Please use version'\
                        '%s or greater.' %(req_abipy)
        sys.exit()
        
    try: 
        import cbes_timer
    except:
        print("cbes_timer.py not correctly linked")
    try: 
        import energy_calls
    except:
        print("energy_calls.py not correctly linked")
    try: 
        import file_manager
    except:
        print("file_manager.py not correctly linked")
    try: 
        import grid_config
    except:
        print("grid_config.py not correctly linked")        
    try: 
        import grid_generator
    except:
        print("grid_generator.py not correctly linked")    
    try: 
        import parallel_calls
    except:
        print("parallel_calls.py not correctly linked")
    try: 
        import relaxation_times
    except:
        print("relaxation_times.py not correctly linked")   
    try: 
        import transport_coeffs
    except:
        print("transport_coeffs.py not correctly linked")        
        
    float_info = sys.float_info

    return string_python,string_numpy,string_scipy,string_mend,string_pymat,string_abipy,float_info


def PRINT_VARCHECK(commands,vrs,filenameinput):
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
        
    This definition checks if the correct variables have been input by the user 
    to run the selected program.  If the input variables are correct, the 
    program continues as designed, if the input variables are incorrect, then 
    the program terminates. 
    
    Input variables: commands - list of user input commands
                     vrs      - list of user input variables
                     
    Output variables: None.
       
    Children: print_log()
    """    
    #The following information is required from the python distribution
    import sys
    import math
    import file_manager as fm
        
    #check out each command called by the user and check if the correct input 
    #variables are used.
    
    """
    Determine command[0] messages and error messages
                     Controls calculation type
    """
    tycalc_mode = get_tycalc_mode(commands[0])
    if commands[0] == 0:
        fm.print_log(filenameinput,'warning','Program set to default value of tycalc.\n Please'\
                            'correct this.')
        print ('WARNING: Program exiting due to tycalc = 0')
        sys.exit()
        
    elif tycalc_mode == 'model':
        fm.print_log(filenameinput,'','The user supplied input file contains the flag tycalc.'\
                        '\n This indicates you wish to calculate the transport'\
                        '\n coefficients as a function of temperature from model'\
                        ' calculations\n')
        
    elif tycalc_mode == 'json':
        fm.print_log(filenameinput,'','The user supplied input file contains the flag tycalc.\n '\
                                     'This indicates you wish to calculate the transport'\
                                     '\n coefficients as a function of temperature '\
                                     'from materials project.\n')
    elif tycalc_mode == 'netcdf':
        fm.print_log(filenameinput,'','The user supplied input file contains the flag tycalc.\n '\
                                     'This indicates you wish to calculate the transport'\
                                     '\n coefficients as a function of temperature '\
                                     'from netcdf files.\n')

    elif tycalc_mode == 'fermi_surface':
        fm.print_log(filenameinput,'','The user supplied input file contains the flag tycalc.\n '\
                                     'This indicates you wish to calculate the electrical'\
                                     '\n conductivity (zeroth-order Onsager coefficient only '\
                                     '-- no phonon-drag correction) from a dftcontrol '\
                                     '\nFermi_surface eigenvalue grid (.npz).\n')

    else:
        fm.print_log(filenameinput,'warning','Program set to a value of tycalc = %s which is not accepted '\
                               'by the program.\n Please correct this.' %commands[0])
        print ('WARNING: Program exiting due to tycalc value.')
        sys.exit()
                
    """
    Determine command[1] messages and error messages
                     Controls k-point grid generation and creation
    """
        
    if commands[1] ==0:
        fm.print_log(filenameinput,'warning','Program set to default value of tykpt.\n'\
                               'Please correct this.')
        print ('WARNING: K and q point grid not calculated!')
        sys.exit()
    elif commands[1] == 1 and commands[7] ==1: 
        fm.print_log(filenameinput,'warning','Grid size is default value, please change this.')
        print ('WARNING: Error in kgridsz.')
        sys.exit()
    elif commands[1] ==1:
        fm.print_log(filenameinput,'','The program will generate a k-point and q-point grid'\
                        '\n using the Monkhurst-Pack algorithm.')
    elif commands[1] == 2:
        fm.print_log(filenameinput,'','The program will read the k-point grid from abinit data')
    elif commands[1] >= 3: 
        fm.print_log(filenameinput,'warning','Invalid input parameter for tykpt.')
        print ('WARNING: Error in tykpt.')
        sys.exit()       
        
    """
    Determine command[2] messages and error messages
                     Controls electron energy calculations
    """
    
    if commands[2] ==0:   
        fm.print_log(filenameinput,'warning','Default value for electron energy calculation.'\
                               '\n Please change before running again.')
        print ('WARNING: Error in tyeng.')
        sys.exit()
    elif commands[2] == 1:
        if vrs[4]==1 or vrs[5]==1E-3 or vrs[6]==1 :
            fm.print_log(filenameinput,'warning','k dot p input parameters (enggap ,spover, '\
                     'spingap) not entered./n Please correct this before '\
                      'running again.')
            print ('WARNING: Error in enggap, spover, or spingap.')
            sys.exit()
        else:
            fm.print_log(filenameinput,'','The flag tyeng indicates you want to determine the '\
                        'electron\n energy using k dot p theory.')
    elif commands[2] == 2:
        if vrs[23] == 0.01 or vrs[24] == 0.1 or vrs[25] ==0.1 or vrs[26] ==0.1 \
                          or vrs[27] == 0.01 :
            fm.print_log(filenameinput,'warning','k dot p with strain input parameters are not '\
                               'entered.\n Please correct this before running'\
                               ' again.')
            print ('WARNING: Error in strain, uweA, uweB, uweC, or uweb.')                
            sys.exit()
        else:
            fm.print_log(filenameinput,'','The flag tyeng indicates you want to determine the '\
                        'electron\n energy using the model of Uwe et al.')
    elif commands[2] == 3:
        #abinit data
        fm.print_log(filenameinput,'','The electron energy will be read from abinit data.')
    elif commands[2] == 4:
        if vrs[29]==0.0 or vrs[30]== 100 or vrs[31][0] == 0.0:
            fm.print_log(filenameinput,'warning','k dot p test input parameters are not entered.'\
                               '\n Please correct this before running again.')
            print ('WARNING: Error in E1test, E2test, Ptest')
            sys.exit()
        else:
            fm.print_log(filenameinput,'','The flag tyeng indicates you want to determine the '\
                        'electron\n energy using a test k dot p model')   
    elif commands[2] == 5:
        fm.print_log(filenameinput,'','The flag tyeng indicates you want to determine the '\
                         ' electron\n energy using a tight-binding model for twisted graphene.')
        fm.print_log(filenameinput,'','This is still under development. No error messages given.')
    elif commands[2] == 6:
        fm.print_log(filenameinput,'','The flag tyeng indicates you want to determine the '\
                         'electron\n energy using data from materials project.')
    elif commands[2] == 7:
        fm.print_log(filenameinput,'','The flag tyeng indicates you want to determine the '\
                         'electron\n energy and velocity from a dftcontrol Fermi_surface '\
                         'eigenvalue grid (.npz, see fsgridloc).')
    elif commands[2] >= 8:
        fm.print_log(filenameinput,'warning','Invalid input parameter for tyeng.')
        print ('WARING: Error in tyeng.')
        sys.exit()
        
    """
    Determine command[3] messages and error messages 
                     Controls calculation of electron relaxation time
    """    
    #check if commands are given for electron relaxation calculation
    fm.print_log(filenameinput,'','The flag tyerlax indicates that you wish to ...')
    c = 1
    for i in range(len(commands[3])):
        choice = commands[3][i]
        if choice == 0:
            print('Electron relaxation time not calculated!')
            print('WARNING: program aborting in print_varcheck().  See log file.')        
            sys.exit()
        elif choice == 1:
            fm.print_log(filenameinput,'','[s] ...use data from an abinit calculation.'%c)
            c+=1
            #abinit data
        elif choice == 2:
                #deformation potential
                if vrs[4] == 1 or vrs[10] == 5 or vrs[11] == 8E10 \
                               or vrs[17] == 0.0:            
                    fm.print_log(filenameinput,'warning','Input variables enggap, defeng,'\
                                           'longcon, or valpha not set.')
                    print("WARNING: program aborting in print_varcheck().  '\
                                  'See log file.")            
                    sys.exit()
                else: 
                    fm.print_log(filenameinput,'','[%s] ...calculate the '\
                                           'relaxation due to deformation-'\
                                           'potential scattering by acoustic '\
                                           'phonons.'%c)
                    c+=1
        elif choice == 3:
            #piezoelectrical
            if vrs[2] == 10 or vrs[4] == 1 or vrs[13] == 0.5 \
                            or vrs[17] == 100.0:
                fm.print_log(filenameinput,'warning','Input variables eps, enggap, '\
                                       'piezocon, or valpha not set.')
                print("WARNING: program aborting in print_varcheck().  '\
                           'See log file.")            
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the '\
                                       'relaxation due to piezoeletric '\
                                       'scattering by phonons.'%c)
                c+=1
                
        elif choice == 4:
            #Impurity Scattering
            if vrs[4] == 1 or vrs[2] == 10 or vrs[17] == 100.0 \
                           or vrs[22] == 0.0 or vrs[22] == 0.0:
                fm.print_log(filenameinput,'warning','Input variables eps, enggap, '\
                                       'impden,valpha, or impcon not set.')
                print('WARNING: program aborting in print_varcheck(). '\
                        'See log file.')            
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the '\
                                       'relaxation due to heavy-hole/'\
                                       'impurity scattering.'%c)
                c+=1
                
        elif choice == 5: 
            #electron-phonon coupling
            if vrs[1] == 20 or vrs[2] == 10:
                fm.print_log(filenameinput,'warning','Input variables eps or epsnot not '\
                                       'set.')
                print('WARNING: program aborting in print_varcheck().  '\
                        'See log file.')            
                sys.exit()            
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the '\
                                       'relaxation due to electron-phonon '\
                                       'interactions.'%c)
                c+=1
                
        elif choice == 6:
            # polar acoustic scattering
            if vrs[1] ==20 or vrs[2] == 10 or vrs[32] == 0 or vrs[4]==1 \
                           or vrs[17] == 100:
                fm.print_log(filenameinput,'warning','Input variables eps, epsnot, '\
                                       'masseff, enggap, or valpha not set.')
                print('WARNING: program aborting in print_varcheck().  '\
                          'See log file.')            
                sys.exit()  
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the '\
                                       'relaxation due to electron-'\
                                       'polarized acoustic mode scattering.'%c) 
        elif choice == 7:
            if not math.isfinite(vrs[57]) or vrs[57] <= 0:
                fm.print_log(filenameinput,'warning','Input variable tauconst must '\
                                       'be explicitly set to a finite positive value in seconds.')
                print("WARNING: program aborting in print_varcheck().  See log file.")
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the relaxation using '\
                                       'a constant, user-supplied relaxation time '\
                                       '(tauconst).'%c)
                c+=1
        elif choice == 8:
            # Neutral Impurity scattering
            if vrs[1] ==20 or vrs[2] == 10 or vrs[32] == 0 or vrs[38]==1:
                fm.print_log(filenameinput,'warning','Input variables eps, epsnot, '\
                                       'masseff, or neutden not set.')
                print("WARNING: program aborting in print_varcheck().  '\
                            'See log file.")
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the '\
                                       'relaxation due to electron- neutral '\
                                       'impurity scattering.'%c)
                c+=1

        elif choice == 9:
            # Isotropic Bloch-Gruneisen (phonon-limited) scattering, for
            # metals -- requires debye (vrs[42]), masseff (vrs[32]),
            # elecden (vrs[21]), and bgcoupling (vrs[60]) all set away from
            # their defaults.
            if vrs[42] == 0 or vrs[32] == 0 or vrs[21] == 0.0 or vrs[60] == 0.0:
                fm.print_log(filenameinput,'warning','Input variables debye, masseff, '\
                                       'elecden, or bgcoupling not set.')
                print("WARNING: program aborting in print_varcheck().  '\
                            'See log file.")
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the '\
                                       'relaxation due to isotropic '\
                                       'Bloch-Gruneisen phonon-limited '\
                                       'scattering.'%c)
                c+=1

        else:
            fm.print_log(filenameinput,'warning','Invalid input parameter for tyerlax.')
            print('WARNING: program aborting in print_varcheck().  '\
                   'See log file.')
            sys.exit()          
        
    """
    Determine command[4] and command[17] messages and error messages
                     Controls calculation of temperature spacing
    """
        
    if  commands[4] == 10 and commands[5] == 0 and commands[6] == 1:
        fm.print_log(filenameinput,'warning','Temperature range not set. Exiting calculation.')
        print("WARNING: Program aborting in print_varcheck().  See log file.")
        sys.exit()
    elif commands[17] == 0:
        fm.print_log(filenameinput,'warning','Temperature calculation method set to zero.')
        print('WARNING: Program aborting since tempscale = 0.')
        sys.exit()
    elif commands[17] == 1:
        fm.print_log(filenameinput,'','Temperature calculated on a linear scale.')
    elif commands[17] == 2: 
        fm.print_log(filenameinput,'','Temperature calculated on a log scale.')
    elif commands[17] >=3:
        fm.print_log(filenameinput,'','An invalid option for tempscale was set.')
        print('WARNING: Program aboirted since tempscale > 2')
        sys.exit()
    
    """
    Determine command[14] messages and error messages
                     Controls calculation of phonon relaxation time
    """
    fm.print_log(filenameinput,'','')
    fm.print_log(filenameinput,'','The flag typrlax indicates that you wish to ...')
    c = 1
    for i in range(len(commands[14])):
        choice = commands[14][i]
        if choice == 0:
            fm.print_log(filenameinput,'warning','Default value used for typrlax.\n '\
                                   'Please correct this.')
        elif choice ==1:
            fm.print_log(filenameinput,'','[%s] ...calculate the relaxation times from '\
                                   'Abinit Data.'%c)
            c+=1
        elif choice == 2:
            if vrs[33] ==0 or vrs[34]== 0 or vrs[35] == 0:
                fm.print_log(filenameinput,'warning','Input variables impmass, ionmass,'\
                                       'or impcon not set.\n Please '\
                                       'correct this.')
                print('WARNNG: program aborting in print_varcheck() during'\
                          'phonon relaxation check. See log file.')
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the relaxation '\
                                       'due to impurities.'%c)
                c+=1
                
        elif choice == 3:
            if vrs[28] == 0 or vrs[42] == 0 or vrs[44] == 0:
                fm.print_log(filenameinput,'warning','Input variables avgmass, debye, or '\
                                 'grun not set.\n. Please correct this.')
                print('WARNNG: program aborting in print_varcheck(). See'\
                      'log file.')                
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the relaxation time '\
                                   'due to Umklapp scattering for cubic systems.'%c)
                c+=1
        elif choice == 4:
            if vrs[18] == 0 or vrs[19] == 0 or vrs[20] == 0:
                fm.print_log(filenameinput,'warning','Input variables lenx, leny, or '\
                                       'lenz not set.\n Please correct '\
                                       'this.')
                print('WARNNG: program aborting in print_varcheck(). See'\
                      'log file.')
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the relaxation '\
                                   'due to boundary scattering.'%c)
                c+=1
        elif choice == 5:
            fm.print_log(filenameinput,'','[%s] ...calculate the relaxation '\
                                       'with a constant relaxation rate.'%c)
            c+=1
        elif choice == 6:
            check = 0
            for i in range(len(commands[14])):
                choice = commands[14][i]
                if choice == 3 or choice == 7:        
                    check = 1
            if check == 1:
                fm.print_log(filenameinput,'','[%s] ...calculate the phonon relaxation '\
                                   'due to Normal scattering.'%c)
                c+=1               
            else:
                fm.print_log(filenameinput,'warning','Normal phonon scattering requires '\
                                             'Unklamm scattering.\n Please set Umklapp as well.')
                print('WARNNG: program aborting in print_varcheck(). See'\
                      'log file.')                
                sys.exit()
                
        elif choice == 7:
            if vrs[14] == 1000 or vrs[15] ==1500  or vrs[42] == 0 or vrs[44] == 0:
                fm.print_log(filenameinput,'warning','Input variables Debye, avgmas, massone, or '\
                                       'masstwo not set.\n Please correct '\
                                       'this.')
                print('WARNNG: program aborting in print_varcheck(). See'\
                      'log file.')
                sys.exit()
            else:  
                fm.print_log(filenameinput,'','[%s] ...calculate the phonon relaxation '\
                                     'due to Umklapp scattering.'%c)
                c+=1
        elif choice == 8:
            if vrs[10] == 10 or vrs[7] == 1 or vrs[32] == 0:
                fm.print_log(filenameinput,'warning','Input variables defeng, masseff, or '\
                             'density not set.\n Please correct this.')
                print('WARNING: program aborting in print_varcheck(). See log file.')
                sys.exit()
            else:
                fm.print_log(filenameinput,'','[%s] ...calculate the phonon relaxation '\
                                     'due to phonon-electron scattering.'%c)
                c+=1
 
        else:
            fm.print_log(filenameinput,'warning','The user supplied input variable, '\
                                   'typrlax, is set to\n an unexceptable '\
                                   'value. Please correct this.')
    """
    Determine command[15] messages and error messages
                     Controls calculation of phonon energy
    """
    if commands[15] == 0 and commands[0] not in (4, 5):
        fm.print_log(filenameinput,'warning','Phonon energy calculation set to zero.')
        print('WARNING: Program aborting since phonon energy not calculated.')
        sys.exit()
    elif commands[15] == 1:
        if vrs[14] == 0 or vrs[15] == 0 or vrs[36] == 0:
            fm.print_log(filenameinput,'warning','Input variables massone, masstwo, or '\
                             'keff not set.\n Please correct this.')
            print('WARNING: program aborting in print_varcheck(). See log file.')
            sys.exit()
        else:    
            fm.print_log(filenameinput,'','Phonon energy calculated using a two band model.')
    elif commands[15] == 2:
        fm.print_log(filenameinput,'','Phonon energies read in from a netcdf file.')
    elif commands[15] == 3:
        fm.print_log(filenameinput,'','Phonon energies and velocities set to constants.')
    elif commands[15] == 4:
        fm.print_log(filenameinput,'','Phonon energies from Materials Project.')
        
    """
    Determine command[18] messages and error messages
                     Controls band gap temperature dependence
    """
    if tycalc_mode not in ('fermi_surface', 'netcdf') and commands[18] == 0:
        fm.print_log(filenameinput,'warning','Energy gap temperature dependence set to zero.')
        print('WARNING: Program abort since Energy gap temperature dependence set to zero.')
        sys.exit()
    elif tycalc_mode not in ('fermi_surface', 'netcdf') and commands[18] == 1:
        if vrs[4] == 1 or vrs[17] == 100 or vrs[45] == 0:
            fm.print_log(filenameinput,'warning','Input variables enggap, valpha, or '\
                             'vbeta not set.\n Please correct this.')
            print('WARNING: program aborting in print_varcheck(). See log file.')
            sys.exit()
        else:
            fm.print_log(filenameinput,'','Energy gap temperature dependence set to the '\
                                     'vashi equation.')
    elif tycalc_mode not in ('fermi_surface', 'netcdf') and commands[18] == 2:
        if vrs[46] == 0 or vrs[47] == 0 or vrs[4] == 1:
            fm.print_log(filenameinput,'warning','Input variables sdonnel, avgdonnel, or '\
                             'enggap not set.\n Please correct this.')
            print('WARNING: program aborting in print_varcheck(). See log file.')
            sys.exit()
        else:
            fm.print_log(filenameinput,'','Energy gap temperature dependence set to the '\
                                     'ODonnell and Chen equation.')
    elif tycalc_mode not in ('fermi_surface', 'netcdf') and commands[18] == 3:
        if vrs[4] == 1 or vrs[48] == 0 or vrs[49] == 0 or vrs[50] == 0:
            fm.print_log(filenameinput,'warning','Input variables enggap, alpha, egapp, or '\
                             'compress not set.\n Please correct this.')
            print('WARNING: program aborting in print_varcheck(). See log file.')
            sys.exit()
        else:
            fm.print_log(filenameinput,'','Energy gap temperature dependence set to the '\
                                     'Lautenschlager equation.')
    """
    Determine command[21] which controls the coupling between the electrons and phonons
    """
    if tycalc_mode == 'fermi_surface' and commands[21] != 0:
        fm.print_log(filenameinput,'warning','tycalc=5 supports tycpl 0 only '\
                     'because this input mode has no phonon data.')
        sys.exit()

    if commands[21] == 0: 
        fm.print_log(filenameinput,'','The user supplied input file contains the flag tycpl.'\
                        '\n This indicates you wish to calculate the transport'\
                        '\n coefficients as a function of temperature with '\
                        'no correction\n to the Onsager coefficients.\n')
    elif commands[21] == 1: 
        fm.print_log(filenameinput,'','The user supplied input file contains the flag tycpl.'\
                        '\n This indicates you wish to calculate the transport'\
                        '\n coefficients as a function of temperature with '\
                        'first corrections\n to the Onsager coefficients.\n')
        
        #This calculation requires electron -phonon coupling! Check that it is 
        #turned off 
        check = False
        for i in range(len(commands[3])):
            if commands[3][i] == 5:
                check = True
        if check == False:
            fm.print_log(filenameinput,'','For calculations with electron-phonon'\
                         ' interaction you must include the electron-phonon flag'\
                         ' tyerlax 5. Please correct this.')
            sys.exit()

    if tycalc_mode == 'fermi_surface':
        if commands[3] != [7]:
            fm.print_log(filenameinput,'warning','tycalc=5 requires tyerlax 7 '\
                         '(constant relaxation time).')
            sys.exit()
            
    #ends warnings and messages
    fm.print_log(filenameinput,'','')
    fm.print_log(filenameinput,'','Input parameters are correct for the selected '\
                           'calculation.')
    fm.print_log(filenameinput,'','')
    fm.print_log(filenameinput,'','Printing input variables for reference in log file.\n')
    fm.print_log(filenameinput,'',52*'='+'\n')
    fm.ECHO_VAR(vrs,commands,filenameinput,0.0,0.0)
    fm.print_log(filenameinput,'','='*52+'\n')
    
    return None
    
def READ_INPUT(filein):
    """
    Author: Nicholas Pike 
    Email: Nicholas.pike@ulg.ac.be
        
    Reads the input file for the program which tells the program which options 
    the user wishes to run.  This is the second defination read by the program
    and it sets the global variables of CHECKRUNTYPE to an array that is passed
    to each python file.
    
    Input variables: filein - name of input file (a text file)
                        
    Children: print_log()
              check_file()
    """
    #The following information is required from the python distribution
    import file_manager as fm
    import numpy as np
    import sys
    import scipy.constants as sc
    import mendeleev as mv
    
    ev_to_joules  = sc.eV
    a_to_meters   = sc.angstrom
    gcm3_to_kgm3  = 1.0/sc.gram
    cm3_to_m3     = 1.0/sc.centi**3.0
    amu_to_kg     = sc.physical_constants['atomic mass constant'][0]

    #conversions
    fill        = 0 #white space or commented lines
    
    varsl       = [0,      #0-Default value of nearest neightbor hopping energy
                   20,     #1-Default value of Epsilon at infinity
                   10,     #2-Default value of Epsilon at zero frequency
                   5,      #3-Default value of lattice constant
                   1,      #4-Default value of Energy gap
                   1E-3,   #5-Default value of S-P overlap energy
                   1,      #6-Default value of Spin Gap
                   1,      #7-Default value of material density
                   3E4,    #8-Default value of sound velocity
                   0,      #9-Default value of rotation angle of twisted sheets
                   5,      #10-Default value of Deformation Energy
                   8E10,   #11-Default value of Long. elastic constant
                   8E10,   #12-Default value of Trans. elastic constant
                   0.5,    #13-Default value of Piezoelectric coefficient
                   1000,   #14-Default value of mass 1
                   1500,   #15-Default value of mass 2
                   1.0,    #16-Default max k-point 
                   100.0,  #17-Default vashni alpha coefficient
                   0.0,    #18-Default length in x direction
                   0.0,    #19-Default length in y direction
                   0.0,    #20-Default length in z direction
                   0.0,    #21-Default electron density                                  
                   0.0,    #22-Default impurity density 
                   0.0,    #23-Default strain value
                   0.1,    #24-Default A parameter from uwe
                   0.1,    #25-Default B parameter from uwe
                   0.1,    #26-Default C parameter from uwe
                   0.01,   #27-Default b parameter from uwe
                   0.0,    #28-Default average mass phonons
                   0.0,    #29-Default E1 for testing
                   0.0,    #30-Default E2 for testing
                   [0.0,0.0,0.0],    #31-Default P for testing
                   0.0,    #32-Default effective mass
                   0.0,    #33-Impurity Mass
                   0.0,    #34-Ion mass
                   0.0,    #35-Impurity concentration
                   0.0,    #36-Effective Spring constant
                   0.0,    #37-Neutral impurity density
                   0.0,    #38-Neutral Impurity Mass
                   1E-6,   #39-rhotol tolerance
                   100,    #40-number of iterations for chem pot
                   0,      #41-number of valence electrons
                   0,      #42-Debye temperature
                   0.0,    #43-Default perpendicular hopping parameter
                   0.0,    #44-grunheisen parameter
                   0.0,    #45-value of varshi beta coefficient
                   0.0,    #46-value of o'donnel S
                   0.0,    #47-value of o,donnel average(hbar omega)
                   0.0,    #48-value of alpha
                   0.0,    #49-value of Egapp
                   0.0,    #50-value of compressability
                   0.0,    #51-value of the unit cell volume
                   0.0,    #52-value of fixed chemical potential
                   1.0,    #53-Default value of natom
                   0.0,    #54-Default value of the number of electrons
                   5.0,    #55-Default value of lpfrac
                   3.0,    #56-Default value of engwind
                   0.0,    #57-Default value of tauconst (constant relaxation
                           #   time, seconds; tyerlax choice 7)
                   0.0,    #58-Precomputed unit cell volume (m^3), used only
                           #   by primlat='general' (see get_lattice()) --
                           #   set by READ_FERMI_SURFACE_GRID from the real
                           #   lattice matrix, bypassing the alat/primlat
                           #   fixed-shape scheme entirely.
                   2.0,    #59-Spin degeneracy factor used by OnsagerT's
                           #   Onsager-coefficient sum (transport_coeffs.py).
                           #   Default 2.0 assumes non-spin-polarized bands
                           #   (each band doubly occupied by both spins, the
                           #   original/only behavior before this flag
                           #   existed). READ_FERMI_SURFACE_GRID sets this
                           #   to 1.0 when it concatenates genuinely
                           #   spin-resolved (up AND down) bands, since each
                           #   is then already a distinct, non-degenerate
                           #   occupation and must not also be doubled.
                   0.0,    #60-Bloch-Gruneisen resistivity-scale coupling
                           #   constant A (Ohm*m), used by tyerlax choice 9
                           #   (relaxblochgruneisen). NOT derivable from DFT
                           #   here -- a real value needs electron-phonon
                           #   matrix elements this codebase doesn't compute
                           #   -- so it is supplied directly, the same role
                           #   defeng plays for choice 2. In the T >> debye
                           #   limit, rho(T) -> A*T/(4*debye), so A equals
                           #   4*debye times the material's high-T linear
                           #   resistivity slope (a fittable/literature
                           #   quantity).
                   ]#closes varsl
                   
    commands    = [0,   #0-Default value of tycalc
                   0,   #1-Default value of tykpt
                   0,   #2-Default value of tyeng
                   0,   #3-Default value of tyerlax
                   10,  #4-Default value of tstep
                   0,   #5-Default value of tmin
                   1,   #6-Default value of tmax
                   0,   #7-Default value of sx in grid size
                   0,   #8-Default value of sy in grid size
                   0,   #9-Default value of sz in grid size
                   '',  #10-Default value of symmetry
                   'no',#11-Default debug print command
                   0,   #12-Default value of readelvec
                   0,   #13-Default value of readphvec          
                   0,   #14-Default value of typrlax
                   0,   #15-Default value of tyengph
                   0,   #16-Default Symmetry number
                   1,   #17-Default value of temperature scale
                   1,   #18-Default value of Egap type 
                   0.0, #19-Default value of max_core_number
                   0.0, #20-Default value of chempottype
                   0.0  #21-Default value of tycpl
                   ]#closes commands

    filenameinput = ['none',    # 0 
                     'none',    # 1 
                     'none',    # 2 file name of electronic ground state netcdf
                     'none',    # 3 file name of electron relaxation times
                     'none',    # 4 file name of phonon relaxation times
                     'none',    # 5 file name of the Fermi_surface eigenvalue
                                #   grid (.npz) for tyeng=7/tycalc=5 mode
                     'none',    # 6
                     'none',    # 7 file name of phonon netcdf file 
                     'log',     # 8 default file name of log file
                     'out',     # 9 default file name of output file
                     'json',    # 10 Mpname
                     '',        # 11 
                     '',        # 12 
                     '',        # 13 API key for materials projec
                     ]#closes filenameinput  
                     
    #Set global variables generated in CHECKRUNTYPE to passed arrays
    filenameinput[8] = logfile
    commands[19]     = max_core_number        
        
    #Now we will check that the file exists in the root directory.
    check = fm.check_file(filein)  #Returns a boolean value
    if check == False: 
        fm.print_log(filenameinput,'warning','The input file was not found in the root '\
                                'directory.')
    else:
        fm.print_log(filenameinput,'',"Input file located.  Reading input file.")

        with open(filein) as input_file:
            input_lines = input_file.readlines()
        for line in input_lines:
            li=line.strip('\n')        #Removes any newline command
            if not li.startswith("#"): #Checks if the line does not start with a # 
                                       #character
                l = li.split(' ')
                if l[0] == 'tycalc':            #command controlling what 
                                                #calculation is done
                    commands[0] = int(l[1])
                elif l[0] == 'tykpt':           #command controlling generation of 
                                                #k-point grid
                    commands[1] = int(l[1])
                elif l[0] == 'tyeng':           #command controlling what electron
                                                #energy to use
                    commands[2] = int(l[1])
                elif l[0] == 'tyerlax':         #command controlling the type of 
                                                #electron relaxation
                    if int(l[1]) == 1:
                        commands[3] = [int(l[2])]
                    elif int(l[1]) == 2:
                        commands[3] = [int(l[2]),int(l[3])]
                    elif int(l[1]) == 3:
                        commands[3] = [int(l[2]),int(l[3]),int(l[4])]
                    elif int(l[1]) == 4:
                        commands[3] = [int(l[2]),int(l[3]),int(l[4]),int(l[5])]
                    elif int(l[1]) == 5:
                        commands[3] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                       int(l[6])]
                    elif int(l[1]) == 6:
                        commands[3] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                       int(l[6]),int(l[7])]
                    elif int(l[1]) == 7:
                        commands[3] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                       int(l[6]),int(l[7]),int(l[8])]
                    elif int(l[1]) == 8:
                        commands[3] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                       int(l[6]),int(l[7]),int(l[8]),int(l[9])]                    
                    else:
                        fm.print_log(filenameinput,'warning','WARNING: To many input commands '\
                                           'for tyerlax. Contact developer if '\
                                           'you need more options.')
                        sys.exit()
                    
                elif l[0] == 'tstep':           #command controlling temperature step
                    commands[4] = int(l[1])
                elif l[0] == 'tmin':            #command controlling minumum temperature
                    commands[5] = int(l[1])
                elif l[0] == 'tmax':            #command controlling maximum temperature 
                    commands[6] = int(l[1])
                elif l[0] == 'kgrdsz':          #command controlling grid size
                    if l[2] == '' or l[3] =='':
                        fm.print_log(filenameinput,'warning','The flag kgrdz requires three inputs.'\
                                            'Please correct this.')
                        sys.exit()                        
                    else:
                        commands[7] = int(l[1])
                        commands[8] = int(l[2])
                        commands[9] = int(l[3])
                elif l[0] == 'primlat':         #command defining primative lattice'
                    print(l[1])
                    if l[1] == 'cubic':
                        commands[10] = l[1]
                    elif l[1] == 'fcc':
                        commands[10] = l[1]
                    elif l[1] == 'bcc':
                        commands[10] = l[1]
                    elif l[1] == 'diamond':
                        commands[10] = l[1]
                    elif l[1] in ('hexagonal', 'hex'):
                        commands[10] = l[1]
                    elif l[1] == 'general':        #arbitrary Bravais lattice,
                                                    #see grid_generator.get_lattice()
                        commands[10] = l[1]
                    else:
                        fm.print_log(filenameinput,'warning','The flag primlat is set to an incorrect value.')
                        sys.exit()


                elif l[0] == 'debug':           #command controlling debug mode
                    commands[11] = l[1]
                elif l[0] == 'readelvec':       #command controlling read in of 
                                                #electron velocity
                    commands[12] = float(l[1])
                elif l[0] == 'readphvec':       #command controlling read in of 
                                                #phonon velocity
                    commands[13] = float(l[1])
                elif l[0] == 'typrlax':         #command controlling the type of 
                                                #phonon relaxation
                    if int(l[1]) == 1:
                        commands[14] = [int(l[2])]
                    elif int(l[1]) == 2:
                        commands[14] = [int(l[2]),int(l[3])]
                    elif int(l[1]) == 3:
                        commands[14] = [int(l[2]),int(l[3]),int(l[4])]
                    elif int(l[1]) == 4:
                        commands[14] = [int(l[2]),int(l[3]),int(l[4]),int(l[5])]
                    elif int(l[1]) == 5:
                        commands[14] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                        int(l[6])]
                    elif int(l[1]) == 6:
                        commands[14] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                        int(l[6]),int(l[7])]
                    elif int(l[1]) == 7:
                        commands[14] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                        int(l[6]),int(l[7]),int(l[8])]
                    elif int(l[1]) == 8:
                        commands[14] = [int(l[2]),int(l[3]),int(l[4]),int(l[5]),
                                        int(l[6]),int(l[7]),int(l[8]),int(l[9])]                       
                    else:
                        fm.print_log(filenameinput,'warning','WARNING: To many input commands'\
                                               'for typrlax. Contact developer if '\
                                               'you need more options.')
                        sys.exit()
                elif l[0] == 'tyengph':         #command controlling the type of 
                                                #phonon energy
                    commands[15] = float(l[1])
                elif l[0] == 'plotband':         #command controlling output plots
                    commands[16] = float(l[1])
                elif l[0] == 'tempscale':       #command controlling temperature
                                                #scaling
                    commands[17] = float(l[1])
                elif l[0] == 'egaptype':         #command controlling energy gap type
                    commands[18] = float(l[1])  
                elif l[0] == 'chempottype':     #command controlling chemical potential
                                                #calculation
                    commands[20] = float(l[1])
                elif l[0] == 'tycpl':  # command controlling if coupling is activated
                    commands[21] = float(l[1])
                
                elif l[0] == 't_tb':            #tight binding nearest neighbor 
                                                #hopping energy
                    varsl[0] = float(l[1])*ev_to_joules
                elif l[0] == 'epsinf':          #epsilon_infinity
                    varsl[1] = float(l[1])
                elif l[0] == 'eps':             #eps at zero frequency
                    varsl[2] = float(l[1])
                elif l[0] == 'alat':            #lattice constant
                    if l[2] == '' or l[3] == '':
                        fm.print_log(filenameinput,'warning','The flag alat requires three inputs.'\
                                            'Please correct this.')
                        sys.exit() 
                    else:
                        varsl[3] = [float(l[1])*a_to_meters,
                                    float(l[2])*a_to_meters,
                                    float(l[3])*a_to_meters]                 
                elif l[0] == 'enggap':          #energy gap at k =0 in ev
                    varsl[4] = float(l[1])*ev_to_joules
                elif l[0] == 'spover':          #S-p overlap integral
                    varsl[5] = float(l[1])*ev_to_joules
                elif l[0] == 'spingap':         #spin gap
                    varsl[6] = float(l[1])*ev_to_joules
                elif l[0] == 'density':         #density of material in g/cm^3
                    varsl[7] = float(l[1])*gcm3_to_kgm3
                elif l[0] == 'velsound':        #average sound velocity
                    varsl[8] = float(l[1])
                elif l[0] == 'theta':           #rotation angle of bilayer sheets
                    varsl[9] = float(l[1])
                elif l[0] == 'defeng':          #deformation energy
                    varsl[10] = float(l[1])*ev_to_joules
                elif l[0] == 'longcon':         #longitudional elastic constant
                    varsl[11] = float(l[1])
                elif l[0] == 'trancon':         #transverse elastic constant
                    varsl[12] = float(l[1])
                elif l[0] == 'piezocon':        #piezoelectric constant
                    varsl[13] = float(l[1])
                elif l[0] == 'massone':         #mass 1
                    varsl[14] = float(l[1])
                elif l[0] == 'masstwo':         #mass 2
                    varsl[15] = float(l[1])
                elif l[0] == 'kgrdbnd':         #Maximum k-point 
                    varsl[16] = float(l[1])
                elif l[0] == 'valpha':          #varshi alpha parameter
                    varsl[17] = float(l[1])*ev_to_joules
                elif l[0] == 'lenx':            #Length of sample in x direction
                    varsl[18] = float(l[1])
                elif l[0] == 'leny':            #Length of sample in y direction
                    varsl[19] = float(l[1])
                elif l[0] == 'lenz':            #Length of sample in z direction
                    varsl[20] = float(l[1])    
                elif l[0] == 'elecden':         #free electron density
                    varsl[21] = float(l[1])*cm3_to_m3
                elif l[0] == 'impden':          #impurity density
                    varsl[22] = float(l[1])*cm3_to_m3
                elif l[0] == 'uwe_strain':      #uwe strain parameter
                    varsl[23] = float(l[1])
                elif l[0] == 'uwe_A':           #uwe A parameter
                    varsl[24] = float(l[1])*ev_to_joules
                elif l[0] == 'uwe_B':           #uwe B parameter
                    varsl[25] = float(l[1])*ev_to_joules
                elif l[0] == 'uwe_C':           #uwe C parameter
                    varsl[26] = float(l[1])*ev_to_joules     
                elif l[0] == 'uwe_b':           #uwe b parameter
                    varsl[27] = float(l[1])*ev_to_joules   
                elif l[0] == 'avgmass':         #average mass for phonon model
                    varsl[28] =float(l[1])
                elif l[0] == 'E1test':          #E1 for testing
                    varsl[29] = float(l[1])*ev_to_joules
                elif l[0] == 'E2test':          #E2 for testing
                    varsl[30] = float(l[1])*ev_to_joules
                elif l[0] == 'Ptest':           #P for testing
                    if l[2] == '' or l[3] == '':
                        fm.print_log(filenameinput,'warning','The flag Ptest requires three inputs.'\
                                            'Please correct this.')
                        sys.exit() 
                    else:
                        varsl[31] = [float(l[1])*ev_to_joules,
                                     float(l[2])*ev_to_joules,
                                     float(l[3])*ev_to_joules]

                elif l[0] == 'masseff':         #effective mass of electrons
                    varsl[32] = float(l[1])
                elif l[0] == 'impmass' and l[1].isdigit():   #impurity mass
                    varsl[33] = float(l[1])
                elif l[0] == 'impmass':
                    try:
                        float(l[1])
                    except ValueError:
                        #l[1] is not a float so look up element information
                        fm.print_log(filenameinput,'','Using element name to determine'\
                                     ' the isotope masses. \n All masses will be used.')
                        newlist = mv.element(l[1]).isotopes
                        isomass = np.zeros(shape = (len(newlist),2))
                        for i in range(len(newlist)):
                            isomass[i][0] = newlist[i].mass*amu_to_kg
                            isomass[i][1] = newlist[i].abundance
                        varsl[33] = isomass
                    else:
                        #l[1] is a float, so use that one
                        varsl[33] =float(l[1])                   
                
                elif l[0] == 'ionmass':         #mass of ion
                    varsl[34] = float(l[1])
                elif l[0] == 'impcon':          #concentration of impurities
                    varsl[35] = float(l[1])
                elif l[0] == 'keff':            #effective spring constant
                    varsl[36] =float(l[1])
                elif l[0] == 'neutden':        #neutral impurity density
                    varsl[37]= float(l[1])*gcm3_to_kgm3
                elif l[0] == 'massneu':         #neutral impurity mass
                    varsl[38] = float(l[1])
                elif l[0] == 'rhotol':          #tolerance on density
                    varsl[39] = float(l[1])
                elif l[0] == 'iterrho':         #number of iterations for chem pot
                    varsl[40] = float(l[1]) 
                elif l[0] == 'nval':            #number of electrons in valence band   
                    varsl[41] = float(l[1])
                elif l[0] == 'debye':           #debye temperature  
                    varsl[42] = float(l[1])
                elif l[0] == 'tperp':           #perpendicular hopping parameter
                    varsl[43] = float(l[1])*ev_to_joules
                elif l[0] == 'grun':            #grunheisen parameter   
                    varsl[44] = float(l[1]) 
                elif l[0] == 'vbeta':           #varshi beta parameter   
                    varsl[45] = float(l[1]) 
                elif l[0] == 'sdonnel':         #o'donnel S parameter   
                    varsl[46] = float(l[1])                 
                elif l[0] == 'avgdonnel':       #o'donnel average parameter   
                    varsl[47] = float(l[1]) 
                elif l[0] == 'alpha':           #thermal compressability   
                    varsl[48] = float(l[1]) 
                elif l[0] == 'egapp':           #egap as a function of pressure 
                                                #parameter   
                    varsl[49] = float(l[1]) 
                elif l[0] == 'compress':        #compressability parameter   
                    varsl[50] = float(l[1]) 
                elif l[0] == 'fixedchem':       #fixed value of the chemical potential
                    varsl[52] = float(l[1])*ev_to_joules
                elif l[0] == 'natom':           #number of atoms in the unit cell
                    varsl[53] = float(l[1])
                elif l[0] == 'nelec':           #number of electrons per unit cell
                    varsl[54] = float(l[1])
                elif l[0] == 'lpfrac':          #lpratio used during interpolation
                    varsl[55] = float(l[1])
                elif l[0] == 'engwind':         #engwind used to limit the number of bands
                    varsl[56] = float(l[1])
                elif l[0] == 'tauconst':        #constant relaxation time (seconds),
                                                #used by tyerlax choice 7
                    varsl[57] = float(l[1])
                elif l[0] == 'bgcoupling':       #Bloch-Gruneisen resistivity-scale
                                                #coupling constant A (Ohm*m),
                                                #used by tyerlax choice 9
                    varsl[60] = float(l[1])
                elif l[0] == '':                #passes over spaces
                    fill = 0


                elif l[0] == 'gsnetcdf':        #gives filename of ground state netcdf file
                    filenameinput[2] = l[1]
                elif l[0] == 'teleloc':         #gives filename of electron relaxation times
                    filenameinput[3] = l[1]
                elif l[0] == 'tpholoc':         #gives filename of phonon elaxation times
                    filenameinput[4] = l[1]
                elif l[0] == 'fsgridloc':       #gives filename of the Fermi_surface
                                                #eigenvalue grid (.npz), used by
                                                #tyeng=7/tycalc=5
                    filenameinput[5] = l[1]
                elif l[0]== 'dfptnetcdf':       #gives filename of dfpt netcdf file
                    filenameinput[7] = l[1]
                elif l[0] == 'MPname':          #gives name of mp number
                    filenameinput[10] = str(l[1])
                elif l[0] == 'MPkey' :          #API key for materials project
                    filenameinput[13] = str(l[1])                               
                    
        fm.print_log(filenameinput,'',"Finished reading input file.")
        
    return varsl,commands,filenameinput,fill

def READ_JSON(filein,vrs,commands,filenames):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    To read in a json file and modify the input variables to make an 
    easlier input file for a large amount of calculations.  This routine also 
    checks if the user is using the json file for an electron or phonon calculation
    
    Args:   filesin         - name of log and output files
            vrs             - array of input variables
            commands        - array of commands
            filesnames      - names in input files
            
    OUTPUT: arrays of energies, velocities, and band indexes
    
    Warnings: Remainder of calculations are not spin-polarized.
    TODO: -- Make check to determine if the cbm and vbm k-points are unique
            if they are not unique, we should use the average energy
          -- Add code for phonon readin. This is currently not implemented in pymatgen
    
    """
    import file_manager as fm
    import energy_calls as ec
    import cbes_timer as ct
    import sys
    import os
    import numpy as np
    import time
    import mendeleev as mv
    from pymatgen import MPRester
    from pymatgen.electronic_structure.plotter import BSPlotter
    import scipy.constants as sc
                
    ev_to_joules  = sc.eV
    a_to_meters   = sc.angstrom
    gcm3_to_kgm3  = 1.0/sc.gram
    amu_to_kg     = sc.physical_constants['atomic mass constant'][0]
    hbar_evs      = sc.physical_constants['Planck constant in eV s'][0]
    mpname        = filenames[10]

    #If the mpnumber exists, we use that number and extract what we need
    if commands[2] == 6 and commands[15] != 4:  
        #electron energies and velocities from pymatgen
        #phonon energies and velocities from model
               
        """
        The following code takes data from the Materials project website
        """
        fm.print_log(filenames,'','Gathering data from Materials Project...\n')
        #Find additonal information from materials project
        with MPRester(filenames[13]) as m: 
            #now import data file, structure, and band structure from materials project
            data = m.get_data(mpname)
            structure = m.get_structure_by_material_id(mpname,final=True) 
            bs = m.get_bandstructure_by_material_id(mpname)
        
        #plot bandstructure if using spyder
        if any('SPYDER' in name for name in os.environ):
            plotter = BSPlotter(bs)
            plotter.get_plot().show()
                                                               
        #now materials project data is stored in data
        get_sym     = data[0]['spacegroup']['crystal_system']
        get_hall    = data[0]['spacegroup']['hall']
        get_num     = data[0]['spacegroup']['number']
        natom       = structure.num_sites #number of atoms  
        get_name    = structure.formula
        density     = structure.density
        atomicnums  = structure.atomic_numbers
        fermienergy = bs.efermi
        cbm         = bs.get_cbm()
        vbm         = bs.get_vbm()
        
        #check if semiconductor or metal
        if data[0]['band_gap'] == 0.0:
            fm.print_log(filenames,'','Energy gap is zero. We have a metal! \n')
            fm.print_log(filenames,'','Metals do not currently work. Aborting program.')
            sys.exit()
        else:
            fm.print_log(filenames,'','Energy gap is %f eV.  We have a semiconductor! \n'\
                                      'The calculation will continue...\n' %data[0]['band_gap'])
        
        #print band structure information
        fm.print_log(filenames,'','Bandstructure information for: %s'%mpname)
        fm.print_log(filenames,'','Fermi energy:                  %f eV' %fermienergy)
        fm.print_log(filenames,'','CBM:                           %f eV' %cbm['energy'])
        fm.print_log(filenames,'','VBM:                           %f eV' %vbm['energy'])
        
        fm.print_log(filenames,'','CBM-Ef:                        %f eV' %(cbm['energy']-fermienergy))
        fm.print_log(filenames,'','VBM-Ef:                        %f eV' %(vbm['energy']-fermienergy))
                                                 
        #get lattice parameters                                                               
        a_lat = structure.lattice.a
        b_lat = structure.lattice.b
        c_lat = structure.lattice.c
        
        #Determine atomic numbers of atoms in unit cell
        atom_numbers = np.unique(atomicnums)
        if len(atom_numbers) >3:
            fm.print_log(filenames,'comment','Only the first two atoms in the'\
                         'chemical formula are used in the phonon calculation.')
        atomone = mv.element(int(atom_numbers[0]))
        atomtwo = mv.element(int(atom_numbers[1]))
                    
        #store parameters normally found in input file (do not change this section)
        vrs[3]  = [a_lat*a_to_meters,b_lat*a_to_meters,c_lat*a_to_meters]
        vrs[4]  = data[0]['band_gap']*ev_to_joules  #sets bandgap energy
        vrs[7]  = density*gcm3_to_kgm3              #sets material density
        vrs[14] = atomone.exact_mass*amu_to_kg      #mass of atom one (for phonon model)
        vrs[15] = atomtwo.exact_mass*amu_to_kg      #mass of atom two (for phonon model)
        vrs[52] = fermienergy*ev_to_joules          #Fermi energy in Joules
        
        commands[10] = str(get_sym)
        commands[16] = int(get_num) #symmetry number from materials project
         
        fm.print_log(filenames,'','Chemical Formula:              %s'%get_name)
        fm.print_log(filenames,'','Hall number:                   %s'%get_hall)
        fm.print_log(filenames,'','Crystal Symmetry:              %s'%get_sym)
        fm.print_log(filenames,'','Num atoms in uc:               %s'%natom)
        fm.print_log(filenames,'','Lattice Parameters:            %f %f %f'%(a_lat,b_lat,c_lat))
               
        fm.print_log(filenames,'','lpfrac:                        %i\n'%vrs[55])
               
        #Call interporlation methods from abilab for electron energies in series
        timeintot = time.time()
        kptfull,eigs,vecs,nband = ec.INTERPOLATION(vrs,commands,filenames,mpname,'electron')
                 
        timeout = time.time()
        ct.time_out(timeout-timeintot, 'full',filenames)
        fm.print_log(filenames,'','')
        
        #As of this moment, nothing is spin polarized.  Therefore, we need to 
        #cast the eigs onto a Nx by Ny by Nz grid (the same goes for the velocity file)
        kmesh = [commands[7],commands[8],commands[9]]
        elecengout = np.zeros(shape=(kmesh[0],kmesh[1],kmesh[2],eigs.shape[2]))
        elecvecout = np.zeros(shape=(kmesh[0],kmesh[1],kmesh[2],vecs.shape[2],vecs.shape[3]))
        c = 0 #counter
        for i0 in range(kmesh[0]):
            for i1 in range(kmesh[1]):
                for i2 in range(kmesh[2]):
                    #change units of energy to joules
                    elecengout[i0][i1][i2][:]    = (eigs[0][c][:])*ev_to_joules
                    elecvecout[i0][i1][i2][:][:] = vecs[0][c][:][:] 
                c+=1
        
        for i0 in range(kmesh[0]):
            for i1 in range(kmesh[1]):
                for i2 in range(kmesh[2]):
                    for j1 in range(elecvecout.shape[3]):
                        for d in range(3):
                            #multiply velocity by pi/lattice dimension in each direction and hbar in eVs
                            elecvecout[i0][i1][i2][j1][d] = elecvecout[i0][i1][i2][j1][d]*vrs[3][d]/(np.pi*hbar_evs)

                    
        #Calculate phonon energies and velocities on the same grid
        engy,vec,nbands,phonengout,phonvecout,qband = ec.GET_ENERGY_CALCS(vrs,commands,kptfull,filenames)
        
    elif commands[15] == 4 and commands[2] != 6:
        """
        The following code takes data from the Materials project website
        """
        print('This part of the code does not work as pymatgen does not include phonons')
        sys.exit()
        
    else:
        fm.print_log(filenames,'WARNING','How you got to this point is beyond me.\n'
                      ' Contact developers and send your input file.\n '
                      ' Error in READ_JSON()')

                                
    return vrs,commands,filenames,kptfull,elecengout,elecvecout,nband,phonengout,phonvecout,qband
        
def READ_NETCDF(filein, vrs, commands, filenames):
    """Load a complete ABINIT electronic grid for zeroth-order transport."""
    import numpy as np
    import scipy.constants as sc
    import file_manager as fm
    from abinit_io import crossing_branch_fit, read_abinit_electrons

    if commands[2] != 3:
        raise ValueError('tycalc 4 requires tyeng 3 and an ABINIT GSR file.')
    if commands[15] != 0 or commands[14] not in (0, []):
        raise ValueError('tycalc 4 currently supports electronic transport only; '
                         'phonon inputs are not supported.')
    if commands[21] != 0 or commands[3] != [7] or commands[20] != 1:
        raise ValueError('tycalc 4 requires tycpl 0, tyerlax 1 7 and chempottype 1.')
    if not np.isfinite(vrs[21]) or vrs[21] <= 0:
        raise ValueError('tycalc 4 requires a finite positive elecden for mobility.')
    data = read_abinit_electrons(filenames[2])
    if data.primitive_vectors_bohr is None or data.kpoint_weights is None:
        raise ValueError('tycalc 4 requires a GSR file with lattice and k-point weights.')
    if data.spinor_components != 1:
        raise ValueError('tycalc 4 requires collinear, non-spinor electronic data.')
    if np.ma.count_masked(data.band_counts) or not np.all(data.band_counts == data.band_counts[0, 0]):
        raise ValueError('tycalc 4 requires a known, uniform band count for all k-points and spins.')
    shape = tuple(commands[7:10])
    if any(n < 3 for n in shape):
        raise ValueError('tycalc 4 requires kgrdsz of at least 3 in each direction.')
    nkpt = int(np.prod(shape))
    if len(data.kpoints_reduced) != nkpt:
        raise ValueError('tycalc 4 requires a complete uniform k-point grid matching kgrdsz; '
                         'irreducible meshes and band paths are not supported.')
    if not np.allclose(data.kpoint_weights, 1.0 / nkpt, rtol=1e-6, atol=1e-10):
        raise ValueError('tycalc 4 requires uniform normalized k-point weights.')
    frac = np.mod(data.kpoints_reduced, 1.0)
    frac[np.isclose(frac, 1.0, atol=1e-8, rtol=0)] = 0.0
    indices = []
    axes = []
    for axis, n in enumerate(shape):
        start = np.min(frac[:, axis])
        indices_axis = np.rint((frac[:, axis] - start) * n).astype(int)
        if (np.any(indices_axis < 0) or np.any(indices_axis >= n)
                or not np.allclose(frac[:, axis], start + indices_axis / n,
                                   atol=1e-7, rtol=0)):
            raise ValueError('tycalc 4 requires an evenly spaced periodic k-point grid.')
        indices.append(indices_axis)
        axes.append(start + np.arange(n) / n)
    flat = np.ravel_multi_index(tuple(indices), shape)
    if len(np.unique(flat)) != nkpt:
        raise ValueError('tycalc 4 requires a complete grid without duplicate k-points.')
    nband = int(data.band_counts[0, 0])
    eigs = data.eigenvalues_ha[:, :, :nband]
    if not np.isfinite(eigs).all():
        raise ValueError('tycalc 4 requires finite electronic eigenvalues.')
    ordered = np.empty_like(eigs)
    ordered[:, flat, :] = eigs
    grid = ordered.reshape((eigs.shape[0],) + shape + (nband,))
    lattice_ang = data.primitive_vectors_bohr * (sc.physical_constants['Bohr radius'][0] / sc.angstrom)
    if np.linalg.matrix_rank(lattice_ang) != 3:
        raise ValueError('tycalc 4 requires a non-singular primitive lattice.')
    reciprocal = 2 * np.pi * np.linalg.inv(lattice_ang).T
    commands[10] = 'general'
    result = _electron_grid_transport(vrs, commands, filenames, grid, reciprocal, lattice_ang)
    if nband > 1:
        from transport_coeffs import get_temperature

        get_temperature(commands, 0)
        window_ha = 15 * sc.k * max(commands[6], 10.0) / sc.physical_constants['Hartree energy'][0]
        mu_ha = vrs[52] / sc.physical_constants['Hartree energy'][0]
        gaps = np.abs(np.diff(ordered, axis=-1))
        near_mu = ((np.abs(ordered[:, :, :-1] - mu_ha) <= window_ha)
                   | (np.abs(ordered[:, :, 1:] - mu_ha) <= window_ha))
        candidates = np.argwhere((gaps <= 0.01 / 27.211386245988) & near_mu)
        velocities = result[5].reshape((nkpt, eigs.shape[0] * nband, 3))
        rows = np.empty((len(candidates), 16))
        fits = np.empty((len(candidates) * 3, 10))
        for i, (spin, point, band) in enumerate(candidates):
            ijk = np.unravel_index(point, shape)
            rows[i] = [spin + 1, *ijk, *(axes[j][ijk[j]] for j in range(3)),
                       band + 1, band + 2, gaps[spin, point, band] * 27.211386245988,
                       *velocities[point, spin * nband + band],
                       *velocities[point, spin * nband + band + 1]]
            for axis in range(3):
                selector = [spin, *ijk, slice(band, band + 2)]
                selector[axis + 1] = slice(None)
                line = grid[tuple(selector)] * 27.211386245988
                status, same, swapped, error = crossing_branch_fit(line, ijk[axis])
                fits[3 * i + axis] = [spin + 1, *ijk, band + 1, axis,
                                      status, same, swapped, error]
        np.savetxt(filenames[9] + '.crossing_candidates', rows,
                   header='spin i j k k1 k2 k3 band1 band2 gap_eV v1x v1y v1z v2x v2y v2z '
                          '(spin/band indices 1-based, grid indices 0-based, k reduced)',
                   fmt=['%d', '%d', '%d', '%d', '%.12e', '%.12e', '%.12e',
                        '%d', '%d', '%.12e', '%.12e', '%.12e', '%.12e',
                        '%.12e', '%.12e', '%.12e'])
        np.savetxt(filenames[9] + '.crossing_fits', fits,
                   header='spin i j k band1 axis status same_cost_eV swap_cost_eV fit_error_eV; '
                          'status 0=insufficient 1=ambiguous 2=prefer_same 3=prefer_swap; '
                          'axis and grid indices are 0-based',
                   fmt=['%d'] * 7 + ['%.12e'] * 3)
        warning = ('Eigenvalue-only finite differences can be unreliable near band '
                   'crossings; %d candidate(s) within 0.01 eV are listed in %s. '
                   'The diagnostic can miss crossings between grid points.'
                   % (len(candidates), filenames[9] + '.crossing_candidates'))
        fm.print_log(filenames, 'warning', warning)
        print('WARNING:', warning)
    kpoints = np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1).reshape(-1, 3)
    fm.print_log(filenames, '', 'Loaded a complete ABINIT grid; velocities use periodic '
                 'central differences, without interpolation.')
    return result[:3] + (kpoints,) + result[4:]


def _READ_NETCDF_LEGACY(filein,vrs,commands,filenames):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    To read in a json file and modify the input variables to make an 
    easlier input file for a large amount of calculations.  This routine also 
    checks if the user is using the json file for an electron or phonon calculation
    
    Args:   filesin         - name of log and output files
            vrs             - array of input variables
            commands        - array of commands
            filesnames      - names in input files
            
    OUTPUT: arrays of energies, velocities and band indexes.
    
    Warnings: Remainder of calculations are not spin-polarized.
    
    CHILDREN: print_log()
              hall_num_to_crys_sym()
        
    """    
    import sys
    import numpy as np
    import energy_calls as ec
    import multiprocessing as mp
    import file_manager as fm
    import mendeleev as mv
    import scipy.constants as sc
    import grid_config as gc
    import grid_generator as gg
    from abipy.electrons.ebands import ElectronBands
    from abipy.dfpt.phonons import PhononBands

    bohr_to_meters = sc.physical_constants['Bohr radius'][0]
    gcm3_to_kgm3   = 1.0/sc.gram
    amu_to_kg      = sc.physical_constants['atomic mass constant'][0]
    
    elecengout = elecvecout = phonengout = phonvecout =[]
    nband   = qband      = 0
    
    if commands[2] == 3:
        #determine information from electron netcdf file
        fm.print_log(filenames,'','Gathering data from the netcdf file for the electons...\n')
    
        data_from_netcdf = ElectronBands.from_file(filenames[2])
        structure        = data_from_netcdf.structure
        nbands           = data_from_netcdf.nband
    
        # Information from netcdf file
        density     = structure.density
        atomicnums  = structure.atomic_numbers
        spgid       = structure.abi_spacegroup.spgid
    
        #convert hall number to crystal symmetry
        crys_sym = gc.hall_num_to_crys_sym(spgid)
        
        # Get lattice parameters                                                               
        a_lat = structure.lattice.a
        b_lat = structure.lattice.b
        c_lat = structure.lattice.c
    
        # Determine atomic numbers of atoms in unit cell
        atom_numbers = np.unique(atomicnums)
        if len(atom_numbers) >3:
            fm.print_log(filenames,'comment','Only the first two atoms in the'\
                     'chemical formula are used in the phonon calculation.')
        atomone = mv.element(int(atom_numbers[0]))
        atomtwo = mv.element(int(atom_numbers[1]))
        
        #determine number of calculated bands and number of access electrons    
        truth = np.empty(shape= (data_from_netcdf.eigens.shape[0],data_from_netcdf.eigens.shape[1]))
        erange = vrs[56]
        bandnum = []
        for k in range(data_from_netcdf.eigens.shape[2]):
            for i in range(data_from_netcdf.eigens.shape[0]):
                for j in range(data_from_netcdf.eigens.shape[1]):
                    if data_from_netcdf.eigens[i][j][k] <= data_from_netcdf.fermie+erange and data_from_netcdf.eigens[i][j][k] >= data_from_netcdf.fermie-erange:
                        truth[i][j] = True
                if truth.all() == True:
                    bandnum = np.append(bandnum,k)
                   
        #number of valence electrons (for chem_at_T calculation)
        occ     = 0.0
        numband = 0.0
        for i in bandnum:
            occ +=data_from_netcdf.occfacts[0][0][int(i)] 
            
        #number of bands kept
        numband = int(bandnum.max() - bandnum.min())+1   
                   
        #store parameters normally found in input file (do not change this section)
        vrs[3]       = [a_lat*bohr_to_meters,b_lat*bohr_to_meters,c_lat*bohr_to_meters]
        vrs[7]       = density*gcm3_to_kgm3              #sets material density
        vrs[14]      = atomone.mass*amu_to_kg            #mass of atom one (for phonon model)
        vrs[15]      = atomtwo.mass*amu_to_kg            #mass of atom two (for phonon model) 
        vrs[41]      = occ                               #number of electrons in kept bands
        commands[10] = crys_sym
    
        # Print data from netcdf file:
        fm.print_log(filenames,'','Electron information:')
        fm.print_log(filenames,'','Chemical Formula:               %s '%structure.composition.alphabetical_formula)
        fm.print_log(filenames,'','Lattice Parameters (Bohr):      %f %f %f'%(a_lat,b_lat,c_lat))
        fm.print_log(filenames,'','Space group number:             %i'%spgid)
        fm.print_log(filenames,'','Crystal Symmetry:               %s'%crys_sym)
        fm.print_log(filenames,'','lpfrac:                         %i'%vrs[55])
        fm.print_log(filenames,'','Number of Electron Bands (in):  %i'%nbands)
        fm.print_log(filenames,'','Number of Electron Bands (out): %i'%numband)
        fm.print_log(filenames,'','Number of Electrons:            %i\n'%occ)
        
        if numband > nbands:
            print("Additional bands where added to the input electron bands... Confused? Me too.")
            sys.exit()
        
    if commands[15] == 2:
        fm.print_log(filenames,'','Gathering data from the netcdf file for the phonons...\n')
    
        data_phonon      = PhononBands.from_file(filenames[7])
        structure        = data_phonon.structure
        qbands           = data_phonon.num_branches
    
        # Information from netcdf file
        density     = structure.density
        atomicnums  = structure.atomic_numbers
        spgid       = structure.abi_spacegroup.spgid
        
        #convert hall number to crystal symmetry
        crys_sym = gc.hall_num_to_crys_sym(spgid)
    
        # Get lattice parameters                                                               
        a_lat = structure.lattice.a
        b_lat = structure.lattice.b
        c_lat = structure.lattice.c
    
        # Determine atomic numbers of atoms in unit cell
        atom_numbers = np.unique(atomicnums)
        if len(atom_numbers) >3:
            fm.print_log(filenames,'comment','Only the first two atoms in the'\
                     'chemical formula are used in the phonon calculation.')
        atomone = mv.element(int(atom_numbers[0]))
        atomtwo = mv.element(int(atom_numbers[1]))
    
        #store parameters normally found in input file (do not change this section)
        vrs[3]       = [a_lat*bohr_to_meters,b_lat*bohr_to_meters,c_lat*bohr_to_meters]
        vrs[7]       = density*gcm3_to_kgm3        #sets material density
        vrs[14]      = atomone.mass*amu_to_kg      #mass of atom one (for phonon model)
        vrs[15]      = atomtwo.mass*amu_to_kg      #mass of atom two (for phonon model) 
        commands[10] = crys_sym
    
        # Print data from netcdf file:
        fm.print_log(filenames,'','Electron information:')
        fm.print_log(filenames,'','Chemical Formula:              %s '%structure.composition.alphabetical_formula)
        fm.print_log(filenames,'','Lattice Parameters (Bohr):     %f %f %f'%(a_lat,b_lat,c_lat))
        fm.print_log(filenames,'','Space group number:            %i'%spgid)
        fm.print_log(filenames,'','Crystal Symmetry:              %s'%crys_sym)
        fm.print_log(filenames,'','lpfrac:                        %i'%vrs[55])
        fm.print_log(filenames,'','Number of Phonon Branches:     %i\n'%qbands)
        
    #generate kpt grid
    kptfull = gg.monkpack(vrs,commands,filenames) 
    
    #start interpolation calculation
    if commands[2] == 3 and commands[15] != 2:  
        #electron energies and velocities from abinit data
        #phonon energies and velocities from model
                     
        """
        The following code takes data from the netcdf file created during a
        ground state abinit calculation
        """
        output = INTERNAL_FROM_NETCDF_ELECTRON(vrs,commands,filenames)
        
        #remove output from list
        elecengout = output[0]
        elecvecout = output[1]
        nband      = output[2]
        
        # Calculate phonon energies and velocities on the same grid
        engy,vec,nbands,phonengout,phonvecout,qband = ec.GET_ENERGY_CALCS(vrs,commands,kptfull,filenames)     
        
    elif commands[15] == 2 and commands[2] != 3:
        #electron energies and velocities from model
        #phonon energies and velocities from netcdf filetop
                     
        """
        The following code takes data from the netcdf file created during a dfpt
        abinit calculation
        """
        output = INTERNAL_FROM_NETCDF_PHONON(vrs,commands,filenames)
        
        #remove output from list
        phonengout = output[0]
        phonvecout = output[1]
        qband      = output[2]
        
        # Calculate phonon energies and velocities on the same grid
        elecengout,elecvecout,nband,peng,pvec,qbands = ec.GET_ENERGY_CALCS(vrs,commands,kptfull,filenames) 
        
    elif commands[15] == 2 and commands[2] == 3 :
        #electron energies from netcdf
        #phonon energies from netcdf
                     
        """
        The following code takes data from the netcdf file created during a
        ground state abinit calculation for electrons and phonons
        
        """
        pool   = mp.Pool(processes=max_core_number)
        first  = pool.apply_async(INTERNAL_FROM_NETCDF_ELECTRON,[vrs,commands,filenames])
        second = pool.apply_async(INTERNAL_FROM_NETCDF_PHONON,[vrs,commands,filenames])

        outputelec      = first.get()
        outputphon      = second.get()
        
        #remove output from list
        elecengout = outputelec[0]
        elecvecout = outputelec[1]
        nband      = outputelec[2]
        phonengout = outputphon[0]
        phonvecout = outputphon[1]
        qband      = outputphon[2]
        
    return vrs,commands,filenames,kptfull,elecengout,elecvecout,nband,phonengout,phonvecout,qband

def READ_FERMI_SURFACE_GRID(filein,vrs,commands,filenames):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be

    Reads a dftcontrol-produced Fermi_surface eigenvalue grid (.npz, path
    given by the tfile flag fsgridloc, filenames[5]) and computes electron
    energies/velocities from it directly -- no ABINIT netCDF, abipy, or
    materials-project lookup involved. Used by tycalc=5 (see CBES.py),
    together with tyeng=7.

    The .npz is expected to contain:
        eigenvalues_ha             - (nspin, Nx, Ny, Nz, nband) array, Hartree
        reciprocal_lattice_ang_inv - (3,3) array, rows = reciprocal lattice
                                     vectors in 1/Angstrom
        real_lattice_ang           - (3,3) array, rows = real lattice
                                     vectors in Angstrom (any Bravais
                                     lattice -- see grid_generator's
                                     get_lattice(), primlat='general')

    When the grid is spin-polarized (nspin==2), BOTH channels are used:
    the up- and down-spin bands are concatenated along the band axis (so
    nband effectively doubles), and vrs[59] (spin degeneracy) is set to
    1.0 so OnsagerT's Onsager-coefficient sum does not also apply its
    default double-occupancy assumption on top of two already-distinct
    channels (see transport_coeffs.OnsagerT and vrs[59]'s own comment in
    the varsl default list above). This is valid for collinear,
    non-spin-orbit transport: each channel contributes independently and
    additively to the total conductivity, with no spin-flip terms.

    Velocities are NOT read from anywhere -- they are computed by
    central-difference differentiating the eigenvalue grid itself, since
    it is a complete, periodic, Gamma-centered, evenly-spaced sampling of
    the full Brillouin zone: v_k = (1/hbar) grad_k E(k). The grid-index
    derivative is first converted to a fractional-coordinate derivative
    (d/df_i = N_i * d/dn_i), then to a Cartesian (1/Angstrom) derivative
    via the stored reciprocal lattice (grad_f E = B . grad_k E, so
    grad_k E = B^-1 . grad_f E, where B's rows are the reciprocal lattice
    vectors), then to m/s.

    This mode never supplies phonon data -- it exists for zeroth-order
    (electron-only) conductivity, computed with a constant relaxation time
    (tyerlax choice 7). phonengout/phonvecout/qband are returned empty/0.

    Input variables: filein    - name of input tfile (unused directly; kept
                                 for the same signature convention as
                                 READ_NETCDF/READ_JSON)
                     vrs       - list of user input variables
                     commands  - list of user input commands
                     filenames - list of input/output file names
                                 (filenames[5] = path to the .npz file)

    Output variables: vrs,commands,filenames,kptfull,elecengout,elecvecout,
                       nband,phonengout,phonvecout,qband -- same contract
                       as READ_NETCDF.

    Children: print_log()
    """
    import numpy as np
    import scipy.constants as sc
    import file_manager as fm

    npz_path = filenames[5]
    fm.print_log(filenames,'',f'Reading Fermi_surface eigenvalue grid from {npz_path}...\n')
    with np.load(npz_path) as data:
        eigenvalues_ha = data['eigenvalues_ha']              # (nspin,Nx,Ny,Nz,nband)
        recip_ang_inv  = data['reciprocal_lattice_ang_inv']  # (3,3), 1/Angstrom
        real_lattice_ang = data['real_lattice_ang']          # (3,3), Angstrom
    return _electron_grid_transport(vrs, commands, filenames, eigenvalues_ha,
                                    recip_ang_inv, real_lattice_ang)


def _electron_grid_transport(vrs, commands, filenames, eigenvalues_ha,
                             recip_ang_inv, real_lattice_ang):
    """Convert a complete periodic electron grid to CBES transport arrays."""
    import numpy as np
    import scipy.constants as sc
    import file_manager as fm

    hbar = sc.hbar
    ev_to_j = sc.eV
    ha_to_ev = 27.211386245988
    ang_to_m = sc.angstrom
    if eigenvalues_ha.ndim != 5 or eigenvalues_ha.shape[0] not in (1, 2):
        raise ValueError(
            'Fermi-surface eigenvalues must have shape (1 or 2, Nx, Ny, Nz, nband).'
        )
    if min(eigenvalues_ha.shape[1:]) < 1:
        raise ValueError('Fermi-surface grid dimensions and band count must be non-zero.')
    if recip_ang_inv.shape != (3, 3) or real_lattice_ang.shape != (3, 3):
        raise ValueError('Fermi-surface lattice matrices must both have shape (3, 3).')
    if not np.all(np.isfinite(eigenvalues_ha)) or not np.all(np.isfinite(recip_ang_inv)) \
            or not np.all(np.isfinite(real_lattice_ang)):
        raise ValueError('Fermi-surface grid and lattice data must be finite.')
    if np.linalg.matrix_rank(recip_ang_inv) < 3 \
            or np.linalg.matrix_rank(real_lattice_ang) < 3:
        raise ValueError('Fermi-surface lattice matrices must be non-singular.')
    nx,ny,nz,nband = eigenvalues_ha.shape[1:]
    if commands[7:10] != [nx, ny, nz]:
        raise ValueError('kgrdsz must match the Fermi-surface grid dimensions '
                         f'({nx}, {ny}, {nz}).')

    # Precompute the real cell volume (m^3) for get_lattice()'s
    # primlat='general' branch -- bypasses the fixed cubic/fcc/bcc/diamond/
    # hexagonal alat scheme entirely, so this works for ANY Bravais lattice.
    vrs[58] = float(abs(np.linalg.det(real_lattice_ang))) * (ang_to_m ** 3)

    if eigenvalues_ha.shape[0] > 1:
        fm.print_log(filenames,'','Fermi_surface grid is spin-polarized -- both '\
                     'the spin-up and spin-down channels are used (concatenated '\
                     'as independent bands; spin degeneracy set to 1.0 for '\
                     'this run -- see vrs[59]).')
        energy_grid_ha = np.concatenate([eigenvalues_ha[0], eigenvalues_ha[1]],
                                        axis=-1)  # (Nx,Ny,Nz,2*nband)
        vrs[59] = 1.0
    else:
        energy_grid_ha = eigenvalues_ha[0]  # (Nx,Ny,Nz,nband)
        vrs[59] = 2.0
    nband = energy_grid_ha.shape[-1]
    commands[14] = []
    commands[15] = 0

    energy_grid_j = energy_grid_ha*ha_to_ev*ev_to_j

    # Central-difference derivative w.r.t. each grid axis (periodic wrap --
    # valid since this is a Gamma-centered, evenly-spaced full-BZ grid),
    # scaled from a per-INDEX-step derivative into a per-FRACTIONAL-
    # coordinate derivative (d/df_i = N_i * d/dn_i).
    dE_df0 = nx*(np.roll(energy_grid_j,-1,axis=0) - np.roll(energy_grid_j,1,axis=0))/2.0
    dE_df1 = ny*(np.roll(energy_grid_j,-1,axis=1) - np.roll(energy_grid_j,1,axis=1))/2.0
    dE_df2 = nz*(np.roll(energy_grid_j,-1,axis=2) - np.roll(energy_grid_j,1,axis=2))/2.0
    grad_f = np.stack([dE_df0,dE_df1,dE_df2],axis=-1)  # (Nx,Ny,Nz,nband,3), J per fractional unit

    # grad_f = B . grad_k  =>  grad_k = B^-1 . grad_f  (B's rows are the
    # reciprocal lattice vectors, in 1/Angstrom -- see docstring).
    b_inv = np.linalg.inv(recip_ang_inv)
    grad_k_ang = grad_f @ b_inv.T   # (...,3), J per (1/Angstrom)

    # J per (1/Angstrom) -> J per (1/m): 1/Angstrom = 1e10 * (1/m), so
    # J*Angstrom = ang_to_m * J*m -- multiply by ang_to_m (1e-10).
    grad_k_m = grad_k_ang*ang_to_m
    velocity_grid = grad_k_m/hbar   # (Nx,Ny,Nz,nband,3), m/s

    # Flatten k-points in the SAME row-major order GRID_CONFIGT expects
    # (c = i*Ny*Nz + j*Nz + l).
    fi,fj,fl = np.meshgrid(np.arange(nx)/nx,np.arange(ny)/ny,np.arange(nz)/nz,indexing='ij')
    kptfull = np.stack([fi.ravel(),fj.ravel(),fl.ravel()],axis=-1)

    fm.print_log(filenames,'',f'Loaded a {nx}x{ny}x{nz} grid with {nband} band(s); '\
                 'velocities computed by finite-differencing the grid itself.\n')

    return vrs,commands,filenames,kptfull,energy_grid_j,velocity_grid,nband,[],[],0

def INTERNAL_FROM_NETCDF_ELECTRON(vrs,commands,filenames):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Internal defination which takes information from a netcdf file for the electron
    bandstructure and velocity calculation.
    
    Output: elecengout   - array of energies
            elecvelout   - array of velocities
            nband        - number of electron bands
    """
    import numpy as np
    import cbes_timer as ct
    import energy_calls as ec
    import file_manager as fm
    import scipy.constants as sc
    import time
   
    ev_to_joules   = sc.physical_constants['electron volt-joule relationship'][0]
    hbar_evs       = sc.physical_constants['Planck constant in eV s'][0]
            
    # Call interporlation methods from abilab for electron energies in series
    timeintot = time.time()
    eigs,vecs,nband = ec.INTERPOLATION(vrs,commands,filenames,'','netcdf_electrons')                 
    timeout = time.time()
    ct.time_out(timeout-timeintot, 'full',filenames)
    fm.print_log(filenames,'','')
    
    # As of this moment, nothing is spin polarized.  Therefore, we need to 
    # cast the eigs onto a Nx by Ny by Nz grid (the same goes for the velocity file)
    kmesh = [commands[7],commands[8],commands[9]]
    elecengout = np.zeros(shape=(kmesh[0],kmesh[1],kmesh[2],eigs.shape[2]))
    elecvecout = np.zeros(shape=(kmesh[0],kmesh[1],kmesh[2],vecs.shape[2],vecs.shape[3]))
    c = 0 #counter
    for i0 in range(kmesh[0]):
        for i1 in range(kmesh[1]):
            for i2 in range(kmesh[2]):
                #change units of energy to joules
                elecengout[i0][i1][i2][:]    = (eigs[0][c][:])*ev_to_joules
                elecvecout[i0][i1][i2][:][:] = vecs[0][c][:][:] 
            c+=1
    
    for i0 in range(kmesh[0]):
        for i1 in range(kmesh[1]):
            for i2 in range(kmesh[2]):
                for j1 in range(elecvecout.shape[3]):
                    for d in range(3):
                        #multiply velocity by pi/lattice dimension in each direction and hbar in eVs
                        elecvecout[i0][i1][i2][j1][d] = elecvecout[i0][i1][i2][j1][d]*vrs[3][d]/(np.pi*hbar_evs)

    return [elecengout,elecvecout,nband]

def INTERNAL_FROM_NETCDF_PHONON(vrs,commands,filenames):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
    
    Internal defination which takes information from a netcdf file for the phonon
    bandstructure and velocity calculation.
    
    Output: phonengout   - array of energies
            phonvelout   - array of velocities
            qband        - number of phonon bands
            
    """
    import numpy as np
    import cbes_timer as ct
    import energy_calls as ec
    import file_manager as fm
    import scipy.constants as sc
    import time
   
    hbar_has       = sc.physical_constants['Planck constant in eV s'][0]/sc.physical_constants['electron volt-hartree relationship'][0]
    ha_to_hz       = sc.physical_constants['hartree-hertz relationship'][0]
         
    # Call interporlation methods from abilab for electron energies in series
    timeintot = time.time()
    eigs,vecs,qband = ec.INTERPOLATION(vrs,commands,filenames,'','netcdf_phonons')                 
    timeout = time.time()
    ct.time_out(timeout-timeintot, 'full',filenames)
    fm.print_log(filenames,'','')
    
    # As of this moment, nothing is spin polarized.  Therefore, we need to 
    # cast the eigs onto a Nx by Ny by Nz grid (the same goes for the velocity file)
    kmesh = [commands[7],commands[8],commands[9]]
    phonengout = np.zeros(shape=(kmesh[0],kmesh[1],kmesh[2],eigs.shape[2]))
    phonvecout = np.zeros(shape=(kmesh[0],kmesh[1],kmesh[2],vecs.shape[2],vecs.shape[3]))
    c = 0 #counter
    for i0 in range(kmesh[0]):
        for i1 in range(kmesh[1]):
            for i2 in range(kmesh[2]):
                #change units of energy to joules
                phonengout[i0][i1][i2][:]    = (eigs[0][c][:])*ha_to_hz #program uses angular frequency
                phonvecout[i0][i1][i2][:][:] = vecs[0][c][:][:] 
            c+=1
    
    for i0 in range(kmesh[0]):
        for i1 in range(kmesh[1]):
            for i2 in range(kmesh[2]):
                for j1 in range(phonvecout.shape[3]):
                    for d in range(3):
                        #multiply velocity by pi/lattice dimension in each direction and hbar in ha*s
                        phonvecout[i0][i1][i2][j1][d] = phonvecout[i0][i1][i2][j1][d]*vrs[3][d]/(np.pi*hbar_has)
    
    return [phonengout,phonvecout,qband]
