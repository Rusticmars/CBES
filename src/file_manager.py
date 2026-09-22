# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 09:26:41 2016

@author : Nicholas Pike
@email  : Nicholas.pike@ulg.ac.be

Purpose : Contains all files related to the location, retreval, and storage of 
          data produced by this program. 
          
Definations : check_file()
              FIND_LOG()
              print_log()
              Print_out()
              plotout()
              print_band()
              PRINT_HEADER()
              PRINT_FOOTER()
              PRINT_REF()
              ECHO_VAR()
              PLOTBAND()
              create_path()              
              
Import as: import file_manager as fm
"""
"""
==========BEGIN MODULES==============
"""

def check_file(filename): 
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
        
    Checks if the file "filename" exists in the current directory and outputs
    a boolean value indicating whether or not the file is found. All error 
    messages are handled after calling this function.
    
    Input variables: filename - filename to be checked
    
    Output variables: logic - boolean value 
    
    Children: None.
    """
    #The following information is required from the python distribution
    import os
    
    if os.path.isfile(filename):
        logic  = True
    else:
        logic  = False
        
    return logic
    
def FIND_LOG(filename):
    """
    Author: Nicholas Pike 
    Email:  Nicholas.pike@ulg.ac.be
    
    In order to create a new log file a file name must be choosen.  By default 
    the program generates a file called 'log.txt'.  If this file already exists
    then this defination will rename the file until it no longer exists.
    
    Input variable: filename - input file name, default is log.txt
    
    Output variable: newfilename - new file name 
        
    Children: check_file()
              print_log(filesin,)
    """
    c = 1
    out = check_file(filename)
    newfilename = filename #If the file does not exist 
    while out:
        if out == True:
            string = filename+'_'+ str(c)
            c += 1
            newfilename = string
            out = check_file(newfilename)
        else:
            newfilename = filename
            break
        
    return newfilename
    
def print_log(filesin,types,to_log):
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
        
    This defintion should print to a file, known as the log, in which
    all comments, warnings, and results are printed too. This code appends (a) 
    the next line of text to the end of the file. 
    
    Input variables: to_log   - text to be printed in the log file
                     filename - name of the log file
                     types    - tells function to print a comment, warning, etc.
    
    Output variables: None.

    Children: None.
    """
    filename = filesin[8]
    if types == 'comment' or types == 'COMMENT': 
        f1= open(filename,'a')
        f1.write("COMMENT:"),
        f1.write(54*"+")
        f1.write('\n')
        f1.write(to_log+'\n')
        f1.write(54*"+"+'\n')
        f1.write('\n')
        f1.close()
    elif types == 'warning' or types =='WARNING':
        f1= open(filename,'a')
        f1.write("WARNING:"),
        f1.write(54*"+")
        f1.write('\n')
        f1.write(to_log+'\n')
        f1.write(54*"+"+'\n')
        f1.write('\n')
        f1.close()
    elif types == '':
        f1= open(filename,'a')
        f1.write(to_log+'\n')
        f1.close() 
    elif types =='list':
        f1= open(filename,'a')
        f1.write(to_log)
        f1.close() 
    elif types == 'ref':
        f1= open(filename,'a')
        f1.write(to_log+'\n')
        f1.write('\n')
        f1.close()
    elif types =='echo':
        f1= open(filename,'a')
        f1.write(to_log+'\n')
        f1.close()
    else:
        #Do nothing
        print("Nothing happened since the type was wrong: CODING ERROR.")
    
    return None
    
def Print_out(varname,fileout,types,col_num):
    """
    Author: Nicholas Pike 
    Email :  Nicholas.pike@ulg.ac.be
        
    Stores the generated data in "varname" to the file "fileout".
    
    Args: varname - variable named generated in main_transport.py
                     fileout - name of output file
                     types   - string telling file to write or append
                     col_num - number of columns to print to file
    
    Output variable: None.
    
    Children: None.    
    """
    if col_num == 3.0 and fileout == 'kpoints':
        f2= open(fileout, types)
        f2.writelines("#Kpoint grid given as kx ky kz\n")
        f2.writelines("kptinfo %i real\n" %len(varname))
        for i in range(len(varname)):
            f2.writelines("%1.16e %1.16e %1.16e\n" %(varname[i][0],\
                                                     varname[i][1],\
                                                     varname[i][2]))
        f2.close()
        
    elif col_num ==4.0 and fileout == 'fermiplot':
        f2= open(fileout, types)
        f2.writelines("#Points corresponding to Fermi energy as i j k nband\n")
        for i in range(len(varname)):
            f2.writelines("%1.16e %1.16e %1.16e %i\n" %(varname[i][0],\
                                                     varname[i][1],\
                                                     varname[i][2],\
                                                     varname[i][3]))
        f2.close()
        
    elif col_num == 4.0 and fileout =='energy_electrons':
        N1 = varname.shape[0]
        N2 = varname.shape[1]
        N3 = varname.shape[2]
        f2 = open(fileout,types)
        f2.writelines('#Electron energy as E1 E2 E3.. etc\n')
        f2.writelines("energyinfo %i %i %i %i \n" %(N1, N2, N3, col_num))
        #Now since the energy is calculated on a nx x ny x nz x nband 
        #array we have to unfold that array and print the values
        for l in range(N1):
            for j in range(N2):
                for k in range(N3):
                    f2.writelines("%1.16e %1.16e %1.16e %1.16e\n"\
                                %(varname[l][j][k][0],varname[l][j][k][1],\
                                  varname[l][j][k][2],varname[l][j][k][3]))
        f2.close()
        
    elif col_num == 2.0 and fileout =='energy_electrons':
        N1 = varname.shape[0]
        N2 = varname.shape[1]
        N3 = varname.shape[2]
        f2 = open(fileout,types)
        f2.writelines('#Electron energy as E1 E2 E3.. etc\n')
        f2.writelines("energyinfo %i %i %i %i \n" %(N1, N2, N3, col_num))
        #Now since the energy is calculated on a nx x ny x nz x nband array 
        #we have to unfold that array and print the values
        for l in range(N1):
            for j in range(N2):
                for k in range(N3):
                    f2.writelines("%1.16e %1.16e\n" %(varname[l][j][k][0],\
                                                      varname[l][j][k][1]))
        f2.close()
    
    elif col_num ==4.0 and fileout =='energy_phonons':
        N1 = varname.shape[0]
        N2 = varname.shape[1]
        N3 = varname.shape[2]
        f2 = open(fileout,types)
        f2.writelines('#Phonon energy as omega1 omega2 . etc\n')
        f2.writelines("energyinfo %i %i %i %i \n" %(N1, N2, N3, col_num))
        #Now since the energy is calculated on a nx x ny x nz x nband array
        #we have to unfold that array and print the values
        for l in range(N1):
            for j in range(N2):
                for k in range(N3):
                    f2.writelines("%1.16e %1.16e\n" %(varname[l][j][k][0],\
                                                      varname[l][j][k][1]))
        f2.close()
        
    elif col_num ==2.0 and fileout =='energy_phonons':
        N1 = varname.shape[0]
        N2 = varname.shape[1]
        N3 = varname.shape[2]
        f2 = open(fileout,types)
        f2.writelines('#Phonon energy as omega1 omega2 . etc\n')
        f2.writelines("energyinfo %i %i %i %i\n" %(N1, N2, N3, col_num))
        #Now since the energy is calculated on a nx x ny x nz x nband array
        #we have to unfold that array and print the values
        for l in range(N1):
            for j in range(N2):
                for k in range(N3):
                    f2.writelines("%1.16e %1.16e\n" %(varname[l][j][k][0],\
                                                      varname[l][j][k][1]))
        f2.close()
        
    elif col_num == 2.0 and fileout == 'velocity_electrons':
        N1 = varname.shape[0]
        N2 = varname.shape[1]
        N3 = varname.shape[2]
        f2 = open(fileout,types)
        f2.writelines('#Electron velocity vx1 vy1 vz1 \n')
        f2.writelines("vecinfo %i %i %i %i \n" %(N1, N2, N3, col_num))
        #Now since the velocity is calculated on a nx x ny x nz x nband x 3 
        #array we have to unfold that array and print the values
        for l in range(N1):
            for j in range(N2):
                for k in range(N3):
                    f2.writelines("%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n"\
                                %(varname[l][j][k][0][0],varname[l][j][k][1][0],\
                                  varname[l][j][k][2][0],varname[l][j][k][0][1],\
                                  varname[l][j][k][1][1],varname[l][j][k][2][1]))
        f2.close()
        
    elif col_num == 4.0 and fileout == 'velocity_electrons':
        N1 = varname.shape[0]
        N2 = varname.shape[1]
        N3 = varname.shape[2]
        f2 = open(fileout,types)
        f2.writelines('#Electron velocity vx1 vy1 vz1 \n')
        f2.writelines("vecinfo %i %i %i %i \n" %(N1, N2, N3, col_num))
        #Now since the velocity is calculated on a nx x ny x nz x nband x 3
        #array we have to unfold that array and print the values
        for l in range(N1):
            for j in range(N2):
                for k in range(N3):
                    f2.writelines("%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\
                                   %1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n"\
                                   %(varname[l][j][k][0][0],\
                                     varname[l][j][k][1][0],\
                                     varname[l][j][k][2][0],\
                                     varname[l][j][k][0][1],\
                                     varname[l][j][k][1][1],\
                                     varname[l][j][k][2][1],\
                                     varname[l][j][k][0][2],\
                                     varname[l][j][k][1][2],\
                                     varname[l][j][k][2][2],\
                                     varname[l][j][k][0][3],\
                                     varname[l][j][k][1][3],\
                                     varname[l][j][k][2][3]))
        f2.close()
        
    elif col_num == 2.0 and fileout == 'velocity_phonons':
        N1 = varname.shape[0]
        N2 = varname.shape[1]
        N3 = varname.shape[2]
        f2 = open(fileout,types)
        f2.writelines('#phonon velocity vx1 vy1 vz1 \n')
        f2.writelines("vecinfo %i %i %i %i \n" %(N1, N2, N3, col_num))
        #Now since the velocity is calculated on a nx x ny x nz x nband x 3 
        #array we have to unfold that array and print the values
        for l in range(N1):
            for j in range(N2):
                for k in range(N3):
                    f2.writelines("%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n"\
                                %(varname[l][j][k][0][0],varname[l][j][k][1][0],\
                                varname[l][j][k][2][0],varname[l][j][k][0][1],\
                                varname[l][j][k][1][1],varname[l][j][k][2][1]))
        f2.close()

    elif col_num == 7.0 and fileout == 'reduced_k_grid':
        f2= open(fileout, types)
        f2.writelines("#Reduced Kpoint grid given as kx ky kz En vxn vyn vzn\n")
        for i in range(len(varname)):
            f2.writelines("%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n"\
                        %(varname[i][0],varname[i][1],varname[i][2],\
                        varname[i][3],varname[i][4],varname[i][5],\
                        varname[i][6]))
        f2.close()
        
    elif fileout =='electron_relaxation':
        temp = col_num
        fileoutname = fileout+'_T_'+str(temp)
        f2 = open(fileoutname,types)
        f2.writelines("#Electron Relaxation as a function of k point\n")
        for i in range(len(varname)):
            f2.writelines("%1.16e %i %i %i\n" %(varname[i][0],varname[i][1],\
                                                varname[i][2],varname[i][3]))
        f2.close()
        
    elif fileout =='phonon_relaxation':
        temp = col_num
        fileoutname = fileout+'_T_'+str(temp)
        f2 = open(fileoutname,types)
        f2.writelines("#Phonon Relaxation as a function of k point\n")
        for i in range(len(varname)):
            f2.writelines("%1.16e %i %i %i \n" %(varname[i][0], varname[i][1],\
                                                 varname[i][2], varname[i][3]))
        f2.close()
           
    elif col_num == 6.0:
        f2= open(fileout, types)
        f2.writelines("# Onsager matrix elements as xx, xy, xz, yy, yz, zz\n")
        for i in range(len(varname)):
            f2.writelines("%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n" \
                        %(varname[i][0],varname[i][1],varname[i][2],\
                          varname[i][3],varname[i][4],varname[i][5],\
                          varname[i][6]))
        f2.close()
    elif col_num == 110:
        f2= open(fileout, types)
        f2.writelines("# All 9 components of the Onsager matrix elements to first and second order\n")
        f2.writelines("# lee0, leq0, lqe0, lqq0, lqpq0, lqpe0, lee1, leq1, lqe1, lqq1, lqpq1, lqpe1\n")
        for i in range(varname.shape[0]):
            for j in range(varname.shape[1]):
                if j == 0 :
                    f2.writelines("%1.4e " %varname[i][j])
                elif j ==109:
                    f2.writelines("%1.16e\n" %varname[i][j])
                else:
                    f2.writelines("%1.16e " %varname[i][j])
        f2.close()    
        
    elif col_num == 2.0:
        f2= open(fileout, types)
        f2.writelines("# Chemical Potential\n")
        for i in range(len(varname)):
            f2.writelines("%1.16e %1.16e\n" %(varname[i][0],varname[i][1]))
        f2.close()
    
    elif col_num == 5.0 and fileout == 'elec_vvtdf':
        f2= open(fileout, types)
        f2.writelines("%1.16e %1.16e %1.16e %1.16e %1.16e %1.16e\n" \
                        %(varname[0][0],varname[0][1],varname[0][2],\
                          varname[1][1],varname[1][2],varname[2][2]))
        f2.close()
        
        
    else:
        print("Column number not specified for plot outputs.  Contact Developer")
        
    return None   
    
#def Print_band(varname,fileout,types,nbands):
#    """
#    Author: Nicholas Pike
#    Email : Nicholas.pike@ulg.ac.be
#        
#    Stores the generated data in "varname" to the file "fileout".
#    
#    Input variables: varname - variable named generated in main_transport.py
#                     fileout - name of output file
#                     types   - string telling file to write or append
#                     nbands  - number of electron bands
#    
#    Output variable: None.
#        
#    Children: None.    
#    """
#    #The following information is required from the python distribution
#    import sys
#    
#    f2= open(fileout, types)
#    if nbands == 1:
#        for i in range(len(varname)):
#            f2.writelines("%1.0d %1.3e\n" %(i,varname[i][0]))
#    elif nbands == 2:
#        for i in range(len(varname)):
#            f2.writelines("%1.0d %1.3e %1.3e\n" %(i,varname[i][0],\
#                                                    varname[i][1]))
#    elif nbands == 3:
#        for i in range(len(varname)):
#            f2.writelines("%1.0d %1.3e %1.3e %1.3e\n" %(i,varname[i][0],\
#                                                          varname[i][1],\
#                                                          varname[i][2]))
#    elif nbands == 4:
#        for i in range(len(varname)):
#            f2.writelines("%1.0d %1.3e %1.3e %1.3e %1.3e\n" %(i,varname[i][0],\
#                                                                varname[i][1],\
#                                                                varname[i][2],\
#                                                                varname[i][3]))
#    elif nbands == 5:
#        for i in range(len(varname)):
#            f2.writelines("%1.0d %1.3e %1.3e %1.3e %1.3e %1.3e\n"\
#                         %(i,varname[i][0],varname[i][1],varname[i][2],\
#                         varname[i][3],varname[i][4]))
#    elif nbands == 12:
#        for i in range(len(varname)):
#            f2.writelines('%1.0d %1.3e %1.3e %1.3e %1.3e %1.3e %1.3e %1.3e'\
#                          '%1.3e %1.3e %1.3e %1.3e %1.3e\n' %(i,varname[i][0],\
#                                                                varname[i][1],\
#                                                                varname[i][2],\
#                                                                varname[i][3],\
#                                                                varname[i][4],\
#                                                                varname[i][5],\
#                                                                varname[i][6],\
#                                                                varname[i][7],\
#                                                                varname[i][8],\
#                                                                varname[i][9],\
#                                                                varname[i][10],\
#                                                                varname[i][11]))
#    else:
#        print("WARNING: Error in Print_band contact developer.")
#        sys.exit()
#        
#    f2.close()   
#    
#    return  None  
        
def PRINT_HEADER(command,infile,filein):
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
        
    Prints a header to the log file, output file, and terminal when the user
    starts to run the program. 
    
    Input variables: command - list of user input commands
                     infile  - name of input file
                     filein  - list of input files
    
    Output variable: None.
        
    Children: print_log()
              CHECKVERSION()
              
    """
    #The following information is required from the python distribution
    import input_check as ic
    import time
    
    #Check program software 
    string_python,string_numpy,string_scipy,string_mend,string_pymat,string_abipy,float_info = ic.CHECKVERSION()
    
    #get date and time as a string
    now = time.strftime("%c")
        
    #Header for log file
    print_log(filein,'','\n')
    print_log(filein,'','='*20+'Version 0.0.0 ' +'='*20 )
    print_log(filein,'','   Program written by Nicholas Pike\n   Email if you have '\
                  'questions: Nicholas.pike@ulg.ac.be\n')
    print_log(filein,"",'             CCCCCC   BBBBBB     EEEEEE   SSSSSS                ')
    print_log(filein,"",'             CCCCCC   BB  BBB    EE  EE   SSS  S                ')
    print_log(filein,"",'             CCC  C   BB   BBB   EE       SSS                   ')
    print_log(filein,"",'             CCC      BBBBBBB    EEEE     SSSSSS                ')    
    print_log(filein,"",'             CCC  C   BB   BBB   EE          SSS                ')
    print_log(filein,"",'             CCCCCC   BB  BBB    EE  EE   S  SSS                ')
    print_log(filein,"",'             CCCCCC   BBBBBB     EEEEEE   SSSSSS                ')
    print_log(filein,"" ,'\n') 
    print_log(filein,"",'Current date & time:\n %s\n' %now)
    print_log(filein,"","Software information:")
    print_log(filein,"",string_python)    
    print_log(filein,"",string_numpy) 
    print_log(filein,"",string_scipy) 
    print_log(filein,"",string_mend) 
    print_log(filein,"",string_pymat) 
    print_log(filein,"",string_abipy)     
    print_log(filein,"","")
    print_log(filein,"",'System Information:')
    print_log(filein,"","Largest Number:  %s"%float_info.max)
    print_log(filein,"","Smallest Number: %s"%float_info.min)
    print_log(filein,"","Max Exponent:    %s"%float_info.max_exp)
    print_log(filein,"","Min Exponent:    %s"%float_info.min_exp)
    print_log(filein,"","")
    print_log(filein,"","Program information:")
    print_log(filein,"","Input file:  %s" %infile)  
    print_log(filein,"","Log file:    %s" %filein[8])  
    print_log(filein,"","")
    print_log(filein,'','='*54+'\n')   

    return None
    
def PRINT_FOOTER(vrs,command,filesin,nbands,qbands,totalt):
    """
    Author: Nicholas Pike 
    Email : Nicholas.pike@ulg.ac.be
        
    Prints a footer to the log file and output file when the user
    runs the program. 
    
    Input variables: version - indicates version number
                     command - list of user input commands
                     filesin - list of input files
                     nbands  - number of electron bands
                     qbands  - number of phonon bands
                     totalt  - calculation time
    
    Output variable: None.
       
    Children: print_log(filesin,)
              echo_var()
              print_ref()
              
    """
    #The following information is required from the python distribution\
    import cbes_timer as ct
    
    #Calls functions which print specific items.
    print_log(filesin,'','='*54)
    ECHO_VAR(vrs,command,filesin,nbands,qbands)
    print_log(filesin,'','='*54+'\n')
    PRINT_REF(command,filesin)
    print_log(filesin,'','='*54)
    ct.time_out(totalt,'full',filesin)
   
    print_log(filesin,'','='*54+'\n')
    print_log(filesin,'','The program has complete and has printed the output data\n')
    print_log(filesin,'','\n\nThank you for using this program!\n\n')
        
    return None

"""
============================================================================
                  PRINT OUTPUT FILES
============================================================================                  
"""
    
def PRINT_REF(command,filesin):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Prints a list of references used in the program based on the users selection 
    during menu function calls
    
    Input variables: command - user choices from input file
  
    Output variables:  None.   

    Children: print_log(filesin,)
    """   
    print_log(filesin,'','The following references should be cited if this program '\
                  'is used.\n')

    #Print references related to calculation of Onsager coefficients.
    if command[0] == 1:
        print_log(filesin,'ref','The functional form of the Onsager coefficients comes'\
                        ' from\n N.A. Pike and D. Stroud PRB 90, 174435 (2014).')
    elif command[0] == 2:
        print_log(filesin,'ref','The functional form of the Onsager coefficients comes'\
                        ' from\n N.A. Pike and D. Stroud PRB 90, 174435 (2014).')
    elif command[0] == 3:
        print_log(filesin,'ref','The functional form of the Onsager coefficients comes'\
                        ' from\n N.A. Pike and D. Stroud PRB 90, 174435 (2014).')

        
    #Print references related to the calculation of the k-point grid.
    if command[1] == 1:
        print_log(filesin,'ref','The Monkhurst-Pack algorithm should be cited as\n'\
                        'Monkhurst and Pack PRB 13, 5188 (1976).')
    elif command[1] == 2:
        print_log(filesin,'ref','Abinit generated the k-point grid.  Please '\
                        'cite\n Gonze et al Computer Physics Communications '\
                        '180, 2582-2615 (2009).')
        
    #Print references related to the calculation of the electron energy and velocity
    if command[2] == 1:
        print_log(filesin,'ref','The Electron energy comes from k dot p theory. Please '\
                        'cite\n Kane J. Phy. Chem. Solids. 1, 249-261 (1957).')
    elif command[2] ==2:
        print_log(filesin,'ref','The k dot p model with strain from\n Uwe et. al. Jap. '\
                        'J. Appl. Phy. 24, 335-337 (1985).')
    elif command[2] ==3:
        print_log(filesin,'ref','Using Abinit generated data for the electron energies. '\
                         'Please cite\n Gonze et al Computer Physics '\
                         'Communications 180, 2582-2615 (2009).')
    elif command[2] == 4:
        print_log(filesin,'ref','4 band k dot p model.  Should be for testing only.')
    elif command[2] == 5:
        print_log(filesin,'ref','Tight-binding model of for twisted graphene from\n '\
                         'Lopes dos Santos et al.  PRL 99, 256802 s(2007).')
    elif command[2] == 6: 
        print_log(filesin,'ref','Materials Project Input data. Please refer to their\n '\
                               'website for references.')   
        
    #Print references related to the calculation of the electron relaxation.
    if command[3] ==1: 
        print_log(filesin,'ref','Using Abinit generated data for the relaxation times.'\
                        ' Please cite\n Gonze et al Computer Physics '\
                        'Communications 180, 2582-2615 (2009).')
    elif command[3] ==2:
        print_log(filesin,'ref','The form of deformation-potential scattering comes'\
                        ' from\n D. Rode PRB 3 3287 (1971) and\n J. Bardeen and'\
                        'W. Schockley PRB 80, 71 (1950).')
    elif command[3] ==3:
        print_log(filesin,'ref','The form of piezoelectric scattering comes from\n D. '\
                         'Rode PRB 3 3287 (1971).')
    elif command[3] ==4:
        print_log(filesin,'ref','The form of heavy-hole/impurity scattering comes '\
                        'from\n D. Rode PRB 3 3287 (1971) and\n D. Rode and '\
                         'S. Knight Phy. Rev. 3, 2534 (1971).')
    elif command[3] ==5:
        print_log(filesin,'ref','The form of electron-phonon scattering comes from\n '\
                         'Himmetoglu et al PRB 90, 241204(R) (2014).')
    elif command[3] ==6:
        print_log(filesin,'ref','The analytic forms of scattering come from\n D. Rode'\
                        'PRB 3 3287 (1971) and\n Himmetoglu et al PRB 90, '\
                         '241204(R) (2014).')
    elif command[3] ==8: 
        print_log(filesin,'ref','Electron-neutral impurity scattering from\n Erginsoy '\
                        'Phy. Rev. 79, 1013 (1950)')
        
    #Print References related to the relaxation times of the phonons
    if command[14] == 1:
        print_log(filesin,'ref','Using Abinit generated data for the phonon relaxation '\
                         'times.  Please cite\n Gonze et al Computer Physics '\
                         'Communications 180, 2582-2615 (2009).')
    elif command[14] == 2:
        print_log(filesin,'ref','The relaxation time of phonons due to impurities was '\
                        'taken from\n Klemens Phys. Rev. 119, 507 (1960) .')
    elif command[14] == 3:
        print_log(filesin,'ref','The relaxation time of phonons due to Umklapp process '\
                        'was taken from\n Julian Phys. Rev. 137, 128 (1965).')
    elif command[14] == 4: 
        print_log(filesin,'ref','The relaxation time of phonons due to boundary '\
                        'scattering is taken from\n Klemens "Thermal '\
                        'conductivity of solids at low temperatures."\n 1956.')
    elif command[14] == 6:
        print_log(filesin,'ref','The relaxation time of phonons due to normal '\
                        'scattering is half the selected umklapp scattering.')
    elif command[14] == 7:
        print_log(filesin,'ref','The relaxation time of phonons due to umklapp '\
                        'scattering from\n Slack "The thermal conductivity of'\
                        'nonmetallic crystals." 1979.')
    elif command[14] == 8:
        print_log(filesin,'ref','The relaxation time of phonon electron scattering '\
                        'from\n Ziman Philo. Mag. 1, 191 (1954).')

        
    #Print References related to the energy of the phonons
    if command[15] == 1:
        print_log(filesin,'ref','Two-band model for the phonon energies comes from\n '\
                        'Ashcroft and Mermin, "Solid State Physics" (Holt-'\
                        'Saunders International Edition,1976).')
    elif command[15] ==2:
        print_log(filesin,'ref','Using Abinit generated data for the phonon energies. '\
                        'Please cite\n Gonze et al Computer Physics'\
                        'Communications 180, 2582-2615 (2009).')
    elif command[15] == 4:
        print_log(filesin,'ref','Phonon energy data from Materials Project.\n '
                          'Use references on their website.')
        
    #Prints references related to the electron energy band temperature dependence
    if command[18] == 1:
        print_log(filesin,'ref','Varshni equation for the electronic band gap from\n '\
                        'K. P. Varshni, Physica (Utrecht) 34, 149 (1967).')
    elif command[18] == 2:
        print_log(filesin,'ref','ODonnell and Chen equation for the electronic band gap from\n '\
                        ' ODonnell and Chen, Appl. Phys. Lett. 58, 2924 (1991).')
    elif command[18] == 3:
        print_log(filesin,'ref','Effect of thermal expansion on the electronic band gap from\n '\
                        'Lautenschlager, P., Allen, P. B., Cardona, M PRB 31,2163-2171 (1985).')
    return 

def ECHO_VAR(vrs,command,filesin,nbands,qbands):
    """
    Author: Nicholas Pike
    Email : Nicholas.pike@ulg.ac.be
        
    Echos the input variables used in the calculation.
    
    Input variables: vrs     - input variables from main_transport.py
                     command - list of user supplied commands
                     filesin - list of input files.
                     nbands  - number of electronic bands
                     qbands  - number of phonon bands
    
    Output variable: None.
    
    Children: print_log()
    """    
    #needed from python distribution
    import numpy as np
    
    print_log(filesin,'','The following variables where loaded from the input file\n '\
                 'or are default values for this calculation.')
    print_log(filesin,'',' ')        
    print_log(filesin,'','Temperature Range')
    print_log(filesin,'echo','Start Temp   (K): %s' %command[5])
    print_log(filesin,'echo','Maximum Temp (K): %s' %command[6])
    print_log(filesin,'echo','Step number  ( ): %s\n' %command[4])

    print_log(filesin,'','Physical Properties of Material:\n')
    print_log(filesin,'echo','High f dielectric const ( ): %s' %vrs[1])
    print_log(filesin,'echo','Static dielectric const ( ): %s' %vrs[2])
    if isinstance(vrs[3], (list, tuple, np.ndarray)):
        print_log(filesin,'echo','Lattice Constants       (m): %e %e %e' %(vrs[3][0],\
                                                                   vrs[3][1],\
                                                                   vrs[3][2]))
    else:
        # vrs[3] stays at its scalar default (never set to [a,b,c]) under
        # primlat='general' -- that mode supplies the real lattice matrix
        # directly (vrs[58], the precomputed volume) and never touches
        # vrs[3] at all (see grid_generator.get_lattice()'s 'general'
        # branch), so there is nothing meaningful to echo here.
        print_log(filesin,'echo','Lattice Constants       (m): n/a (primlat=general)')
    print_log(filesin,'echo','Density of material(kg/m^3): %e' %vrs[7])
    print_log(filesin,'echo','Sound Velocity        (m/s): %e' %vrs[8])
    print_log(filesin,'echo','Impurity Density    (1/m^3): %e' %vrs[22])
    print_log(filesin,'echo','Free electron den   (1/m^3): %e' %vrs[21]) 
    print_log(filesin,'echo','Neutral Imp. Density(1/m^3): %e' %vrs[37])
    print_log(filesin,'echo','Long. elastic const (N/m^2): %e' %vrs[11])
    print_log(filesin,'echo','Trans. elastic const(N/m^2): %e' %vrs[12])
    print_log(filesin,'echo','Piezoelectric const      (): %e' %vrs[13])
    print_log(filesin,'echo','Deformation Energy      (J): %e' %vrs[10])
    print_log(filesin,'echo','Mass 1                 (kg): %e' %vrs[14])
    print_log(filesin,'echo','Mass 2                 (kg): %e' %vrs[15])
    print_log(filesin,'echo','Length in x             (m): %e' %vrs[18])
    print_log(filesin,'echo','Length in y             (m): %e' %vrs[19])
    print_log(filesin,'echo','Length in z             (m): %e' %vrs[20])        
    print_log(filesin,'','')
    print_log(filesin,'','Band Parameter of Materials:\n')
    print_log(filesin,'echo','Energy gap at Gamma  (J): %e' %vrs[4])
    print_log(filesin,'echo','S-P overlap energy   (J): %e' %vrs[5])
    print_log(filesin,'echo','Spin-Split Gap       (J): %e' %vrs[6])
    print_log(filesin,'echo','UWE Strain            (): %e' %vrs[23])
    print_log(filesin,'echo','UWE A                 (): %e' %vrs[24])
    print_log(filesin,'echo','UWE B                 (): %e' %vrs[25])
    print_log(filesin,'echo','UWE C                 (): %e' %vrs[26])        
    print_log(filesin,'echo','UWE b                 (): %e' %vrs[27])  
    print_log(filesin,'echo','Average mass          (): %e' %vrs[28])
    print_log(filesin,'echo','E1 testing           (J): %e' %vrs[29])  
    print_log(filesin,'echo','E2 testing           (J): %e' %vrs[30])  
    print_log(filesin,'echo','P testing         (J kg): %e %e %e' %(vrs[31][0],\
                                                            vrs[31][1],\
                                                            vrs[31][2])) 
    print_log(filesin,'echo','Meffective            (): %e' %vrs[32]) 
    if isinstance(vrs[33],np.ndarray):
        for i in range(vrs[33].shape[0]):
            if i <1:
                print_log(filesin,'echo','Impurity Mass       (kg): %e' \
                          %vrs[33][i][0])
            else: 
                print_log(filesin,'echo','                    (kg): %e'\
                          %vrs[33][i][0])
    else:
        print_log(filesin,'echo','Impurity Mass       (kg): %e' %vrs[33])
        
    print_log(filesin,'echo','Neutral Mass        (kg): %e' %vrs[38])
    print_log(filesin,'echo','Ion Mass            (kg): %e' %vrs[34])
    if isinstance(vrs[33],np.ndarray):
        for i in range(vrs[33].shape[0]):
            if i <1:
                print_log(filesin,'echo','Ion Concentration     (): %e'\
                          %vrs[33][i][1])
            else: 
                print_log(filesin,'echo','                      (): %e'\
                          %vrs[33][i][1])
    else:
        print_log(filesin,'echo','Ion Concentration     (): %e' %vrs[35])
    
    print_log(filesin,'echo','Spring Constant    (N/m): %e\n' %vrs[36])

    print_log(filesin,'','Band Gap energy parameters:')
    print_log(filesin,'echo','Valpha             (J/K): %e' %vrs[17])
    print_log(filesin,'echo','Vbeta                (K): %e' %vrs[45])
    print_log(filesin,'echo','OdonnelS              (): %e' %vrs[46])
    print_log(filesin,'echo','Odonnelavg            (): %e' %vrs[47])
    print_log(filesin,'echo','alpha                 (): %e' %vrs[48])
    print_log(filesin,'echo','Enggap               (J): %e' %vrs[49])
    print_log(filesin,'echo','Compressibility       (): %e' %vrs[50])
    print_log(filesin,'echo','Debye Temperature    (K): %e' %vrs[42])
    print_log(filesin,'echo','Grunheisen Parameter  (): %e\n' %vrs[44])

    print_log(filesin,'','Program Parameters:')
    print_log(filesin,'echo','K-point max            (): %e' %vrs[16])
    print_log(filesin,'echo','Chempot toler          (): %e' %vrs[39])
    print_log(filesin,'echo','number valence elec   (e): %e' %vrs[41])
    print_log(filesin,'echo','Iteration for chempot  (): %e\n' %vrs[40])  

    print_log(filesin,'echo','Monkhurst-Pack Grid size: %d x %d x %d' %(command[7],\
                                                                command[8],\
                                                                command[9]))
    if command[10] == 'cubic':
        print_log(filesin,'echo','Unit Cell Symmetry:        Cubic')
    elif command[10] == 'FCC' or command[10] =='fcc':
        print_log(filesin,'echo','Unit Cell Symmetry:        FCC')
    elif command[10] == 'BCC' or command[10] =='bcc':  
        print_log(filesin,'echo','Unit Cell Symmetry:        BCC')
    elif command[10] == 'Diamond' or command[10] =='diamond':
        print_log(filesin,'echo','Unit Cell Symmetry:      Diamond')      
    elif command[10] == 'hexagonal' or command[10] =='Hexagonal' or command[10]== 'HEX':
        print_log(filesin,'echo','Unit Cell Symmetry:      Hexagonal')     
    else:
        print_log(filesin,'echo','Unit Cell Symmetry:       Undefined.')  
    print_log(filesin,'','')

    return None
    
