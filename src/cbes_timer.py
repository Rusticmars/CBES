# -*- coding: utf-8 -*-
"""
Created on Tue Dec 13 09:39:10 2016

@author: Nicholas Pike
@email : Nicholas.pike@ulg.ac.be

Purpose: Timer built to display the time taken on different parts of the 
         calculation.  Ouput string in terms of seconds, minutes and hours

Definations: time_out()

import as: import cbes_timer as ct
"""
def time_out(totalt,style,filesin):
    """
    Author: Nicholas Pike Nicholas.pike@ulg.ac.be
    
    Calculates the total time the calculation ran and reports that time in 
    terms of hours, minutes and seconds.
    
    Input variables: totalt   - total time from main_transport.py
                     style    - full or partial time calculation
                     filesin  - name of inputfiles
    
    Output variables: None.
    
    TODO: Works as of March 1, 2016
    
    Parents:  cbes.py
    
    Children: print_log()
    """
    #The following information is required from the CBES distribution
    import file_manager as fm
    
    #Use total time to calculate the number of hours, minutes and seconds spent 
    # during the calculation.
    if style == 'full':    
        if totalt <= 60.0:   
            seconds = totalt
            #now print the time in seconds        
            fm.print_log(filesin,'','Time to complete the calculation: %.2f seconds.'\
                            %(seconds))
        elif totalt > 60.0 and totalt <= 3600: 
            for i in range (0,60):
                newt = i*60
                if newt <= totalt:
                    minutes = i
                else:
                    minutes += 0
            seconds = totalt - minutes*60
            #now print the time in minutes and seconds        
            fm.print_log(filesin,'','Time to complete the calculation: %s minutes and '\
                             '%.2f seconds.' %(minutes, seconds))
        elif totalt > 3600 and totalt <=86400:
            for i in range(0,24):
                newt = i*3600
                if newt <= totalt:
                    hour = i
                else: 
                    hour += 0
            for i in range(0,60):
                newt = i*60
                newtotalt = totalt - hour*3600
                if newt<= newtotalt:
                    minutes = i
                else:
                    minutes += 0
            seconds = newtotalt- minutes*60
            #now print the time in minutes and seconds        
            fm.print_log(filesin,'','Time to complete the calculation: %s hours, '\
                            '%s minutes, and %.2f seconds.' %(hour,minutes,\
                                                              seconds))
        else:
            print('Calculation took more then a day.')
    elif style == 'partial':
        if totalt <= 60.0:   
            seconds = totalt
            #now print the time in seconds        
            fm.print_log(filesin,'','Time to complete this part of the calculation:'\
                          ' %.2f seconds.\n' %(seconds))
        elif totalt > 60.0 and totalt <= 3600: 
            for i in range (0,60):
                newt = i*60
                if newt <= totalt:
                    minutes = i
                else:
                    minutes += 0
            seconds = totalt - minutes*60
            #now print the time in minutes and seconds        
            fm.print_log(filesin,'','Time to complete this part of the calculation: '\
                             '%s minutes and %.2f seconds.\n' %(minutes, seconds))
        elif totalt > 3600 and totalt <=86400:
            for i in range(0,24):
                newt = i*3600
                if newt <= totalt:
                    hour = i
                else: 
                    hour += 0
            for i in range(0,60):
                newt = i*60
                newtotalt = totalt - hour*3600
                if newt<= newtotalt:
                    minutes = i
                else:
                    minutes += 0
            seconds = newtotalt- minutes*60
            #now print the time in minutes and seconds        
            fm.print_log(filesin,'','Time to complete this part of the calculation: %s '\
                         'hours, %s minutes, and %.2f seconds.\n' %(hour,\
                                                                    minutes,\
                                                                    seconds))
        else:
            print('Calculation took more then a day.')        
    else:
        print("Error in time_it. Contact Developer.")
        
    return None