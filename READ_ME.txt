######################
#       CBES         #
######################

This program provides a way to calculate the transport properties of semiconducting materials
using first-prinicple calculations and model calculations for the electron and phonon energies and model calculations for the electron and phonon relaxation time.

To use the CBES program please move the following files to your work directory:
1) all python files in \src
2) tfile in \Input_files
3) create, or use [ see \Input_file], an input file for your material

********************
Execution of Program
********************

python CBES.py tfile 


************
Results
************
All outputs of this program will print to a file or displayed on the terminal

Logfile - whose name is choosen in the tfile 
o.      - contains all output thermoelectric properties

************
Installation
************

The package can be installed using `pip <https://pypi.python.org/pypi/pip>`_

.. code-block:: bash

   pip install ****

You can also install the most recent version from the repository:

.. code-block:: bash

   pip install ****


******
Citing
******
For anyone who uses this program, please cite:

*****************
Version updates
*****************
0.0.0 - Calculation of the coupled boltzmann equations for electrons and phonons 
	02/07/17 - Added run mode for constant chemical potential and minor bug fixes 

