#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Setup file for CBES package
"""
from setuptools import setup, find_packages

# Change these settings according to your needs
MAIN_PACKAGE = "CBES"
DESCRIPTION = "Python package for the calculation of the transport properties"\
               " in systems with electron-phonon coupling."
LICENSE = ""
URL = ""
DOWNLOAD_URL=''
AUTHOR = "Nicholas Pike"
EMAIL = "Nicholas.pike@ulg.ac.be"
VERSION = '0.0.00'
KEYWORDS = ['transport','properties']


CLASSIFIERS = ['Development Status :: 0 - Alpha',
               'Environment :: Console',
               'Intended Audience :: Science/Research',
               'License ::',
               'Natural Language :: English',
               'Programming Language :: Python',
               'Programming Language :: Python :: 2',
               'Programming Language :: Python :: 3',
               'Topic :: Scientific/Engineering :: Chemistry',
               'Topic :: Scientific/Engineering :: Physics']

def readme():
    '''Return the contents of the README.txt file.'''
    with open('README.txt') as freadme:
        return freadme.read()

def setup_package():

    setup(name=MAIN_PACKAGE,
          version=VERSION,
          url=URL,
          download_url=DOWNLOAD_URL,
          description=DESCRIPTION,
          author=AUTHOR,
          author_email=EMAIL,
          include_package_data=True,
          keywords=KEYWORDS,
          license=LICENSE,
          long_description=readme(),
          classifiers=CLASSIFIERS,
          packages=find_packages(exclude=['tests', 'tests.*']),
         )

if __name__ == "__main__":
    setup_package()
