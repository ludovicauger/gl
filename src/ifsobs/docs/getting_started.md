Getting started
===============

Installation instructions
-------------------------

     git clone ssh://git@software.ecmwf.int:7999/ifs/ifsobs.git  # or wherever the source repo is kept
     ksh source config.sh  # Set up the module environment
     mkdir build
     cd build
     ecbuild ..
     make -j8
     make check
     make install


Using ifsobs within an application
----------------------------------

Use the ifsobs modules for each class you need. For example:

   
     program main
       use dbase_view_mod
       use dbase_factory_mod
      
       implicit none
      
       !...
        
     end program

 
You must then compile and link against the ifsobs library (as well as any other libraries used within your ifsobs installation) as follows:

     source use_ifsobs.sh
     gfortran $IFSOBS_INCLUDE $IFSOBS_LIB main.F90


[Next: Examples](./examples.md)

