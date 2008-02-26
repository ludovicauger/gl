Compilation and testing is at the moment as follows:

------------------------------------------------------------------------------
on Linux systems with ee_cfi_software installed:
------------------------------------------------------------------------------

==> cd to the L2BP root directory
==>install link to ee_cfi_software
   make a symlink from ./ee_cfi_software to whereever it is installed
   (look at the ee_cfi_software.install.script to see how I did it)
==>to compile execute
   ./use_ee_cfi_software
   ./Set_Makeoptions
   make
==>to test execute
   make test
   (when finished, the test results should be available
    in the file ./Test/testresults.accumulated)   

------------------------------------------------------------------------------
on ecgate and on linux systems for which the ee_cfi_software is not installed:
------------------------------------------------------------------------------

==>to compile execute
   ./Set_Makeoptions
   ./use_simple_xml
   make -f Makefile.aeolus
   (this gives an error when it enters the ee_cfi_wrapper_module directory!)
   cd main
   make -f Makefile.aeolus
==>to test execute
   make test
   (when finished, the test results should be available
    in the file ./Test/testresults.accumulated)
   (expect the test in the ee_cfi_wrapper_module to fail in this case!)

------------------------------------------------------------------------------
