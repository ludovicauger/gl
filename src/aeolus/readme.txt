Manual compilation and testing is at the moment as follows:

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

See also the example file: Scripts/install.txt

------------------------------------------------------------------------------
on ecgate and on linux systems for which the ee_cfi_software is not installed:
------------------------------------------------------------------------------

==>to compile execute
   ./Set_Makeoptions
   ./use_simple_xml
   make -f Makefile.aeolus
   cd main
   make -f Makefile.aeolus
==>to test execute
   make test
   (when finished, the test results should be available
    in the file ./Test/testresults.accumulated)
   (expect the tests in the ee_cfi_wrapper_module to be skipped in this case!)

See also the example file: Scripts/install.txt

------------------------------------------------------------------------------
Alternatively, you can ofcourse use the provided build scrips which can be
found in the Scrips directory. Usage of them is pretty straight forward,
see build_L2BP.EXAMPLE.sc, build_L2BP.KNMI.sc or build_L2BP_NEC_example.sc 
for examples of how build_L2BP.sc can be used.

For more details on installation and testing, see the release notes
and the user manual, provided which each delivery.
------------------------------------------------------------------------------
