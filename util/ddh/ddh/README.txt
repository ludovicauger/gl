Questions: Mailto: Jean-Marcel.Piriou@meteo.fr

The install process is done while running the "install" script.

1.  This script uses the "uname -a" command to recognize the architecture of the
current machine. So first type "uname -a" on the command line. Then check whether
this is an already known type in the script install. If yes, and if the compiler
option  fits your needs, no change needs to be done. Else case, you will have to
add an item in the "if then else" statement, to give your compiler options.

2.  The  LFA  software (which reads/writes autodocumented unformatted sequential
files)  should  be  available  and  compiled  on  your  machine. If yes, put the
location of the ".a" file in the variable LIBLFA8.

3. If you need to create the executable to convert LFI DDH files to LFA files on
the  current  machine, the LFI software (which reads/writes direct access files)
should  be  available  and compiled on your machine. If yes, put the location of
the ".a" file in the variable LIBLFI. If you don't need to create the executable
to  convert  LFI  DDH files to LFA files, just forget about the variable LIBLFI.
The  makefile  utility  will generate an error as running the install script, as
the  converter executable cannot be produced, but all other relevant executables
will have been produced at that stage.

Final step: type on command line

"install clean"

and then

"install all"
