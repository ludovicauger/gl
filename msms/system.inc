if( exists $ENV{SMSFLAGDIR} )
   edit SMSFLAGDIR $ENV{SMSFLAGDIR}
else
   edit SMSFLAGDIR %SMSHOME%
endif
