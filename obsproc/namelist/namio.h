
!*    NAMELIST NAMIO - I/O PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     LBUFERIO    L    BUFFER IN/OUT SWITCH
!     LIEEEOUT    L    OUTPUT IEEE CONVERSION
!     LIEEEIN     L    INPUT IEEE CONVERSION
!     LOBUFSIN    L    OUTPUT BUFR REPS. TO BE WRITTEN ONE BY ONE
!     LOCMASIN    L    OUTPUT CMA REPS. TO BE WRITTEN ONE BY ONE
!     lnewcmaio   L    Use the CMA I/O-library
!     lnewbufrio  L    Use the BUFR I/O-library (not available yet)
!     lsyncwrite  L    Synchronize large block CMA & BUFR I/O-write between PEs
!     lsyncread   L    Synchronize large block CMA & BUFR I/O-read between PEs
!     nsynclim    I    Synchronize I/O if block size > nsynclim

#endif
NAMELIST/NAMIO/&
&LBUFERIO,LIEEEIN ,LIEEEOUT,&
&LOBUFSIN,LOCMASIN,&
&lnewcmaio, lnewbufrio, lsyncwrite, lsyncread,&
&nsynclim


!-----------------------------------------------------------------------


