C
C*    NAMELIST NAMIO - I/O PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/9/94
C
#ifdef DOC
C
C     NAME      TYPE                  MEANING
C     ----      ----                  -------
C     LBUFERIO    L    BUFFER IN/OUT SWITCH
C     LIEEEOUT    L    OUTPUT IEEE CONVERSION
C     LIEEEIN     L    INPUT IEEE CONVERSION
C     LOBUFSIN    L    OUTPUT BUFR REPS. TO BE WRITTEN ONE BY ONE
C     LOCMASIN    L    OUTPUT CMA REPS. TO BE WRITTEN ONE BY ONE
C     lnewcmaio   L    Use the CMA I/O-library
C     lnewbufrio  L    Use the BUFR I/O-library (not available yet)
C     lsyncwrite  L    Synchronize large block CMA & BUFR I/O-write between PEs
C     lsyncread   L    Synchronize large block CMA & BUFR I/O-read between PEs
C     nsynclim    I    Synchronize I/O if block size > nsynclim
C
#endif
                             NAMELIST/NAMIO/
     L LBUFERIO,LIEEEIN ,LIEEEOUT,
     L LOBUFSIN,LOCMASIN,
     L lnewcmaio, lnewbufrio, lsyncwrite, lsyncread,
     I nsynclim

C
C-----------------------------------------------------------------------
C
