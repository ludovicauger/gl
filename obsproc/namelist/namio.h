C
C*    NAMELIST NAMIO - I/O PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/9/94
C
#ifdef DOC
C
C     NAME      TYPE                  MEANING
C     ----      ----                  -------
C     LBUFERIO    L       BUFFER IN/OUT SWITCH
C     LIEEEOUT    L       OUTPUT IEEE CONVERSION
C     LIEEEIN     L       INPUT IEEE CONVERSION
C     LOBUFSIN    L       OUTPUT BUFR REPS. TO BE WRITTEN ONE BY ONE
C     LOCMASIN    L       OUTPUT CMA REPS. TO BE WRITTEN ONE BY ONE
C
#endif
                             NAMELIST/NAMIO/
     L LBUFERIO,LIEEEIN ,LIEEEOUT,
     L LOBUFSIN,LOCMASIN
C
C-----------------------------------------------------------------------
C
