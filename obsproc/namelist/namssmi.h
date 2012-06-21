C
C*    NAMELIST NAMSSMI - SSMI PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/9/94
C
#ifdef DOC
C
C     NAME      TYPE                  MEANING
C     ----      ----                  -------
C     NMXSMLI     I       MAX NUMBER OF SSM/I LINES IN 1 ORBIT
C     NMXSMEL     I       MAX NUMBER OF ELEMENTS IN 1 SCAN
C
C     NSSMISKI    I       NUMBER OF POINTS TO SKIP ALONG/ACROSS SCAN
C
C     LSSMITHI    L       SSMI THINNING SWITCH
C
#endif
                             NAMELIST/NAMSSMI/
     1 NMXSMLI ,NMXSMEL
C
     1,NSSMISKI
C
     1,LSSMITHI
C
C-----------------------------------------------------------------------
C
