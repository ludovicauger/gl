C
C*    NAMELIST NAMOCMA - OLD CMA PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/9/94
C
#ifdef DOC
C
C     NAME      TYPE                  MEANING
C     ----      ----                  -------
C     LOCMAF      L       OLD CMA FILE
C     LIOCMMER    L       INPUT OLD CMA MEM. RESIDENT
C     LOOCMMER    L       OUTPUT OLD CMA MEM. RESIDENT
C     LOCM2NCM    L       OLD TO NEW CMA CONVERSION SWITCH
C     LNCM2OCM    L       NEW TO OLD CMA CONVERSION SWITCH
C
C
#endif
                             NAMELIST/NAMOCMA/
     L LOCMAF  ,LIOCMMER,LOOCMMER,LOCM2NCM,LNCM2OCM
C
C-----------------------------------------------------------------------
C
