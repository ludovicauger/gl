C
C*    NAMELIST NAMSIM - SIM. OBS. PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/9/94
C
#ifdef DOC
C
C     NAME      TYPE                  MEANING
C     ----      ----                  -------
C     LSIMULF     L       SIM. OBS. FILE SWITCH
C     LISIMMER    L       INPUT SIM. OBS. MEMORY RESIDENT
C
C     NMXGISML    I       MAX. LEN. OF GLOBAL INTEGER SIM. ARRAY
C     NMXGRSML    I       MAX. LEN. OF GLOBAL REAL SIM. ARRAY
C     NMXSRL      I       MAX. LEN. OF SIM. REPORT
C
C
#endif
                             NAMELIST/NAMSIM/
     L LSIMULF ,LISIMMER,
C
     1 NMXGISML,NMXGRSML,NMXSRL
C
C-----------------------------------------------------------------------
C
