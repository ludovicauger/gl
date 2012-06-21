C
C*    NAMELIST NAMLVLY  - LEVEL/LAYER PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/9/94
C
#ifdef DOC
C
C     NAME      TYPE                  MEANING
C     ----      ----                  -------
C     LOBTHLAY    L      OBSERVED/PREDEFINED THICKNESS LAYERS
C     LOBPWLAY    L      OBSERVED/PREDEFINED PWC LAYERS
C
C     NOTHLAY     I      ACTUAL NO. OF THICKNESS LAYERS
C     NOPWLAY     I      ACTUAL NO. OF PWC LAYERS
C     TTHLAY      R      THICKNESS LAYERS TOP PRESSURS
C     BTHLAY      R      THICKNESS LAYERS BOTTOM PRESSURS
C     TPWLAY      R      PWC LAYERS TOP PRESSURS
C     BPWLAY      R      PWC LAYERS BOTTOM PRESSURS
C
#endif
                             NAMELIST/NAMLVLY/
     1 LOBTHLAY,LOBPWLAY
C
     1,NOTHLAY ,TTHLAY  ,BTHLAY
     2,NOPWLAY ,TPWLAY  ,BPWLAY
C
C-----------------------------------------------------------------------
C
