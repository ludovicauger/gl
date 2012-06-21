C
C*    NAMELIST NAMERR  - ERRORS PARAMETERS
C
C        D. VASILJEVIC   ECMWF     15/9/94
C
#ifdef DOC
C
C     NAME      TYPE                  MEANING
C     ----      ----                  -------
C     LERRTHI     L      ERRORS FOR THICKNESSES TO BE ASSIGNED
C     LERRPWC     L      ERRORS FOR PWC TO BE ASSIGNED
C     LHEAREAD    L      HEIGHT ERROR AREA DEPENDENT SWITCH
C     LRHERRMO    L      REL. HUM. OBS. ERROR MODELED SWITCH
C     LPERERCO    L      PERSISTENCE ERROR EVALUATIN VIA IFS COMMON
C                        ROUTINES SWITCH
C     LFINERCO    L      FINAL OBS. ERROR EVALUATIN VIA IFS COMMON
C                        ROUTINES SWITCH
C
#endif
                             NAMELIST/NAMERR/
     1 LERRTHI ,LERRPWC ,LHEAREAD,LRHERRMO,LPERERCO,LFINERCO
C
C-----------------------------------------------------------------------
C
