C*    NAMELIST NAMSCC  - OBSERVATION SCREENING CONTROL PARAMETERS
C
C        HEIKKI JARVINEN     ECMWF     15/03/1996
C
#ifdef DOC
C
C     NAME                        MEANING
C     ----                        -------
C
C     LSCDPR    SCREENING DIAGNOSTIC PRINTOUT (DEFAULT = .FALSE.)
C               - CONTROLS THE AMOUNT OF PRINTOUT IN SCREENING RUN
C     LSCRE4D     L    OBSERVATION SCREENING IN 4D-MODE (DEFAULT .F. = 3D-MODE)
C
#endif
      NAMELIST/NAMSCC/
     1 LSCDPR   ,LSCRE4D
C
C     ------------------------------------------------------------------
C
