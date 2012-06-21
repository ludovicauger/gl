C
C*    NAMELIST NACOBS - RUN OBSERVATION CONTROL PARAMETERS FOR CANARI
C
#ifdef DOC
C
C     NAME                 MEANING                         DEFAULT
C     ----                 -------                         -------
C
C     OBNLAT  NORTHERN BOUNDARY OF OBSERVATION AREA         90.
C     OBSLAT  SOUTHERN BOUNDARY OF OBSERVATION AREA        -90.
C     OBWLON  WESTERN BOUNDARY OF OBSERVATION AREA        -180.
C     OBELON  EASTERN BOUNDARY OF OBSERVATION AREA         180.
C
#endif
      NAMELIST/NACOBS/
     S OBNLAT  ,OBSLAT  ,OBWLON  ,OBELON
C
C     ------------------------------------------------------------------
C
