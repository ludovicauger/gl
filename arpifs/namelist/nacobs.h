!
!*    NAMELIST NACOBS - RUN OBSERVATION CONTROL PARAMETERS FOR CANARI
!
#ifdef DOC
!
!     NAME                 MEANING                         DEFAULT
!     ----                 -------                         -------
!
!     OBNLAT  NORTHERN BOUNDARY OF OBSERVATION AREA         90.
!     OBSLAT  SOUTHERN BOUNDARY OF OBSERVATION AREA        -90.
!     OBWLON  WESTERN BOUNDARY OF OBSERVATION AREA        -180.
!     OBELON  EASTERN BOUNDARY OF OBSERVATION AREA         180.
!
#endif
      NAMELIST/NACOBS/
     & OBNLAT  ,OBSLAT  ,OBWLON  ,OBELON
!
!     ------------------------------------------------------------------
!
