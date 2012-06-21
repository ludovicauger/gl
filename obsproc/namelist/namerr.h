
!*    NAMELIST NAMERR  - ERRORS PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     LERRTHI     L      ERRORS FOR THICKNESSES TO BE ASSIGNED
!     LERRPWC     L      ERRORS FOR PWC TO BE ASSIGNED
!     LHEAREAD    L      HEIGHT ERROR AREA DEPENDENT SWITCH
!     LRHERRMO    L      REL. HUM. OBS. ERROR MODELED SWITCH
!     LPERERCO    L      PERSISTENCE ERROR EVALUATIN VIA IFS COMMON
!                        ROUTINES SWITCH
!     LFINERCO    L      FINAL OBS. ERROR EVALUATIN VIA IFS COMMON
!                        ROUTINES SWITCH
!     ERR_PAOB    R      ERROR FOR PAOB                 

#endif
NAMELIST/NAMERR/&
&LERRTHI ,LERRPWC ,LHEAREAD,LRHERRMO,LPERERCO,LFINERCO,ERR_PAOB

!-----------------------------------------------------------------------


