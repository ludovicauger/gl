
!*    NAMELIST NAMLVLY  - LEVEL/LAYER PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     LOBTHLAY    L      OBSERVED/PREDEFINED THICKNESS LAYERS
!     LOBPWLAY    L      OBSERVED/PREDEFINED PWC LAYERS

!     NOTHLAY     I      ACTUAL NO. OF THICKNESS LAYERS
!     NOPWLAY     I      ACTUAL NO. OF PWC LAYERS
!     TTHLAY      R      THICKNESS LAYERS TOP PRESSURS
!     BTHLAY      R      THICKNESS LAYERS BOTTOM PRESSURS
!     TPWLAY      R      PWC LAYERS TOP PRESSURS
!     BPWLAY      R      PWC LAYERS BOTTOM PRESSURS

#endif
NAMELIST/NAMLVLY/&
&LOBTHLAY,LOBPWLAY &

&,NOTHLAY ,TTHLAY  ,BTHLAY &
&,NOPWLAY ,TPWLAY  ,BPWLAY

!-----------------------------------------------------------------------


