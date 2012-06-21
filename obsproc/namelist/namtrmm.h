
!*    NAMELIST NAMTRMM - TRMM PARAMETERS

!        E. GERARD       ECMWF     12/05/1999

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NMXTMLI     I       MAX NUMBER OF TRMM  LINES IN 1 ORBIT
!     NMXTMEL     I       MAX NUMBER OF ELEMENTS IN 1 SCAN

!     NTRMMSKI    I       NUMBER OF POINTS TO SKIP ALONG/ACROSS SCAN

!     LTRMMTHI    L       TRMM THINNING SWITCH

#endif
NAMELIST/NAMTRMM/&
&NMXTMLI ,NMXTMEL &

&,NTRMMSKI &

&,LTRMMTHI

!-----------------------------------------------------------------------


