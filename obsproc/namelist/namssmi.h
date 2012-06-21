
!*    NAMELIST NAMSSMI - SSMI PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     NMXSMLI     I       MAX NUMBER OF SSM/I LINES IN 1 ORBIT
!     NMXSMEL     I       MAX NUMBER OF ELEMENTS IN 1 SCAN

!     NSSMISKI    I       NUMBER OF POINTS TO SKIP ALONG/ACROSS SCAN

!     LSSMITHI    L       SSMI THINNING SWITCH

#endif
NAMELIST/NAMSSMI/&
&NMXSMLI ,NMXSMEL &

&,NSSMISKI &

&,LSSMITHI

!-----------------------------------------------------------------------


