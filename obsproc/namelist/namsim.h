
!*    NAMELIST NAMSIM - SIM. OBS. PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     LSIMULF     L       SIM. OBS. FILE SWITCH
!     LISIMMER    L       INPUT SIM. OBS. MEMORY RESIDENT

!     NMXGISML    I       MAX. LEN. OF GLOBAL INTEGER SIM. ARRAY
!     NMXGRSML    I       MAX. LEN. OF GLOBAL REAL SIM. ARRAY
!     NMXSRL      I       MAX. LEN. OF SIM. REPORT


#endif
NAMELIST/NAMSIM/&
&LSIMULF ,LISIMMER,&

&NMXGISML,NMXGRSML,NMXSRL

!-----------------------------------------------------------------------


