      MODULE YOMNUD

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------

! LNUDG  : USE OF NUDGING TERMS

! LNUDTE : nudging switch for temperature (altitude)
! LNUDSH : nudging switch for specific humidity (altitude)
! LNUDDI : nudging switch for divergence (altitude)
! LNUDVO : nudging switch for vorticity (altitude)
! LNUDSV : nudging switch for scalar variables (altitude)
! LNUDLP : nudging switch for log(surf pressure)
! LNUDST : nudging switch for surface temperature
! LNUDSM : nudging switch for surface moisture
! LNUDRM : nudging switch for root moisture
! LNUDSD : nudging switch for snow depth

! NFNUDG : number of analysis time steps in memory
! NTNUDG : first vertical level where nudging is active

! XNUDTE : nudging coefficient for temperature (altitude)
! XNUDSH : nudging coefficient for specific humidity (altitude)
! XNUDDI : nudging coefficient for divergence (altitude)
! XNUDVO : nudging coefficient for vorticity (altitude)
! XNUDSV : nudging coefficient for scalar variables (altitude)
! XNUDLP : nudging coefficient for log(surf pressure)
! XNUDST : nudging coefficient for surface temperature
! XNUDSM : nudging coefficient for surface moisture
! XNUDRM : nudging coefficient for root moisture
! XNUDSD : nudging coefficient for snow depth


      INTEGER NFNUDG 
      INTEGER NTNUDG 
      LOGICAL LNUDG 
      LOGICAL LNUDDI 
      LOGICAL LNUDLP 
      LOGICAL LNUDRM 
      LOGICAL LNUDSD 
      LOGICAL LNUDSH 
      LOGICAL LNUDSM 
      LOGICAL LNUDST 
      LOGICAL LNUDSV 
      LOGICAL LNUDTE 
      LOGICAL LNUDVO 
      REAL XNUDDI 
      REAL XNUDLP 
      REAL XNUDRM 
      REAL XNUDSD 
      REAL XNUDSH 
      REAL XNUDSM 
      REAL XNUDST 
      REAL XNUDSV 
      REAL XNUDTE 
      REAL XNUDVO 
      END MODULE YOMNUD
