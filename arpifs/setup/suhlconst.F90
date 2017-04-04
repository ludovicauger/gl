! Library:phys $Id: suhlconst.F90 10309 2012-02-16 09:41:18Z uandrae $

!options xopt(noeval)
SUBROUTINE SUHLCONST(YDPHY0,KULOUT,KMYPE)

!**** *suhlconst*   - Initialize yhlconst

!     Purpose.
!     --------
!        Initialize yhlconst which contains a group of basic 
!        constants for the HIRLAM physical parameterizations.

!**   Interface.
!     ----------
!        *call* *suhlconst(kulout)

!        Explicit arguments :
!        --------------------
!        kulout : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        yhlconst

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation HIRLAM

!     Author.
!     -------
!        B.H. Sass, (Danish Meteorological Institute).

!     Modifications.
!     --------------
!     HIRLAM version : September 2006 
!     A.Bogatchev : 26-Oct-2007 removing of severe breaks of coding rools


USE PARKIND1  ,ONLY : JPIM    ,JPRB

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOETHF ,      ONLY : RHOH2O
USE YOMCST ,      ONLY : RPI,   RLVTT,    RD,       RCPD,    &
     &                   RCPV,   RMV,      RMD,      RG,     &
     &                   RTT,    RLSTT,    RI0,              &
     &                   RSIGMA, RA,       ROMEGA 
USE YOMPHY0,      ONLY : TPHY0

USE YHLCONST    , ONLY : PI,     LATVAP,   RAIR,     CPAIR,  &
     &                   CCPQ,   EPSILO,   GRAVIT,   TMELT,  &
     &                   LATICE, RHOWATER, SOLAR,    STEBOL, &
     &                   CARMAN, REARTH,   OMEGA,    CPV

IMPLICIT NONE

TYPE(TPHY0)       ,INTENT(INOUT) :: YDPHY0
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT
INTEGER(KIND=JPIM),INTENT(IN)    :: KMYPE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------
!*       1.    Set default values.
!              -------------------

!        1.1 Set implicit default values

  IF (LHOOK) CALL DR_HOOK('suhlconst',0,ZHOOK_HANDLE)
ASSOCIATE(VKARMN=>YDPHY0%VKARMN)
  PI       = RPI
  LATVAP   = RLVTT
  RAIR     = RD
  CPV      = RCPV
  CPAIR    = RCPD
  CCPQ     = (RCPV / RCPD ) -1._JPRB
  EPSILO   = ( RMV / RMD )
  GRAVIT   = RG
  TMELT    = RTT
  LATICE   = RLSTT - RLVTT
  RHOWATER = RHOH2O
  SOLAR    = RI0
  STEBOL   = RSIGMA
  CARMAN   = VKARMN
  REARTH   = RA
  OMEGA    = ROMEGA

!     ------------------------------------------------------------------
!*       2.    Modify default values.
!              ----------------------
!        (name list reading not yet active) 
!     ------------------------------------------------------------------
!*       3.    Print final values.
!              -------------------
IF( KMYPE == 0 ) THEN 
  WRITE(UNIT=KULOUT,FMT='('' MODULE yhlconst initialized '')')
  WRITE(UNIT=KULOUT,FMT='('' PI= '',E10.4,'' LATVAP = '',E10.4&
 & ,'' RAIR = '',E10.4,'' CPAIR = '',E10.4,'' CCPQ = '',E10.4&
 & ,'' EPSILO = '',E10.4,'' GRAVIT = '',E10.4,'' TMELT = '',E10.4&
 & ,'' LATICE = '',E10.4&
 & ,'' RHOWATER = '',E10.4,'' SOLAR = '',E10.4,'' STEBOL = '',E10.4&
 & ,'' CARMAN = '',E10.4,'' REARTH = '',E10.4&
 & ,'' OMEGA = '',E10.4 , '' CPV = '',E10.4&
 & )')&
 & PI,LATVAP,RAIR,CPAIR,CCPQ,EPSILO,GRAVIT,TMELT,&
 & LATICE,RHOWATER,SOLAR,STEBOL,CARMAN,REARTH,OMEGA,CPV
ENDIF 

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('suhlconst',1,ZHOOK_HANDLE)
END SUBROUTINE SUHLCONST
