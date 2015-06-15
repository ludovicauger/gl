! Library:phys $Id: hlcldiag.F90 13578 2014-11-11 14:35:04Z uandrae $

!OPTIONS XOPT(NOEVAL)
SUBROUTINE HLCLDIAG ( KHOR    , KLEV  , KSTART , KSTOP, PT    ,  &
    &                 PQ      , PCW   , PF     , PDPF , PHYBF ,  &
    &                 LDCW    , LDCOV , LDCI   ,                 &
!   -- IN-/OUTPUT --
    &                 ptotcov , pcice ,                          &
!   -- OUTPUT --
    &                 pclq    )

!     Purpose:
!     --------
!     *HLCLDIAG* :  Provides cloud information to the radiation scheme.

!     Interface:
!     ----------
!     variable        type         content
!     ========        ====         =======
!     khor            input        Number of horizontal grid points pro-
!                                  cessed at a time.
!     klev            input        Number of vertical levels
!     kstart          input        Starting index for horizontal loops
!     kstop           input        Ending index for horizontal loops
!     pt              input        Layer temperature (K)
!     pq              input        Layer specific humidity (kg/kg)
!     pcw             input        Layer specific cloud cond. (lq+ice). (kg/kg)
!     pf              input        Pressure (Pa) at model full levels.
!     pdpf            input        Pressure difference between model
!                                  half levels.
!     ldcw            input        Switch for cloud water availabilty
!     ldcov           input        Switch for total cloud cover availabilty
!     ldci            input        Switch for cloud ice availabilty
!     phybf           input        Hybrid levels (full)
!     ----------------------------------------------------------------
!     ptotcov         in-/output   Fractional cloud cover for each
!                                  model layer
!     pcice           in-/output   Layer specific cloud ice.(kg/kg)
!     pclq            output       Layer specific cloud water (liquid).(kg/kg)
!     ----------------------------------------------------------------
!     zcsusa(1:klev)      work Constant array involved in estimating
!                         layer integrated cloud water, when cloud water is not
!                         an explicit forecast variable.

!     Externals:
!     ----------

!     Modules YHLCONST, YHLCOND

!     Method:
!     -------
!     This subroutine combines the routine CLOUD.f and
!     cloud diagnostics from RADIA.f  

!       I) If combined cloud condensate is available (ldcw = .TRUE.)
!      ---> Split it into liquid and ice by using probability
!           for ice (from YHLCOND) or use cloud ice (ldci = .TRUE.)
!      II) Cloud condensate unavailable (ldcw = .FALSE.).
!      ---> Diagnose cloud condenstate by using pq.
!      ---> Split it in liquid and ice parts (see II).
!      III)If ptotcov not available from condensation (ldcov = .FALSE.) 
!      ---> Diagnose the total cloud cover (former CLOUD.f).


!     Reference:
!     ----------

!     Author:
!     -------

!     Modifications:
!     --------------
!     04-Oct-2005    S.Niemela, FMI   Original version for HIRLAM and
!                                     ARPEGE/IFS/ALADIN
!     19-Oct-2005    S.Niemela        ldcov added as input parameter.
!     10-Sep-2006    L.Rontu, FMI     allow for input cloud ice
!     End modifications
!     --------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST   , ONLY :  RV       ,RGAMD    ,RCPV     ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RETV     ,RCW      ,RALPD    ,RBETD
USE YHLCONST  ,ONLY : EPSILO

IMPLICIT NONE

! INPUT AND OUTPUT VARIABLES
INTEGER(KIND=JPIM), INTENT(IN)    :: KHOR
INTEGER(KIND=JPIM), INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTART
INTEGER(KIND=JPIM), INTENT(IN)    :: KSTOP

REAL(KIND=JPRB),    INTENT(IN)    :: PT(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PQ(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PCW(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PF(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PDPF(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(IN)    :: PHYBF(KLEV)

LOGICAL,            INTENT(IN)    :: LDCW
LOGICAL,            INTENT(IN)    :: LDCI
LOGICAL,            INTENT(IN)    :: LDCOV

REAL(KIND=JPRB),    INTENT(INOUT) :: PTOTCOV(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(OUT)   :: PCLQ(KHOR,KLEV)
REAL(KIND=JPRB),    INTENT(OUT)   :: PCICE(KHOR,KLEV)

! OTHER VARIABLES
INTEGER(KIND=JPIM) :: JK, JL

REAL(KIND=JPRB)    :: ZFICE
REAL(KIND=JPRB)    :: ZCSUSA
REAL(KIND=JPRB)    :: ZCW1(KHOR,KLEV)
REAL(KIND=JPRB)    :: ZQ(KHOR,KLEV)

REAL(KIND=JPRB)    :: ZCONS,ZACRIT,ZRELH,ZRELHC,ZRELHI,ZCL

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "fcttrm.func.h"

! -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HLCLDIAG',0,ZHOOK_HANDLE)

! ------------------------------
! definition of local constants.
! ------------------------------
ZACRIT=1._JPRB
ZCONS=EPSILO*ZACRIT
ZRELHC=0.9_JPRB
ZRELHI=1._JPRB/(1._JPRB-ZRELHC)

! Initialize output arrays
DO JK=1,KLEV
  DO JL=KSTART,KSTOP
    PCLQ(JL,JK)    = 0.0_JPRB
!   -----------------------------------------------------------------
!   Security check for negative humidity 
!   -----------------------------------------------------------------
    ZQ(JL,JK)=MAX(PQ(JL,JK),0._JPRB)
  ENDDO
ENDDO


IF ( LDCW ) THEN

  DO JK=1,KLEV
    DO JL=KSTART,KSTOP
      ZCW1(JL,JK) = PCW(JL,JK)
    ENDDO
  ENDDO

ELSE ! .NOT.ldcw

!     -----------------------------------------------------------------
!     Security check for negative humidity.
!     -----------------------------------------------------------------
  DO JK=1,KLEV
    DO JL=KSTART,KSTOP
      ZQ(JL,JK)=MAX(PQ(JL,JK),0._JPRB)
    ENDDO
  ENDDO

  DO JK=1,KLEV
!   -----------------------------------------------------
!   Constant array "zcsusa(jk)" involved in estimating
!   layer integrated cloud water, when cloud water is not
!   an explicit forecast variable.
!   -----------------------------------------------------
    ZCSUSA = 0.10_JPRB -0.05_JPRB*PHYBF(JK)

    DO JL=KSTART,KSTOP
      ZCW1(JL,JK) = ZCSUSA * ZQ(JL,JK)
    ENDDO

  ENDDO

ENDIF 

! Split the cloud condensate to liquid and ice.
IF (.NOT.LDCI) THEN

  DO JK=1,KLEV
    DO JL=KSTART,KSTOP
!simple linear formula from 0...-40 for KFRK and others without ice
       ZFICE = MAX(0._JPRB,MIN((269.16_JPRB-PT(JL,JK))*0.03125_JPRB,1.0_JPRB))
       PCICE(JL,JK) = ZFICE*ZCW1(JL,JK)
       PCLQ(JL,JK)  = (1.0_JPRB-ZFICE)*ZCW1(JL,JK)
    ENDDO
  ENDDO
    
ELSE
! input zcw1 is liquid water if ldci=true

DO JK=1,KLEV
  DO JL=KSTART,KSTOP
     PCLQ(JL,JK)= ZCW1(JL,JK)
  ENDDO
ENDDO

ENDIF ! cloud ice and liquid split 

IF (.NOT.LDCOV) THEN
  DO JK=1,KLEV
    DO JL=KSTART,KSTOP
!       ------------------------------------------------------
!       determination of cloud cover 'ptotcov(jl,jk)'.
!       ------------------------------------------------------
!       zrelh=relative humidity/zacrit= "effective" relative humidity

!       zrelh = zq(jl,jk)*pf(jl,jk)/(esat(pt(jl,jk))*zcons)
        ZRELH = ZQ(JL,JK)*PF(JL,JK)/(FOEW(PT(JL,JK),0._JPRB)*ZCONS)
        ZCL = ( ZRELH-ZRELHC ) * ZRELHI

!       note that ptotcov(jl,1)=0., since pf(jl,1)=0. => zrelh=0.

        PTOTCOV(JL,JK)=(MIN(MAX(ZCL,0._JPRB),1._JPRB))**2
    ENDDO
  ENDDO
ENDIF
DO JK=1,KLEV
  DO JL=KSTART,KSTOP
     IF ((PCLQ(JL,JK)+PCICE(JL,JK)) < 1.0E-08_JPRB) THEN
        PTOTCOV(JL,JK) = 1.0E-04_JPRB
     ENDIF
     IF (PTOTCOV(JL,JK) <  1.0E-03_JPRB) THEN
        PCLQ(JL,JK) = 1.0E-09_JPRB
        PCICE(JL,JK) = 1.0E-09_JPRB
     ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('HLCLDIAG',1,ZHOOK_HANDLE)

END SUBROUTINE HLCLDIAG
