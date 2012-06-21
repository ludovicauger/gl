SUBROUTINE GPGRPTL(KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH,&
 & PRT5  ,PRT5L  ,PRT5M ,PRE5L ,PRE5M,&
 & PRPRE5,PRPREF5,PRPP5  ,PLNPR5,PALPH5,&
 & POROGL,POROGM,&
 & PRT   ,PRTL   ,PRTM  ,PREL  ,PREM,&
 & PRPRE ,PRPREF ,PRPP  ,PLNPR ,PALPH,&
 & PSGRTL,PSGRTM,&
 & CDLOCK)   

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *GPGRPTL* - Computation of the pressure force

!     Purpose.
!     --------
!               Computation of the pressure force

!**   Interface.
!     ----------
!        *CALL* *GPGRPTL(...

!        Explicit arguments :
!        --------------------
!     KPROMA                 :  horizontal dimension
!     KSTART                 :  start of the packet
!     KPROF                  :  working length
!     KFLEV                  :  number of levels
!     PVC            (KFLEV) :  VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     PVBH         (0:KFLEV) :  VB
!     PRT   (KPROMA,  KFLEV) :  R(air)*temperature
!     PRTL  (KPROMA,  KFLEV) :  zonal component of GRAD(RT)
!     PRTM  (KPROMA,  KFLEV) :  meridional component of GRAD(RT)
!     PREL  (KPROMA)         :  zonal gradient of surface pressure
!     PREM  (KPROMA)         :  meridional gradient of surface pressure
!     PRPRE (KPROMA   KFLEV) :  1./ Pl
!     PRPP  (KPROMA   KFLEV) :  1./ Pl.Pl-1
!     PLNPR (KPROMA   KFLEV) :  Log of Pl/Pl-1
!     PALPH (KPROMA   KFLEV) :  alpha l
!     POROGL(KPROMA)         :  zonal gradient of orography
!     POROGM(KPROMA)         :  meridional gradient of orography
!     PSGRTL(KPROMA,  KFLEV) :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV) :  meridional comp. of pressure gradient force
!     PRPREF(KPROMA   KFLEV) :  1./ P(full levels)

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Local variables :
!     -----------------

!          ZGPHL(KFLEV)     : GRAD(PHI) zonal component
!          ZGPHM(KFLEV)     : GRAD(PHI) meridional component

!     Reference.
!     ----------
!        See  documentation Arpege ALGORITHME CHAPITRE 6 paragraphe 6

!     Author.
!     -------
!        Florence Rabier

!     Modifications.
!     --------------
!        Original : 91-11-01
!        Modification: 92-04-10 loop indexes
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!        Modified : 99-08-24 by C. Temperton: add PSGRT5L, PSGRT5M.
!        Modified : 2000-11  by A. Untch: vertical finite elements
!        Modified : 02-07-09 by C. Fischer: remove PSGRT5L, PSGRT5M.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE YOMGEM   , ONLY : VDELB,  VBF,  VRDETAH
USE YOMCVER  , ONLY : LVERTFE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVC(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVBH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE5M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPRE5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPREF5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPRE(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPREF(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,KFLEV) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
! * INPUT-TEST
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZGPHL(KPROMA,0:KFLEV), ZGPHM(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZGPH5L(KPROMA,0:KFLEV), ZGPH5M(KPROMA,0:KFLEV)
REAL(KIND=JPRB) :: ZINL(KPROMA,KFLEV) , ZINM(KPROMA,KFLEV)
REAL(KIND=JPRB) :: ZIN5L(KPROMA,KFLEV), ZIN5M(KPROMA,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZGT, ZGT5, ZRDELP, ZRDELP5, ZRT, ZRT5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GPGRPTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GPGRPTL') CALL ABOR1('GPGRPTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    SUM FOR GRAD(PHI)
!              -----------------

IF(NDLNPR == 0) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZGT5=-PRT5(JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         & *VBF(JLEV))*PRPREF5(JROF,JLEV)  
        ZGT =-PRT (JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         & *VBF(JLEV))*PRPREF5(JROF,JLEV)&
         & -PRT5(JROF,JLEV)*(           -PLNPR (JROF,JLEV)&
         & *VBF(JLEV))*PRPREF5(JROF,JLEV)&
         & -PRT5(JROF,JLEV)*(VDELB(JLEV)-PLNPR5(JROF,JLEV)&
         & *VBF(JLEV))*PRPREF (JROF,JLEV)  

        ZIN5L(JROF,JLEV)=(-PLNPR5(JROF,JLEV)*PRT5L(JROF,JLEV)&
         & +ZGT5*PRE5L(JROF))*VRDETAH(JLEV)  
        ZIN5M(JROF,JLEV)=(-PLNPR5(JROF,JLEV)*PRT5M(JROF,JLEV)&
         & +ZGT5*PRE5M(JROF))*VRDETAH(JLEV)  

        ZINL(JROF,JLEV)=( -PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)&
         & +ZGT *PRE5L(JROF)&
         & -PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)&
         & +ZGT5*PREL (JROF) )*VRDETAH(JLEV)  

        ZINM(JROF,JLEV)=( -PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)&
         & +ZGT *PRE5M(JROF)&
         & -PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)&
         & +ZGT5*PREM (JROF) )*VRDETAH(JLEV)  
      ENDDO
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZIN5L,ZGPH5L,1)
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZIN5M,ZGPH5M,1)
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZINL,ZGPHL,1)
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZINM,ZGPHM,1)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSGRTL (JROF,JLEV)=ZGPHL(JROF,JLEV-1)
        PSGRTM (JROF,JLEV)=ZGPHM(JROF,JLEV-1)
      ENDDO
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZGPHL(JROF,KFLEV)=0.0_JPRB
      ZGPHM(JROF,KFLEV)=0.0_JPRB
      ZGPH5L(JROF,KFLEV)=POROGL(JROF)
      ZGPH5M(JROF,KFLEV)=POROGM(JROF)
    ENDDO

    DO JLEV=KFLEV,2,-1
      DO JROF=KSTART,KPROF
        ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)
        ZGT = PRT5(JROF,JLEV)*PVC(JLEV)*PRPP (JROF,JLEV)&
         & +PRT (JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)  
        ZGPH5L(JROF,JLEV-1)=ZGPH5L(JROF,JLEV)&
         & +PLNPR5(JROF,JLEV)*PRT5L(JROF,JLEV)&
         & -ZGT5*PRE5L(JROF)  
        ZGPH5M(JROF,JLEV-1)=ZGPH5M(JROF,JLEV)&
         & +PLNPR5(JROF,JLEV)*PRT5M(JROF,JLEV)&
         & -ZGT5*PRE5M(JROF)  
        ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
         & +PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)&
         & +PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)&
         & -ZGT5*PREL (JROF)&
         & -ZGT *PRE5L(JROF)  
        ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
         & +PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)&
         & +PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)&
         & -ZGT5*PREM (JROF)&
         & -ZGT *PRE5M(JROF)  
      ENDDO
    ENDDO
  ENDIF

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=KFLEV,2,-1
    DO JROF=KSTART,KPROF
      ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*(1.0_JPRB+&
       & 0.5_JPRB*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))  
      ZGT = (PRT5(JROF,JLEV)*PVC(JLEV)*PRPP (JROF,JLEV)&
       & +PRT (JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV))*(1.0_JPRB+&
       & 0.5_JPRB*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))   +&
       & PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*&
       & (0.5_JPRB*PLNPR(JROF,JLEV)-PALPH(JROF,JLEV))  
      ZGPH5L(JROF,JLEV-1)=ZGPH5L(JROF,JLEV)&
       & +PLNPR5(JROF,JLEV)*PRT5L(JROF,JLEV)&
       & -ZGT5*PRE5L(JROF)  
      ZGPH5M(JROF,JLEV-1)=ZGPH5M(JROF,JLEV)&
       & +PLNPR5(JROF,JLEV)*PRT5M(JROF,JLEV)&
       & -ZGT5*PRE5M(JROF)  
      ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)&
       & +PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)&
       & +PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)&
       & -ZGT5*PREL (JROF)&
       & -ZGT *PRE5L(JROF)  
      ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)&
       & +PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)&
       & +PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)&
       & -ZGT5*PREM (JROF)&
       & -ZGT *PRE5M(JROF)  
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE GLOBAL TERM
!              ------------------------------

IF(NDLNPR == 0) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZRT5=PRT5(JROF,JLEV)*VBF(JLEV)*PRPREF5(JROF,JLEV)
        ZRT =PRT (JROF,JLEV)*VBF(JLEV)*PRPREF5(JROF,JLEV)&
         & +PRT5(JROF,JLEV)*VBF(JLEV)*PRPREF (JROF,JLEV)  

        PSGRTL(JROF,JLEV)= PSGRTL(JROF,JLEV)&
         & +ZRT *PRE5L(JROF)+ZRT5*PREL(JROF)  
        PSGRTM(JROF,JLEV)= PSGRTM(JROF,JLEV)&
         & +ZRT *PRE5M(JROF)+ZRT5*PREM(JROF)  
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZRT5= PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)
        ZRT = PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE (JROF,JLEV)&
         & +PRT (JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)  

        PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)&
         & +PALPH5(JROF,JLEV)*PRTL (JROF,JLEV)&
         & +PALPH (JROF,JLEV)*PRT5L(JROF,JLEV)&
         & +ZRT5*PREL (JROF) +ZRT*PRE5L(JROF)  
        PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)&
         & +PALPH5(JROF,JLEV)*PRTM (JROF,JLEV)&
         & +PALPH (JROF,JLEV)*PRT5M(JROF,JLEV)&
         & +ZRT5*PREM (JROF) +ZRT*PRE5M(JROF)  
      ENDDO
    ENDDO
  ENDIF

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZRDELP5 = SQRT(PRPP5(JROF,JLEV))/PLNPR5(JROF,JLEV)
      ZRDELP  = -PLNPR(JROF,JLEV)*SQRT(PRPP5(JROF,JLEV))&
       & /PLNPR5(JROF,JLEV)**2 +0.5_JPRB*PRPP(JROF,JLEV)&
       & /(SQRT(PRPP5(JROF,JLEV))*PLNPR5(JROF,JLEV))  
      ZRT5= PRT5(JROF,JLEV)*(PVBH(JLEV)+(0.5_JPRB*PLNPR5(JROF,JLEV)&
       & -PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)*PRPRE5(JROF,JLEV)  
      ZRT = (PRT5(JROF,JLEV)*PRPRE (JROF,JLEV)&
       & +PRT (JROF,JLEV)*PRPRE5(JROF,JLEV))*(PVBH(JLEV)+(0.5_JPRB*&
       & PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)+&
       & PRT5(JROF,JLEV)*PRPRE5(JROF,JLEV)*((0.5_JPRB*PLNPR(JROF,JLEV)-&
       & PALPH(JROF,JLEV))*PVC(JLEV)*ZRDELP5+(0.5_JPRB*&
       & PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP)  

      PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)&
       & +PALPH5(JROF,JLEV)*PRTL (JROF,JLEV)&
       & +PALPH (JROF,JLEV)*PRT5L(JROF,JLEV)&
       & +ZRT5*PREL (JROF) +ZRT*PRE5L(JROF)  
      PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)&
       & +PALPH5(JROF,JLEV)*PRTM (JROF,JLEV)&
       & +PALPH (JROF,JLEV)*PRT5M(JROF,JLEV)&
       & +ZRT5*PREM (JROF) +ZRT*PRE5M(JROF)  
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPGRPTL',1,ZHOOK_HANDLE)
END SUBROUTINE GPGRPTL
