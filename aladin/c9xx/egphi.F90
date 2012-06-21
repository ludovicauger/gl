SUBROUTINE EGPHI  (KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH,&
 & PRT   ,PRTL  ,PRTM  ,PREL ,PREM,&
 & PRPRE ,PRPP  ,PLNPR ,PALPH,POROGL,POROGM,&
 & PGPHL ,PGPHM &
 & )  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *EGPHI* - Computation of half-level gradient of geopotential

!     Purpose.
!     --------
!               Computaion of half-level gradient of geopotential

!**   Interface.
!     ----------
!        *CALL* *GPGRP(...

!        Explicit arguments :
!        --------------------
!     KPROMA                 :  horizontal dimension
!     KSTART                 :  start of work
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
!     PGPHL (KPROMA,  KFLEV) :  zonal comp. of geop. gradient
!     PGPHM (KPROMA,  KFLEV) :  meridional comp. of geop. gradient

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Local variables :
!     -----------------

!     Reference.
!     ----------
!        See  documentation Arpege ALGORITHME CHAPITRE 6 paragraphe 6

!     Author.
!     -------
!        Florence Rabier

!     Modifications.
!     --------------
!        Original : 91-11-01
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVC(KFLEV) 
REAL(KIND=JPRB)                  :: PVBH(0:KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRT(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PREM(KPROMA) 
REAL(KIND=JPRB)                  :: PRPRE(KPROMA,KFLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRPP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPHL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPHM(KPROMA,0:KFLEV) 
INTEGER(KIND=JPIM) :: JLEV, JROF

REAL(KIND=JPRB) :: ZGT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------

IF (LHOOK) CALL DR_HOOK('EGPHI',0,ZHOOK_HANDLE)
DO JROF=KSTART,KPROF
  PGPHL(JROF,KFLEV)=POROGL(JROF)
  PGPHM(JROF,KFLEV)=POROGM(JROF)
ENDDO

IF(NDLNPR == 0) THEN

  DO JLEV=KFLEV,2,-1
    DO JROF=KSTART,KPROF
      ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)
      PGPHL(JROF,JLEV-1)= PGPHL(JROF,JLEV)&
       & +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)&
       & -ZGT*PREL(JROF)  
      PGPHM(JROF,JLEV-1)= PGPHM(JROF,JLEV)&
       & +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)&
       & -ZGT*PREM(JROF)  
    ENDDO
  ENDDO

ELSEIF(NDLNPR == 1) THEN

  DO JLEV=KFLEV,2,-1
    DO JROF=KSTART,KPROF
      ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)*(1.0_JPRB+0.5_JPRB*&
       & PLNPR(JROF,JLEV)-PALPH(JROF,JLEV))  
      PGPHL(JROF,JLEV-1)= PGPHL(JROF,JLEV)&
       & +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)&
       & -ZGT*PREL(JROF)  
      PGPHM(JROF,JLEV-1)= PGPHM(JROF,JLEV)&
       & +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)&
       & -ZGT*PREM(JROF)  
    ENDDO
  ENDDO

ENDIF

DO JROF=KSTART,KPROF
  PGPHL(JROF,0)= PGPHL(JROF,1)+PLNPR(JROF,1)*PRTL(JROF,1)
  PGPHM(JROF,0)= PGPHM(JROF,1)+PLNPR(JROF,1)*PRTM(JROF,1)
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EGPHI',1,ZHOOK_HANDLE)
END SUBROUTINE EGPHI
