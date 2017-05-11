SUBROUTINE SUEMODJK(YDSTA,YDDIMV,YDDIMF)

!**** *SUEJK*  - Initialize Jk handling, plus basic tests

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUEJK

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See purpose above

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        Bernard Chapnik *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original :    10-June-2008
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIMF  , ONLY : TDIMF
USE YOMLUN   , ONLY : NULOUT
USE YOMSTA   , ONLY : TSTA
USE YEMJK    , ONLY : ZALPHAK,&
& ALPHAKT, ALPHAKQ, ALPHAKVOR, ALPHAKDIV,&
& PRESINFJK, PRESUPJK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSTA),  INTENT(INOUT) :: YDSTA
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TDIMF) ,INTENT(INOUT) :: YDDIMF
INTEGER(KIND=JPIM) :: IL
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZNIVINF, ZNIVSUP

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEMODJK',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & STPRE=>YDSTA%STPRE, &
 & NS3D=>YDDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) ' *** SUEMODJK : SETUP Jk modulation wrt level and parameter'

!allocate zalphak
ALLOCATE(ZALPHAK(NFLEVG,NS3D))
ZALPHAK=0.0_JPRB
! !! compute model level equivalent of presinfjk and presupjk

! !! ABOVE LEVEL 1
IF (PRESINFJK <= STPRE(1)) ZNIVINF=1.0_JPRB
IF (PRESUPJK <= STPRE(1)) ZNIVSUP=1.0_JPRB

! !! BETWEEN HEAVEN AND EARTH
DO IL=1,NFLEVG-1
IF (PRESINFJK>STPRE(IL) .AND. PRESINFJK<=STPRE(IL+1))&
 & ZNIVINF=REAL(IL)+(PRESINFJK-STPRE(IL))/(STPRE(IL+1)-STPRE(IL))
IF (PRESUPJK>STPRE(IL) .AND. PRESUPJK<=STPRE(IL+1))&
 & ZNIVSUP=REAL(IL)+(PRESUPJK-STPRE(IL))/(STPRE(IL+1)-STPRE(IL))
ENDDO

! !! IN THE DEPTH OF TARTARUS
IF (PRESINFJK >= STPRE(NFLEVG)) ZNIVINF=NFLEVG
IF (PRESUPJK >= STPRE(NFLEVG)) ZNIVSUP=NFLEVG

WRITE(NULOUT,*) 'znivinf znivsup',ZNIVINF, ZNIVSUP
CALL FLUSH(NULOUT)
!! FILL ZALPHAK ARRAY
!!WITH RESPECT TO MODEL LEVEL
DO IL=NFLEVG,1,-1
  IF (IL >= ZNIVINF) ZALPHAK(IL,:)=0.0_JPRB
  IF (IL < ZNIVINF .AND. IL > ZNIVSUP) ZALPHAK(IL,:)=REAL(ZNIVINF - IL)/REAL(ZNIVINF-ZNIVSUP)
  IF (IL <= ZNIVSUP) ZALPHAK(IL,:)=1.0_JPRB
ENDDO
!! WITH RESPECT TO PARAMETER
ZALPHAK(:,1)=ALPHAKVOR*ZALPHAK(:,1)
ZALPHAK(:,2)=ALPHAKDIV*ZALPHAK(:,2)
ZALPHAK(:,3)=ALPHAKT*ZALPHAK(:,3)
ZALPHAK(:,4)=ALPHAKQ*ZALPHAK(:,4)

DO IL=1,NFLEVG
  WRITE(NULOUT,&
   &'('' lev '',I5,'' PRESS '',F8.1,'' VOR '',F9.6,'' DIV '',F9.6,'' TEM '',F9.6,'' HUM '',F9.6)')&
   & IL, STPRE(IL), ZALPHAK(IL,1),ZALPHAK(IL,2),ZALPHAK(IL,3),ZALPHAK(IL,4)
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEMODJK',1,ZHOOK_HANDLE)
END SUBROUTINE SUEMODJK
