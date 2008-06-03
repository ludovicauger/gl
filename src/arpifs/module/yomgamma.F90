!########################
    MODULE YOMGAMMA
!########################

!INTERFACE

!FUNCTION GAMMA(PX)  RESULT(PGAMMA)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
IMPLICIT NONE
SAVE

!REAL(KIND=JPRB), INTENT(IN)                                  :: PX
!REAL(KIND=JPRB), INTENT(OUT)                                 :: PGAMMA
!END FUNCTION GAMMA

!END INTERFACE


!END MODULE MODI_GAMMA

CONTAINS

!     ##################################
!      FUNCTION GENERALIZED_GAMMA(PX)  RESULT(PGAMMA)
      REAL FUNCTION GENERALIZED_GAMMA(PX)  
!     ##################################

!!****  *GENERALIZED_GAMMA * -  Gamma  function
!!
!!
!!    PURPOSE
!!    -------
!       The purpose of this function is to compute the Generalized gamma
!    function of its argument.


!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!      NONE
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      None
!!
!!    REFERENCE
!!    ---------
!!      Press, Teukolsky, Vetterling and Flannery: Numerical Recipes, 206-207
!!
!!    AUTHOR
!!    ------
!!      Jean-Pierre Pinty *LA/OMP*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     7/11/95
!!      S.Martinez   2008/03/11 - rename function GAMMA to GENERALIZED_GAMMA
!!                                to avoid confusion with not always intrinsic
!!                                GAMMA function...

!*       0. DECLARATIONS
!           ------------

!USE PARKIND1  ,ONLY : JPIM     ,JPRB
!IMPLICIT NONE

!*       0.1 declarations of arguments and result

REAL(KIND=JPRB), INTENT(IN)                     :: PX
!REAL(KIND=JPRB), INTENT(OUT)                    :: PGAMMA

!*       0.2 declarations of local variables

INTEGER(KIND=JPIM)      :: JJ ! Loop index
REAL(KIND=JPRB)         :: ZSER,ZSTP,ZTMP,ZX,ZY,ZCOEF(6)
REAL(KIND=JPRB)         :: ZPI
!REAL(KIND=JPRB)         :: ZHOOK_HANDLE
REAL(KIND=JPRB)         :: ZGAMMA


!IF (LHOOK) CALL DR_HOOK('GAMMA',0,ZHOOK_HANDLE)

ZCOEF(1) = 76.18009172947146
ZCOEF(2) =-86.50532032941677
ZCOEF(3) = 24.01409824083091
ZCOEF(4) = -1.231739572450155
ZCOEF(5) =  0.1208650973866179E-2
ZCOEF(6) = -0.5395239384953E-5
ZSTP     =  2.5066282746310005

ZPI = 3.141592654
IF (PX < 0.) THEN
  ZX = 1.- PX
ELSE 
  ZX = PX
ENDIF
ZY = ZX
ZTMP =  ZX + 5.5
ZTMP = (ZX + 0.5)*LOG(ZTMP) - ZTMP
ZSER = 1.000000000190015

DO JJ = 1 , 6
  ZY = ZY + 1.0
  ZSER = ZSER + ZCOEF(JJ)/ZY
ENDDO

IF (PX < 0.) THEN
  ZGAMMA = ZPI/SIN(ZPI*PX)/EXP( ZTMP + LOG( ZSTP*ZSER/ZX ) )
ELSE
  ZGAMMA = EXP( ZTMP + LOG( ZSTP*ZSER/ZX ) )
ENDIF

GENERALIZED_GAMMA=ZGAMMA
!IF (LHOOK) CALL DR_HOOK('GAMMA',1,ZHOOK_HANDLE)

END FUNCTION GENERALIZED_GAMMA

END MODULE YOMGAMMA
