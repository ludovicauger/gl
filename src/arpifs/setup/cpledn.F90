SUBROUTINE CPLEDN(KN,KDBLE,PX,P_DDX,KFLAG,PW,PXN,P_DDXN,PXMOD)

!**** *CPLEDN* - Routine to compute the Legendre polynomial of degree N

!     Purpose.
!     --------
!           Computes Legendre polynomial of degree N

!**   Interface.
!     ----------
!        *CALL* *CPLEDN(KN,KDBLE,PX,DDX,KFLAG,PW,PXN,DDXN,PXMOD)*

!        Explicit arguments :
!        --------------------
!              KN       :  Degree of the Legendre polynomial
!              KDBLE    :  0, single precision
!                          1, double precision
!              PX       :  abcissa where the computations are performed
!              DDX      :  id in double precision
!              KFLAG    :  When KFLAG.EQ.1 computes the weights
!              PW       :  Weight of the quadrature at PXN
!              PXN      :  new abscissa (Newton iteration)
!              DDXN     :  id in double precision
!              PXMOD    :  PXN-PX

!        Implicit arguments :
!        --------------------
!       None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Michel Rochas, 90-08-30 (Lobatto+cleaning)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND2  ,ONLY : JPRH

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBLE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX 
REAL(KIND=JPRH)   ,INTENT(IN)    :: P_DDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLAG 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PW 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXN 
REAL(KIND=JPRH)   ,INTENT(OUT)   :: P_DDXN 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PXMOD 
REAL(KIND=JPRH) ::Z_DLX,Z_DLK,Z_DLKM1,Z_DLKM2,Z_DLLDN,Z_DLXN,Z_DLMOD
INTEGER(KIND=JPIM), PARAMETER :: JPKS=KIND(PX)
INTEGER(KIND=JPIM), PARAMETER :: JPKD=KIND(P_DDX)

INTEGER(KIND=JPIM) :: IZN, JN

REAL(KIND=JPRB) ::   ZK, ZKM1, ZKM2, ZLDN, ZMOD, ZX, ZXN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------------

!*       1. Single precision computations.
!           ------------------------------

IF (LHOOK) CALL DR_HOOK('CPLEDN',0,ZHOOK_HANDLE)
IZN=KN

ZK=0.0_JPRB
Z_DLK=0.0_JPRB
Z_DLXN=0.0_JPRB
IF(KDBLE == 0)THEN

!*       1.1   NEWTON ITERATION STEP.

  ZKM2=1
  ZKM1=PX
  ZX=PX
  DO JN=2,IZN
    ZK=(REAL(2*JN-1,JPRB)*ZX*ZKM1-REAL(JN-1,JPRB)*ZKM2)/REAL(JN,JPRB)
    ZKM2=ZKM1
    ZKM1=ZK
  ENDDO
  ZKM1=ZKM2
  ZLDN=(REAL(KN,JPRB)*(ZKM1-ZX*ZK))/(1.0_JPRB-ZX*ZX)
  ZMOD=-ZK/ZLDN
  ZXN=ZX+ZMOD
  PXN=ZXN
  P_DDXN=REAL(ZXN,JPKD)
  PXMOD=ZMOD

!     ------------------------------------------------------------------

!*         2.    Double precision computations.
!                ------------------------------

ELSE

!*       2.1   NEWTON ITERATION STEP.

  Z_DLKM2=1.0_JPRB
  Z_DLKM1=P_DDX
  Z_DLX=P_DDX
  DO JN=2,IZN
    Z_DLK=(REAL(2*JN-1,JPKD)*Z_DLX*Z_DLKM1-REAL(JN-1,JPKD)*Z_DLKM2)/REAL(JN,JPKD)
    Z_DLKM2=Z_DLKM1
    Z_DLKM1=Z_DLK
  ENDDO
  Z_DLKM1=Z_DLKM2
  Z_DLLDN=(REAL(KN,JPKD)*(Z_DLKM1-Z_DLX*Z_DLK))/(1.0_JPRB-Z_DLX*Z_DLX)
  Z_DLMOD=-Z_DLK/Z_DLLDN
  Z_DLXN=Z_DLX+Z_DLMOD
  PXN=REAL(Z_DLXN,JPKS)
  P_DDXN=Z_DLXN
  PXMOD=REAL(Z_DLMOD,JPKS)
ENDIF
!     ------------------------------------------------------------------

!*         3.    Computes weight.
!                ----------------

IF(KFLAG == 1)THEN
  Z_DLKM2=1.0_JPRB
  Z_DLKM1=Z_DLXN
  Z_DLX=Z_DLXN
  DO JN=2,IZN
    Z_DLK=(REAL(2*JN-1,JPKD)*Z_DLX*Z_DLKM1-REAL(JN-1,JPKD)*Z_DLKM2)/REAL(JN,JPKD)
    Z_DLKM2=Z_DLKM1
    Z_DLKM1=Z_DLK
  ENDDO
  Z_DLKM1=Z_DLKM2
  PW=REAL((1.0_JPRB-Z_DLX*Z_DLX)/(REAL(KN*KN,JPKD)*Z_DLKM1*Z_DLKM1),JPKS)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPLEDN',1,ZHOOK_HANDLE)
END SUBROUTINE CPLEDN
