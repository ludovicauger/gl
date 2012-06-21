SUBROUTINE CCHIEN(CDNOMA,KFILE,KINF)
!****--------------------------------------------------------------------------
!****  DK CCHIEN : LEARN GEOMETRY FROM THE GIVEN NAMELIST AND CALL ECHIEN
!****     ------
!****  Auteurs :  S.ISSARA and R.AJJAJI  27/06/95
!****
!****--------------------------------------------------------------------------
!  BUT : LEARN GEOMETRY FROM THE GIVEN NAMELIST AND CALL ECHIEN

!  ROUTINE APPELANTE :    *CAISSE*-*RELNEW*-*SUGRCLIA* ...
!  -----------------

!  SOUS-PROGRAMME APPELE :  ECHIEN
!  ---------------------

!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite :  CDNOCA    ... Name of the cadre
!                  KINF      ... Key:
!                                  -2 ==> Reduced checking for orography
!                                  -1 ==> Minimum checks for climate file
!                                  and call abort;
!                                   0 ==> Check and call abort;
!                                   1 ==> Simply gives back full information
!                  KFILE     ... Number of logical unit assigned

!     Implicite :

!  ARGUMENT DE SORTIE :
!  ------------------
!     Explicite :
!     Implicite :
!     Modifications.
!    ----------------
!       J. Boutahar : 95-12-15 Introduction a NEDOM variable
!       D. Giard    : 97-03-13 Reduced checking for orography
!       J. Vivoda   : 99-06-04 Switch off subtr. packaing for 2D plane model
!       M. Janousek : 01-04-11 Port of new domain definition parameters
!       M.Hamrud      01-Oct-2003 CY28 Cleaning
!       JD. GRIL    : 05-05-12 add Mercator Rotated/Tilted case
!****--------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NMSMAX   ,&
 & NSMAX    ,NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG  
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : VALH     ,VBH      ,VP00
USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NEDOM
USE YEMGEO   , ONLY : ERPK     ,&
 & ELONC    ,ELATC    ,ELON1    ,ELAT1    ,ELON2    ,&
 & ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,&
 & ELX      ,ELY      ,EXWN     ,EYWN     ,LMAP     ,LMRT

!------------------------------------------------------------------------------

IMPLICIT NONE

!     ------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: JPXGEO=18
INTEGER(KIND=JPIM), PARAMETER :: JPXIND=1
INTEGER(KIND=JPIM), PARAMETER :: JPXPAH=8
!     ------------------------------------------------------------------

CHARACTER(LEN=*), INTENT(IN)     :: CDNOMA
INTEGER(KIND=JPIM), INTENT(IN)   :: KFILE ! UNDETERMINED INTENT
INTEGER(KIND=JPIM),INTENT(INOUT) :: KINF 

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: I2NOZP(JPXIND)
INTEGER(KIND=JPIM) :: I2NLOP(JPXPAH)
REAL(KIND=JPRB) ::    Z2SINLA(JPXGEO)

! * dimension of ZVALH and ZVBH must be equal to 0:JPMXLE (JPMXLE is in PARDIM)
REAL(KIND=JPRB) ::    ZVALH(0:200),ZVBH(0:200)

INTEGER(KIND=JPIM) :: IINF, INIVER, INLATI, INXLON, ITRONC, ITYPTR

REAL(KIND=JPRB) :: ZCLOPO, ZCODIL, ZEPS, ZREF, ZSLAPO, ZSLOPO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

CHARACTER(LEN=16) :: CLNOMA
!------------------------------------------------------------------------------

#include "echien.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CCHIEN',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!*       1.Learn Geometry of ALADIN domain From the Given Namelist

I2NOZP=0.0_JPRB
Z2SINLA=0.0_JPRB
I2NLOP=0
ZVALH=0.0_JPRB
ZVBH=0.0_JPRB

!*       2. Read file geometry from cadre (case KINF=-2)

IF (KINF == -2) THEN
  CALL FACIES(CDNOMA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,&
   & INLATI,INXLON,I2NLOP,I2NOZP,Z2SINLA,INIVER,ZREF,&
   & ZVALH,ZVBH,.FALSE.)  

  IF (I2NLOP(2) == 0) KINF=-3
ENDIF

!*       3. Read model geometry

Z2SINLA(1)  = -1.0_JPRB
IF (LMRT) Z2SINLA(1) = Z2SINLA(1) - 1.0_JPRB ! Mercator Rotated/Tilted
Z2SINLA(2)  = ERPK
Z2SINLA(3)  = ELON0
Z2SINLA(4)  = ELAT0
Z2SINLA(5)  = ELONC
Z2SINLA(6)  = ELATC
Z2SINLA(7)  = EDELX
Z2SINLA(8)  = EDELY
Z2SINLA(9)  = ELX
Z2SINLA(10) = ELY
Z2SINLA(11) = EXWN
Z2SINLA(12) = EYWN
Z2SINLA(13) = ELON1
Z2SINLA(14) = ELAT1
Z2SINLA(15) = ELON2
Z2SINLA(16) = ELAT2
Z2SINLA(17) = 0.0_JPRB
Z2SINLA(18) = 0.0_JPRB
! no subtrucation packing for 2D plane model
IF(     (NDLON <= 4.AND.NMSMAX <= 1)&
   & .OR.(NDGLG <= 4.AND.NSMAX  <= 1) )THEN  
  I2NLOP(1) = 0
ELSE
  I2NLOP(1) = 10
ENDIF
I2NLOP(3) = NDLUNG
I2NLOP(4) = NDLUXG
I2NLOP(5) = NDGUNG
I2NLOP(6) = NDGUXG
!  Some fields are not checked if KINF=-2 (e.g. C/I/E partition)
IF (KINF > -2) THEN
  I2NLOP(2) = NEDOM
  I2NLOP(7) = NBZONL
  I2NLOP(8) = NBZONG
ENDIF

!*       4. Check

ZEPS=1.E-6_JPRB
IINF = MAX(KINF,-1)
CLNOMA=CDNOMA(1:MIN(16,LEN(CDNOMA)))
CALL ECHIEN(CLNOMA,KFILE,NMSMAX,LMAP,&
 & NSMAX,NDGLG,NDLON,I2NLOP,I2NOZP,Z2SINLA,&
 & NFLEVG,VP00,VALH,VBH,IINF,&
 & ZEPS,NULOUT)  

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CCHIEN',1,ZHOOK_HANDLE)
END SUBROUTINE CCHIEN
