SUBROUTINE SUEHEG(YDGEOMETRY)

!**** *SUEHEG*   - Initialize the solver of the Helmholz equation

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit, in case of stretching and
!                 use of geographical divergence (LESIDG=.T.).
!                 This code is valid only for elliptic truncation.
!                 - Hydrostatic model
!                 - Phi-gw NH model

!**   Interface.
!     ----------
!        *CALL* *SUEHEG

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        I. Santos, I. Martinez (MARCH 2010)


!     Modifications.
!     --------------
!      K. Yessad and A. Mary (Feb 2012): new SPGEOM_MOD; optimisations.
!      A.Bogatchev 15-04-2013 YRDIMV%NFLEVG => YOMDIMV, YRLAP in YOMLAP
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LNHDYN
USE YOMDYNA  , ONLY : LNH_GEOGW
USE YOMDYN   , ONLY : YRDYN
USE YEMDYN   , ONLY : YREDYN
USE YOMLUN   , ONLY : NULOUT
USE YOMRIP   , ONLY : YRRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) ::  ZD(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) ::  ZE(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) ::  ZF(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZES(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZFS(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
LOGICAL :: LLCOMPSIHEG

INTEGER(KIND=JPIM) :: ILUX, IS0, JL, JN, JSE, IM, JMLOC

REAL(KIND=JPRB) :: ZBDT2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "suher.h"
#include "suhes.h"

!      ----------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('SUEHEG',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & SIVP=>YRDYN%SIVP, &
 & SIHEG=>YRDYN%SIHEG, &
 & SIHEG2=>YRDYN%SIHEG2, &
 & TDT=>YRRIP%TDT, &
 & RBTS2=>YRDYN%RBTS2, &
 & SITIME=>YRDYN%SITIME, &
 & LESIDG=>YREDYN%LESIDG, &
 & NISNAX=>YDGEOMETRY%YREDIM%NISNAX, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NSPEC=>YDGEOMETRY%YRDIM%NSPEC, NUMP=>YDGEOMETRY%YRDIM%NUMP, &
 & ESCGMAP=>YDGEOMETRY%YSPGEOM%ESCGMAP )

!      ----------------------------------------------------------------
IF((.NOT.LNHDYN) .AND. (SITIME /= TDT))THEN
  SITIME=TDT
  LLCOMPSIHEG=.TRUE.
  WRITE(NULOUT,*) ' SUEHEG: COMPUTES HELMHOLTZ EQUATION OPERATOR'&
   & ,' IN CASE OF SEMI-IMPLICIT SCHEME IN NOT'&
   & ,' REDUCED DIVERGENCE (LESIDG=.T.): HYDROSTATIC MODEL'  
ELSEIF (LNHDYN .AND. LNH_GEOGW) THEN
  ! in this case SITIME has been already updated in the caller.
  ! (cf. SUENHHEG).
  LLCOMPSIHEG=.TRUE.
  WRITE(NULOUT,*) ' SUEHEG: COMPUTES HELMHOLTZ EQUATION OPERATOR'&
   & ,' IN CASE OF SEMI-IMPLICIT SCHEME IN NOT'&
   & ,' REDUCED DIVERGENCE (LSIDG=.T.): Phi-gw NH MODEL'
ELSE
  LLCOMPSIHEG=.FALSE.
ENDIF

IF(LLCOMPSIHEG)THEN

!*       1.    INITIALIZE HELMHOLTZ EQUATION SOLVER.
!              -------------------------------------

  ILUX=NSPEC
  ZBDT2=(RBTS2*SITIME)**2

  DO JL=1,NFLEVG
    DO JSE=1,ILUX
      SIHEG(JL,JSE,1)=0.0_JPRB
      SIHEG(JL,JSE,2)=0.0_JPRB
      SIHEG(JL,JSE,3)=0.0_JPRB
    ENDDO
  ENDDO

  DO JMLOC=1,NUMP

    IM=YDGEOMETRY%YRLAP%MYMS(JMLOC)

    IF (IM == 0) THEN

      DO JL=1,NFLEVG
        DO JSE=1,NISNAX(IM)+1
          SIHEG2(JL,JSE,2)=0.0_JPRB
          SIHEG2(JL,JSE,3)=0.0_JPRB
        ENDDO
      ENDDO

      IS0=YDGEOMETRY%YRLAP%NSE0L(JMLOC)
      DO JL=1,NFLEVG
        DO JN=0,NISNAX(IM)
          ZD(JL,JN)=1.0_JPRB-ZBDT2*SIVP(JL)*YDGEOMETRY%YRELAP%RLEPDIM(YDGEOMETRY%YRELAP%NPME(IM)+JN)*ESCGMAP(1)
        ENDDO
        DO JN=0,NISNAX(IM)-1
          ZE(JL,JN)=-ZBDT2*SIVP(JL)*YDGEOMETRY%YRELAP%RLEPDIM(YDGEOMETRY%YRELAP%NPME(IM)+JN+1)*ESCGMAP(2)
          ZES(JL,JN)=-ZBDT2*SIVP(JL)*YDGEOMETRY%YRELAP%RLEPDIM(YDGEOMETRY%YRELAP%NPME(IM)+JN)*ESCGMAP(2)
        ENDDO
        DO JN=0,NISNAX(IM)-2
          ZF(JL,JN)=-ZBDT2*SIVP(JL)*YDGEOMETRY%YRELAP%RLEPDIM(YDGEOMETRY%YRELAP%NPME(IM)+JN+2)*ESCGMAP(3)
          ZFS(JL,JN)=-ZBDT2*SIVP(JL)*YDGEOMETRY%YRELAP%RLEPDIM(YDGEOMETRY%YRELAP%NPME(IM)+JN)*ESCGMAP(3)
        ENDDO
      ENDDO
      CALL SUHER(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZES(1,0),&
       & ZF(1,0),ZFS(1,0),SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),&
       & SIHEG(1,IS0+1,3),SIHEG2(1,1,2),SIHEG2(1,1,3))  

    ELSE

      IS0=YDGEOMETRY%YRLAP%NSE0L(JMLOC)
      DO JL=1,NFLEVG
        DO JN=0,NISNAX(IM)
          ZD(JL,JN)=YDGEOMETRY%YRELAP%RLEPINM(YDGEOMETRY%YRELAP%NPME(IM)+JN)-ZBDT2*SIVP(JL)*ESCGMAP(1)
          ZE(JL,JN)=-ZBDT2*SIVP(JL)*ESCGMAP(2)
          ZF(JL,JN)=-ZBDT2*SIVP(JL)*ESCGMAP(3)
        ENDDO
      ENDDO
      CALL SUHES(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZF(1,0),&
       & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3))  

    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEHEG',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHEG
