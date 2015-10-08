SUBROUTINE SUHEG(YDGEOMETRY)

!**** *SUHEG*   - Initialize the solver of the Helmholz equation

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit, in case of stretching and
!                 use of geographical divergence (LSIDG=.T.).
!                 - Hydrostatic model
!                 - Phi-gw NH model

!**   Interface.
!     ----------
!        *CALL* *SUHEG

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
!      K. YESSAD (OCTOBER 1993)

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad 15-May-2006: memory optimisations for stretched geometry
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      K. Yessad and A. Mary (Feb 2012): new SPGEOM_MOD; optimisations.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMDYNA  , ONLY : LNH_GEOGW
USE YOMDYN   , ONLY : YRDYN
USE YOMLAP   , ONLY : YRLAP
USE YOMLUN   , ONLY : NULOUT
USE SPGEOM_MOD,ONLY : YSPGEOM
USE YOMRIP   , ONLY : YRRIP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZD(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZE(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZF(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZES(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZFS(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)

INTEGER(KIND=JPIM) :: ILUX, IS0, ISE, JL, JN, JSE, IM, JMLOC
LOGICAL :: LLCOMPSIHEG

REAL(KIND=JPRB) :: ZBDT2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "suher.h"
#include "suhes.h"

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUHEG',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSMAX=>YDDIM%NSMAX, NSPEC=>YDDIM%NSPEC, NUMP=>YDDIM%NUMP, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LSIDG=>YRDYN%LSIDG, RBTS2=>YRDYN%RBTS2, SIHEG=>YRDYN%SIHEG, &
 & SIHEG2=>YRDYN%SIHEG2, SITIME=>YRDYN%SITIME, SIVP=>YRDYN%SIVP, &
 & MYMS=>YRLAP%MYMS, NSE0L=>YRLAP%NSE0L, RLAPDI=>YRLAP%RLAPDI, &
 & RLAPIN=>YRLAP%RLAPIN, &
 & TDT=>YRRIP%TDT, &
 & SCGMAP=>YSPGEOM%SCGMAP)

!      ----------------------------------------------------------------

IF((.NOT.LNHDYN) .AND. (SITIME /= TDT))THEN
  SITIME=TDT
  LLCOMPSIHEG=.TRUE.
  WRITE(NULOUT,*) ' SUHEG: COMPUTES HELMHOLTZ EQUATION OPERATOR'&
   & ,' IN CASE OF SEMI-IMPLICIT SCHEME IN NOT'&
   & ,' REDUCED DIVERGENCE (LSIDG=.T.): HYDROSTATIC MODEL'  
ELSEIF (LNHDYN .AND. LNH_GEOGW) THEN
  ! in this case SITIME has been already updated in the caller.
  ! (cf. SUNHHEG).
  LLCOMPSIHEG=.TRUE.
  WRITE(NULOUT,*) ' SUHEG: COMPUTES HELMHOLTZ EQUATION OPERATOR'&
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

    IM=MYMS(JMLOC)

    IF (IM == 0) THEN

      DO JL=1,NFLEVG
        DO JSE=1,NSMAX+1
          SIHEG2(JL,JSE,2)=0.0_JPRB
          SIHEG2(JL,JSE,3)=0.0_JPRB
        ENDDO
      ENDDO

      IS0=NSE0L(JMLOC)
      DO JL=1,NFLEVG
        DO JN=0,NSMAX
          ISE=IS0+JN+1
          ZD(JL,JN)=1.0_JPRB-ZBDT2*SIVP(JL)*RLAPDI(JN)*SCGMAP(ISE,1)
        ENDDO
        DO JN=0,NSMAX-1
          ISE=IS0+JN+1
          ZE(JL,JN)=-ZBDT2*SIVP(JL)*RLAPDI(JN+1)*SCGMAP(ISE,2)
          ZES(JL,JN)=-ZBDT2*SIVP(JL)*RLAPDI(JN)*SCGMAP(ISE,2)
        ENDDO
        DO JN=0,NSMAX-2
          ISE=IS0+JN+1
          ZF(JL,JN)=-ZBDT2*SIVP(JL)*RLAPDI(JN+2)*SCGMAP(ISE,3)
          ZFS(JL,JN)=-ZBDT2*SIVP(JL)*RLAPDI(JN)*SCGMAP(ISE,3)
        ENDDO
      ENDDO
      CALL SUHER(NSMAX+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZES(1,0),&
       & ZF(1,0),ZFS(1,0),SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),&
       & SIHEG(1,IS0+1,3),SIHEG2(1,1,2),SIHEG2(1,1,3))  

    ELSE

      IS0=NSE0L(JMLOC)
      DO JL=1,NFLEVG
        DO JN=IM,NSMAX
          ISE=IS0+JN+1-IM
          ZD(JL,JN)=RLAPIN(JN)-ZBDT2*SIVP(JL)*SCGMAP(ISE,1)
          ZE(JL,JN)=-ZBDT2*SIVP(JL)*SCGMAP(ISE,2)
          ZF(JL,JN)=-ZBDT2*SIVP(JL)*SCGMAP(ISE,3)
        ENDDO
      ENDDO
      CALL SUHES(NSMAX+1-IM,NFLEVG,NFLEVG,ZD(1,IM),ZE(1,IM),ZF(1,IM),&
       & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3))  

    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUHEG',1,ZHOOK_HANDLE)
END SUBROUTINE SUHEG
