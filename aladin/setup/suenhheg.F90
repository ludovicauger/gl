SUBROUTINE SUENHHEG(YDGEOMETRY,YDDYN,YDEDYN)

!**** *SUENHHEG*   - Initialize the solver of the Helmholz equation
!                   for Aladin NH model.

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit, in case of stretching and
!                 use of geographical divergence in Aladin (LESIDG=.T.).
!                 For NH model.
!                 This code is valid only for elliptic truncation.
!                 (the condition "n is in [0,YRDIM%NSMAX/NMSMAX*sqrt(NMSMAX**2-m**2)]"
!                 is explicitly used).

!**   Interface.
!     ----------
!        *CALL* *SUENHHEG

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!          Called by SUNHSI.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        I. Santos, I. Martinez (MARCH 2010)

!     Modifications.
!     --------------
!      K. Yessad and A. Mary (Feb 2012): new SPGEOM_MOD; optimisations.
!      A.Bogatchev 15-04-2013 YRDIMV%NFLEVG => YODIMV, YRLAP at YOMLAP
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN   , ONLY : TDYN
USE YEMDYN   , ONLY : TEDYN
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TDYN)     ,INTENT(INOUT):: YDDYN
TYPE(TEDYN)    ,INTENT(INOUT):: YDEDYN
REAL(KIND=JPRB) ::  ZD(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) ::  ZE(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) ::  ZF(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZES(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)
REAL(KIND=JPRB) :: ZFS(YDGEOMETRY%YRDIMV%NFLEVG,0:YDGEOMETRY%YRDIM%NSMAX)

REAL(KIND=JPRB) :: ZCDEU,ZMUL,ZBDT2

INTEGER(KIND=JPIM) :: ILUX, IS0, JL, JN, JSE, IM, JMLOC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suher.h"
#include "suhes.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUENHHEG',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & SIVP=>YDDYN%SIVP, &
 & SIHEG=>YDDYN%SIHEG, &
 & SIHEG2=>YDDYN%SIHEG2, &
 & SIHEGB=>YDDYN%SIHEGB, &
 & SIHEGB2=>YDDYN%SIHEGB2, &
 & SITR=>YDDYN%SITR, &
 & RBTS2=>YDDYN%RBTS2, &
 & SITIME=>YDDYN%SITIME, &
 & LESIDG=>YDEDYN%LESIDG, &
 & NISNAX=>YDGEOMETRY%YREDIM%NISNAX, &
 & NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NSPEC=>YDGEOMETRY%YRDIM%NSPEC, NUMP=>YDGEOMETRY%YRDIM%NUMP, &
 & YRLAP=>YDGEOMETRY%YRLAP, &
 & YRLEP=>YDGEOMETRY%YRELAP, &
 & ESCGMAP=>YDGEOMETRY%YSPGEOM%ESCGMAP )
!     ------------------------------------------------------------------

! Contrary to the hydrostatic case (SUEHEG), the test on SITIME
! and the resetting of SITIME is already done in SUNHSI, so it has not
! to be redone in SUENHHEG.

WRITE(NULOUT,*) ' SUENHHEG: COMPUTES HELMHOLTZ EQUATION OPERATOR'&
 & ,' IN CASE OF SEMI-IMPLICIT SCHEME IN NOT'&
 & ,' REDUCED DIVERGENCE (LESIDG=.T.): NH model.'  

!     ------------------------------------------------------------------

!*       1.    INITIALIZE HELMHOLTZ EQUATION SOLVER.
!              -------------------------------------

!        1.1 Initial settings.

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

  IM=YRLAP%MYMS(JMLOC)

  IF (IM == 0) THEN

    !        1.2 Case m=0.

    ! Calculation of I - sivp M**2 grad'**2 zbetadt**2 Dt**2.
    ! Remark: the only difference with what is coded in SUHEG is the fact
    ! that the matricial product is now M**2 grad'**2 and not grad'**2 M**2.
    ! These two matricial operators do not commute but M**2 grad'**2
    ! is simply the transposition of grad'**2 M**2: compared to SUHEG,
    ! ZD remains unchanged, ZE and ZES are exchanged, ZF and ZFS are exchanged.

    DO JL=1,NFLEVG
      DO JSE=1,NISNAX(IM)+1
        SIHEG2(JL,JSE,2)=0.0_JPRB
        SIHEG2(JL,JSE,3)=0.0_JPRB
      ENDDO
    ENDDO

    IS0=YRLAP%NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=1.0_JPRB-ZBDT2*SIVP(JL)*YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN)*ESCGMAP(1)
      ENDDO
      DO JN=0,NISNAX(IM)-1
        ZES(JL,JN)=-ZBDT2*SIVP(JL)*YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN+1)*ESCGMAP(2)
        ZE(JL,JN)=-ZBDT2*SIVP(JL)*YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN)*ESCGMAP(2)
      ENDDO
      DO JN=0,NISNAX(IM)-2
        ZFS(JL,JN)=-ZBDT2*SIVP(JL)*YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN+2)*ESCGMAP(3)
        ZF(JL,JN)=-ZBDT2*SIVP(JL)*YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN)*ESCGMAP(3)
      ENDDO
    ENDDO
    CALL SUHER(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZES(1,0),&
     & ZF(1,0),ZFS(1,0),SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),&
     & SIHEG(1,IS0+1,3),SIHEG2(1,1,2),SIHEG2(1,1,3))  

  ELSE

    !        1.3 Case m>0 (code identical to the corresponding one in SUHEG).

    ! Calculation of grad'**(-2) - C**2 M**2 zbetadt**2 Dt**2.

    IS0=YRLAP%NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=YRLEP%RLEPINM(YRLEP%NPME(IM)+JN)-ZBDT2*SIVP(JL)*ESCGMAP(1)
        ZE(JL,JN)=-ZBDT2*SIVP(JL)*ESCGMAP(2)
        ZF(JL,JN)=-ZBDT2*SIVP(JL)*ESCGMAP(3)
      ENDDO
    ENDDO
    CALL SUHES(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZF(1,0),&
     & SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),SIHEG(1,IS0+1,3))  

  ENDIF

ENDDO

!     ------------------------------------------------------------------

!*       2.    TREATMENT OF "I - zbetadt**2 Dt**2 C**2 grad'**2 M**2".
!              -------------------------------------------------------

!        2.1 Initial settings.

! * constant C**2 in ZCDEU:
ZCDEU=RD*SITR*(RCPD/RCVD)
ZMUL=ZCDEU*ZBDT2

DO JL=1,NFLEVG
  DO JSE=1,ILUX
    SIHEGB(JL,JSE,1)=0.0_JPRB
    SIHEGB(JL,JSE,2)=0.0_JPRB
    SIHEGB(JL,JSE,3)=0.0_JPRB
  ENDDO
ENDDO

DO JMLOC=1,NUMP

  IM=YRLAP%MYMS(JMLOC)


  IF (IM == 0) THEN

    !        2.2 Case m=0.

    ! Calculation of I - C**2 grad'**2 M**2 zbetadt**2 Dt**2.

    DO JL=1,NFLEVG
      DO JSE=1,NISNAX(IM)+1
        SIHEGB2(JL,JSE,2)=0.0_JPRB
        SIHEGB2(JL,JSE,3)=0.0_JPRB
      ENDDO
    ENDDO

    IS0=YRLAP%NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=1.0_JPRB-YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN)*ESCGMAP(1)*ZMUL
      ENDDO
      DO JN=0,NISNAX(IM)-1
        ZE(JL,JN)=-YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN+1)*ESCGMAP(2)*ZMUL
        ZES(JL,JN)=-YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN)*ESCGMAP(2)*ZMUL
      ENDDO
      DO JN=0,NISNAX(IM)-2
        ZF(JL,JN)=-YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN+2)*ESCGMAP(3)*ZMUL
        ZFS(JL,JN)=-YRLEP%RLEPDIM(YRLEP%NPME(IM)+JN)*ESCGMAP(3)*ZMUL
      ENDDO
    ENDDO
    CALL SUHER(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZES(1,0),&
     & ZF(1,0),ZFS(1,0),SIHEGB(1,IS0+1,1),SIHEGB(1,IS0+1,2),&
     & SIHEGB(1,IS0+1,3),SIHEGB2(1,1,2),SIHEGB2(1,1,3))  

  ELSE

    !        2.3 Case m>0 (code identical to the corresponding one in SUHEG).

    ! Calculation of grad'**(-2) - C**2 M**2 zbetadt**2 Dt**2.

    IS0=YRLAP%NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=YRLEP%RLEPINM(YRLEP%NPME(IM)+JN)-ESCGMAP(1)*ZMUL
        ZE(JL,JN)=-ESCGMAP(2)*ZMUL
        ZF(JL,JN)=-ESCGMAP(3)*ZMUL
      ENDDO
    ENDDO
    CALL SUHES(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZF(1,0),&
     & SIHEGB(1,IS0+1,1),SIHEGB(1,IS0+1,2),SIHEGB(1,IS0+1,3))  

  ENDIF

ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUENHHEG',1,ZHOOK_HANDLE)
END SUBROUTINE SUENHHEG
