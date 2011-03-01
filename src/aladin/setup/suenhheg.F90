SUBROUTINE SUENHHEG

!**** *SUENHHEG*   - Initialize the solver of the Helmholz equation
!                   for Aladin NH model.

!     Purpose.    Initialize the solver of the Helmholz equation
!     --------    in the semi-implicit, in case of stretching and
!                 use of geographical divergence in Aladin (LESIDG=.T.).
!                 For NH model.
!                 This code is valid only for elliptic truncation.
!                 (the condition "n is in [0,NSMAX/NMSMAX*sqrt(NMSMAX**2-m**2)]"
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

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSPEC    ,NUMP
USE YEMDIM   , ONLY : NISNAX
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL
USE YOMDYN   , ONLY : SIVP     ,SIHEG    ,SIHEG2   ,&
 & SIHEGB   ,SIHEGB2  ,SITR     ,&
 & BETADT   ,SITIME   ,VESL     ,XIDT
USE YEMDYN   , ONLY : LESIDG  ,ESCGMAP
USE YOMLAP   , ONLY : NSE0L    ,MYMS
USE YEMLAP   , ONLY : RLEPDIM  ,RLEPINM  ,NPME
USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZD(NFLEVG,0:NSMAX)
REAL(KIND=JPRB) :: ZE(NFLEVG,0:NSMAX)
REAL(KIND=JPRB) :: ZF(NFLEVG,0:NSMAX)
REAL(KIND=JPRB) :: ZES(NFLEVG,0:NSMAX)
REAL(KIND=JPRB) :: ZFS(NFLEVG,0:NSMAX)

REAL(KIND=JPRB) :: ZCDEU,ZMUL

INTEGER(KIND=JPIM) :: ILUX, IS0, JL, JN, JSE, IM, JMLOC

REAL(KIND=JPRB) :: ZBETADT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suher.h"
#include "suhes.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUENHHEG',0,ZHOOK_HANDLE)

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

IF (LSLAG) THEN
  IF (LTWOTL) THEN
    ZBETADT=(1.0_JPRB+VESL)*(1.0_JPRB+XIDT)*BETADT
  ELSE
    ZBETADT=(1.0_JPRB+VESL)*BETADT
  ENDIF
ELSE
  ZBETADT=BETADT
ENDIF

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

    IS0=NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=1.0_JPRB &
         & -SIVP(JL)*RLEPDIM(NPME(IM)+JN)*ESCGMAP(1)*(ZBETADT*SITIME*0.5_JPRB)**2  
      ENDDO
      DO JN=0,NISNAX(IM)-1
        ZES(JL,JN)=-SIVP(JL)*RLEPDIM(NPME(IM)+JN+1)*ESCGMAP(2)&
         & *(ZBETADT*SITIME*0.5_JPRB)**2  
        ZE(JL,JN)=-SIVP(JL)*RLEPDIM(NPME(IM)+JN)*ESCGMAP(2)&
         & *(ZBETADT*SITIME*0.5_JPRB)**2  
      ENDDO
      DO JN=0,NISNAX(IM)-2
        ZFS(JL,JN)=-SIVP(JL)*RLEPDIM(NPME(IM)+JN+2)*ESCGMAP(3)&
         & *(ZBETADT*SITIME*0.5_JPRB)**2  
        ZF(JL,JN)=-SIVP(JL)*RLEPDIM(NPME(IM)+JN)*ESCGMAP(3)&
         & *(ZBETADT*SITIME*0.5_JPRB)**2  
      ENDDO
    ENDDO
    CALL SUHER(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZES(1,0),&
     & ZF(1,0),ZFS(1,0),SIHEG(1,IS0+1,1),SIHEG(1,IS0+1,2),&
     & SIHEG(1,IS0+1,3),SIHEG2(1,1,2),SIHEG2(1,1,3))  

  ELSE

    !        1.3 Case m>0 (code identical to the corresponding one in SUHEG).

    ! Calculation of grad'**(-2) - C**2 M**2 zbetadt**2 Dt**2.

    IS0=NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=RLEPINM(NPME(IM)+JN)&
         & -SIVP(JL)*ESCGMAP(1)*(ZBETADT*SITIME*0.5_JPRB)**2  
        ZE(JL,JN)=-SIVP(JL)*ESCGMAP(2)*(ZBETADT*SITIME*0.5_JPRB)**2
        ZF(JL,JN)=-SIVP(JL)*ESCGMAP(3)*(ZBETADT*SITIME*0.5_JPRB)**2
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
ZMUL=ZCDEU*(ZBETADT*SITIME*0.5_JPRB)**2

DO JL=1,NFLEVG
  DO JSE=1,ILUX
    SIHEGB(JL,JSE,1)=0.0_JPRB
    SIHEGB(JL,JSE,2)=0.0_JPRB
    SIHEGB(JL,JSE,3)=0.0_JPRB
  ENDDO
ENDDO

DO JMLOC=1,NUMP

  IM=MYMS(JMLOC)


  IF (IM == 0) THEN

    !        2.2 Case m=0.

    ! Calculation of I - C**2 grad'**2 M**2 zbetadt**2 Dt**2.

    DO JL=1,NFLEVG
      DO JSE=1,NISNAX(IM)+1
        SIHEGB2(JL,JSE,2)=0.0_JPRB
        SIHEGB2(JL,JSE,3)=0.0_JPRB
      ENDDO
    ENDDO

    IS0=NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=1.0_JPRB-RLEPDIM(NPME(IM)+JN)*ESCGMAP(1)*ZMUL
      ENDDO
      DO JN=0,NISNAX(IM)-1
        ZE(JL,JN)=-RLEPDIM(NPME(IM)+JN+1)*ESCGMAP(2)*ZMUL
        ZES(JL,JN)=-RLEPDIM(NPME(IM)+JN)*ESCGMAP(2)*ZMUL
      ENDDO
      DO JN=0,NISNAX(IM)-2
        ZF(JL,JN)=-RLEPDIM(NPME(IM)+JN+2)*ESCGMAP(3)*ZMUL
        ZFS(JL,JN)=-RLEPDIM(NPME(IM)+JN)*ESCGMAP(3)*ZMUL
      ENDDO
    ENDDO
    CALL SUHER(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZES(1,0),&
     & ZF(1,0),ZFS(1,0),SIHEGB(1,IS0+1,1),SIHEGB(1,IS0+1,2),&
     & SIHEGB(1,IS0+1,3),SIHEGB2(1,1,2),SIHEGB2(1,1,3))  

  ELSE

    !        2.3 Case m>0 (code identical to the corresponding one in SUHEG).

    ! Calculation of grad'**(-2) - C**2 M**2 zbetadt**2 Dt**2.

    IS0=NSE0L(JMLOC)
    DO JL=1,NFLEVG
      DO JN=0,NISNAX(IM)
        ZD(JL,JN)=RLEPINM(NPME(IM)+JN)-ESCGMAP(1)*ZMUL
        ZE(JL,JN)=-ESCGMAP(2)*ZMUL
        ZF(JL,JN)=-ESCGMAP(3)*ZMUL
      ENDDO
    ENDDO
    CALL SUHES(NISNAX(IM)+1,NFLEVG,NFLEVG,ZD(1,0),ZE(1,0),ZF(1,0),&
     & SIHEGB(1,IS0+1,1),SIHEGB(1,IS0+1,2),SIHEGB(1,IS0+1,3))  

  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUENHHEG',1,ZHOOK_HANDLE)
END SUBROUTINE SUENHHEG
