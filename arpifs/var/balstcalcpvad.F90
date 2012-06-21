SUBROUTINE BALSTCALCPVAD(JM,KSTA,KEND,KSPEC2V,PSPVORG,PSPDIVG,PSPTG,PSPQG,&
& PSPO3G,PSPSPG)

!     PURPOSE.
!     --------

!     compute gradients with respect to balanced vorticity (z),
!     unbalanced temperature and surface pressure, unbalanced div
!     optionally moisture, ozone from unbalanced parts, balanced vorticity and 
!     vertical motion from gradients with respect to vorticity, divergence,
!     temperature and surface
!     pressure
!     Adjoint of balstatpv

!     Input :
!     -----
!     spvor,spdiv,spt,spsp,spq,spo3   gradients with respect to basic fields

!     Output :   gradients with respect to
!        spvor             balanced vorticity, 
!        spt               unbalanced temperature
!        spsp              unbalanced ps
!        spq               unbalanced q 
!        spo3              unbalanced o3 

!     Author : M.Cullen ECMWF Mar 01
!     ------

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY : MYSETV   ,NPTRSVF 
USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR  ,NSMAX   ,NSPEC2  ,LSPO3, LSPQ
USE YOMLAP   , ONLY : NVALUE ,RLAPDI ,RLAPIN
USE YOMSP    , ONLY : SPVOR, SPDIV  ,SPT  ,SPQ ,SPO3   ,SPSP
USE YOMJG    , ONLY : SIBI
USE YOMJGPV  , ONLY : DMAT,QMAT,QUMAT,O3MAT,OUMAT
USE YOMDYN   , ONLY : SIB ,SIMO ,SIMI ,SIVP, SIRDEL, SILNPR   
USE YOMCST   , ONLY : ROMEGA

IMPLICIT NONE
!     DUMMY INTEGER SCALARS
INTEGER_M :: KSPEC2V
INTEGER_M,INTENT(IN) :: JM,KSTA,KEND
REAL_B,INTENT(INOUT) :: PSPVORG(:,:)
REAL_B,INTENT(INOUT) :: PSPDIVG(:,:)
REAL_B,INTENT(INOUT) :: PSPTG  (:,:)
REAL_B,INTENT(INOUT) :: PSPQG  (:,:)
REAL_B,INTENT(INOUT) :: PSPO3G  (:,:)
REAL_B,INTENT(INOUT) :: PSPSPG (:)

! === END OF INTERFACE BLOCK ===
!   Work
REAL_B :: ZP(NFLEVG,2*NSMAX+2),ZZ(NFLEVG,2*NSMAX+2),ZD(2*NSMAX+2)
REAL_B :: ZE(NFLEVG,2*NSMAX+2),ZWORK(NFLEVG,2*NSMAX+2) 
REAL_B :: ZWRK(2*NFLEVG),ZWORKS(2*NSMAX+2)
REAL_B :: ZEPSI(0:NSMAX+1)
REAL_B :: ZFPLUS (0:NSMAX+1)
REAL_B :: ZFMINUS(0:NSMAX+1)
! Local reals 
REAL_B :: ZEM, ZF, ZEN
! Local integers
INTEGER_M ::  IOFF, ISPCOL, ILO 
INTEGER_M :: JL, JSP, JN, JS, JLEV  ,JI ,JJ, KSPEC2

!     ------------------------------------------------------------------

IOFF=NPTRSVF(MYSETV)-1

ISPCOL=KEND-KSTA+1
KSPEC2=2*NSMAX+2

!  Set up constants for multiplication by F         
ZEM=REAL(JM)
ILO=JM
IF (JM.EQ.0) THEN
  ZEPSI(0)=0.0
  ILO=1
ENDIF
DO JL=ILO,NSMAX
  ZEN=REAL(JL)
  ZEPSI(JL)=SQRT((ZEN*ZEN-ZEM*ZEM)/(4.0*ZEN*ZEN-1.0))
ENDDO

IF (JM.EQ.0) THEN
  ZFPLUS(0)=0.0
  ZFMINUS(0)=0.0
ENDIF
ZF=2.0*ROMEGA
DO JL=ILO,NSMAX-1
  ZEN=REAL(JL)
  ZFPLUS(JL)=ZF*ZEN*ZEPSI(JL+1)/(ZEN+1.0)
  ZFMINUS(JL)=ZF*(ZEN+1.0)*ZEPSI(JL)/ZEN
ENDDO
ZEN=REAL(NSMAX)
ZFPLUS(NSMAX)=0.0
ZFMINUS(NSMAX)=ZF*(ZEN+1.0)*ZEPSI(NSMAX)/ZEN
ZFPLUS(NSMAX+1)=0.0
ZFMINUS(NSMAX+1)=0.0
ZZ(:,1:ISPCOL)=0.

! Adjoint of q=qumat*div, o3=oumat*div 

DO JSP=KSTA,KEND
  JN=NVALUE(JSP+IOFF)
  JS=JSP-KSTA+1
  IF (JN.GT.0) THEN
    IF (LSPQ) THEN
      ZP(:,JS)=QUMAT(:,JN)*PSPQG(:,JSP)
      ZWORK(:,JS)=ZP(:,JS)
    ENDIF
    IF (LSPO3) THEN
      ZP(:,JS)=OUMAT(:,JN)*PSPO3G(:,JSP)
      ZWORK(:,JS)=ZWORK(:,JS)+ZP(:,JS)
    ENDIF
  ELSE
    ZWORK(:,JS)=0.
  ENDIF
ENDDO
ZWORKS(1:ISPCOL)=0.
DO JS=1,ISPCOL
  DO JLEV=1,NFLEVG
    ZWORK(JLEV,JS)=ZWORK(JLEV,JS)/&
     &     (SIRDEL(JLEV)*SILNPR(JLEV))
  ENDDO
ENDDO
ZP(:,:)=0.
CALL SITNUAD(1,NFLEVG,ZP,ZWORK,ZWORKS,ISPCOL)

! Adjoint of div,q,o3=dmat*PV 

DO JSP=KSTA,KEND
  JN=NVALUE(JSP+IOFF)
  JS=JSP-KSTA+1
  IF (JN.GT.0) THEN
    ZWORK(:,JS)=DMAT(:,JN)*(PSPDIVG(:,JSP)+ZP(:,JS))
    ZZ(:,JS)=ZZ(:,JS)+ZWORK(:,JS)
    IF (LSPQ) THEN
      ZWORK(:,JS)=QMAT(:,JN)*PSPQG(:,JSP)
      ZZ(:,JS)=ZZ(:,JS)+ZWORK(:,JS)
    ENDIF
    IF (LSPO3) THEN
      ZWORK(:,JS)=O3MAT(:,JN)*PSPO3G(:,JSP)
      ZZ(:,JS)=ZZ(:,JS)+ZWORK(:,JS)
    ENDIF
  ENDIF
ENDDO


! No action needed to set qu^hat=q^hat, o3u^hat=o3^hat
ZE(:,1:ISPCOL)=PSPVORG(:,KSTA:KEND)
IF (JM.EQ.0) THEN
  ZE(:,1:2)=0.
ENDIF
! Eliminate dangerous modes
!         CALL MXMAOP(SIMO,NFLEVG,1,ze,1,NFLEVG,zwork,1,&
!          &NFLEVG,NFLEVG,NFLEVG,ISPCOL)

!         if (nflevg>=6) then
!         do js=1,ispcol
!           jsp=js+ksta-1
!           jn=nvalue(jsp+ioff)
!           if (jn<=5) zwork(nflevg-5:nflevg,js)=_ZERO_
!         enddo
!         endif

!         CALL MXMAOP(SIMI,NFLEVG,1,zwork,1,NFLEVG,ze,1,&
!          &NFLEVG,NFLEVG,NFLEVG,ISPCOL)

CALL MXMAOP(SIBI,NFLEVG,1,ZE,1,NFLEVG,ZWORK,1,NFLEVG,&
 &NFLEVG,NFLEVG,ISPCOL)


 ! Transpose spectral data layout 
DO JI=1,2
  DO JN=1,NSMAX-JM+1
    JJ=JI+(JN-1)*2
    JS=JN+(JI-1)*(NSMAX+1-JM)
    ZE(:,JS)=ZWORK(:,JJ)
  ENDDO
ENDDO

CALL FMULTAD(NFLEVG,NSMAX,KSPEC2,JM,ZFPLUS,ZFMINUS,ZE,ZWORK)

! Restore spectral data layout
DO JI=1,2
  DO JN=1,NSMAX-JM+1
    JJ=JI+(JN-1)*2
    JS=JN+(JI-1)*(NSMAX+1-JM)
    ZE(:,JJ)=ZWORK(:,JS)
  ENDDO
ENDDO
IF (JM.EQ.0) THEN
  ZE(:,1:2)=0.
ENDIF

! save temp/surface pressure

ZP(:,1:ISPCOL)=PSPTG(:,KSTA:KEND)
ZD(1:ISPCOL)=PSPSPG(KSTA:KEND)
CALL SIGAMAD(1,NFLEVG,ZE,PSPTG(1,KSTA),PSPSPG(KSTA),ISPCOL)

! Calculate balanced vorticity contribution due to T/ps

ZE(:,1:ISPCOL)=_ZERO_
CALL SITNUAD(1,NFLEVG,ZE,ZP,ZD,ISPCOL)
CALL MXMAOP(SIBI,NFLEVG,1,ZE,1,NFLEVG,ZWORK,1,NFLEVG,&
 &NFLEVG,NFLEVG,ISPCOL)
DO JS=1,ISPCOL
  JSP=JS+KSTA-1
  JN=NVALUE(JSP+IOFF)
  ZWORK(:,JS)=ZWORK(:,JS)*RLAPIN(JN)
ENDDO

! Transpose spectral data layout
 
DO JI=1,2
  DO JN=1,NSMAX-JM+1
    JJ=JI+(JN-1)*2
    JS=JN+(JI-1)*(NSMAX+1-JM)
    ZE(:,JS)=ZWORK(:,JJ)
  ENDDO
ENDDO

CALL FMULTAD(NFLEVG,NSMAX,KSPEC2,JM,ZFPLUS,ZFMINUS,ZE,ZWORK)

! Restore spectral data layout

DO JI=1,2
  DO JN=1,NSMAX-JM+1
    JJ=JI+(JN-1)*2
    JS=JN+(JI-1)*(NSMAX+1-JM)
    ZE(:,JJ)=ZWORK(:,JS)
  ENDDO
ENDDO

PSPVORG(:,KSTA:KEND)=PSPVORG(:,KSTA:KEND)+ZZ(:,1:ISPCOL)&
 &+ZE(:,1:ISPCOL)

IF (JM.EQ.0) PSPVORG(:,KSTA:KSTA+1)=0.
 
!     ------------------------------------------------------------------
 
RETURN
END SUBROUTINE BALSTCALCPVAD
