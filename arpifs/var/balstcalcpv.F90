SUBROUTINE BALSTCALCPV(JM,KSTA,KEND,KSPEC2V,PSPVORG,PSPDIVG,PSPTG,PSPQG,&
& PSPO3G,PSPSPG)

!     PURPOSE.
!     --------
!     compute vorticity, divergence, temperature and surface
!     pressure from  balanced vorticity (z), unbalanced temperature
!     and surface pressure, unbalanced div
!     optionally moisture, ozone from unbalanced parts, balanced vorticity and 
!     vertical motion.

!     Input :
!     -----
!        spvor             balanced vorticity, 
!        spt               unbalanced temperature
!        spsp              unbalanced ps
!        spq               unbalanced q 
!        spo3              unbalanced o3

!     Output :
!     ------
!        spvor,spdiv,spt,spsp,spq,spo3   basic fields

!     Author : M.Cullen ECMWF Mar 01
!     ------

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMMP    , ONLY :  NPTRSVF, MYSETV 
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
REAL_B :: ZP(NFLEVG,2*NSMAX+2)
REAL_B :: ZE(NFLEVG,2*NSMAX+2),ZWORK(NFLEVG,2*NSMAX+2) 
REAL_B :: ZWRK(2*NFLEVG), ZWORKS(2*NSMAX+2)
REAL_B :: ZDENIM(0:NSMAX+1)
REAL_B :: ZEPSI(0:NSMAX+1)
REAL_B :: ZFPLUS (0:NSMAX+1)
REAL_B :: ZFMINUS(0:NSMAX+1)
   
! Local reals 
REAL_B :: ZEM, ZAL, ZF, ZEN
! Local integers
INTEGER_M :: IOFF, ISPCOL, ILO 
INTEGER_M ::  JL, JSP, JN, JS, JLEV, KSPEC2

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

! Calculate height to go with PV part of vorticity

IF (JM.EQ.0) THEN
  PSPVORG(:,KSTA:KSTA+1)=0.
ENDIF
ZE(:,1:ISPCOL)=PSPVORG(:,KSTA:KEND)

CALL FMULT(NFLEVG,NSMAX,KSPEC2,JM,ZFPLUS,ZFMINUS,ZE,ZWORK)
DO JS=1,ISPCOL
  JSP=JS+KSTA-1
  JN=NVALUE(JSP+IOFF)
  ZWORK(:,JS)=ZWORK(:,JS)*RLAPIN(JN)
ENDDO
CALL MXMAOP(SIBI,1,NFLEVG,ZWORK,1,NFLEVG,ZE,1,&
 &NFLEVG,NFLEVG,NFLEVG,ISPCOL)
CALL SITNU(1,NFLEVG,ZE,ZWORK,ZWORKS,ISPCOL)


! Calculate unbalanced height

CALL SIGAM(1,NFLEVG,ZE,PSPTG(1,KSTA),PSPSPG(KSTA),ISPCOL)

! Calculate total temperature and surface pressure

PSPTG(:,KSTA:KEND)=PSPTG(:,KSTA:KEND)+ZWORK(:,1:ISPCOL)
PSPSPG(KSTA:KEND)=PSPSPG(KSTA:KEND)+ZWORKS(1:ISPCOL)

! Calculate unbalanced  vorticity

IF (JM.EQ.0) THEN
  ZE(:,1:2)=0.
ENDIF
CALL FMULT(NFLEVG,NSMAX,KSPEC2,JM,ZFPLUS,ZFMINUS,ZE,ZWORK)
CALL MXMAOP(SIBI,1,NFLEVG,ZWORK,1,NFLEVG,ZE,1,&
 &NFLEVG,NFLEVG,NFLEVG,ISPCOL)

! Eliminate dangerous modes
!         CALL MXMAOP(SIMI,1,NFLEVG,ze,1,NFLEVG,zwork,1,&
!          &NFLEVG,NFLEVG,NFLEVG,ISPCOL)

!         if (nflevg>=6) then
!         do js=1,ispcol
!           jsp=js+ksta-1
!           jn=nvalue(jsp+ioff)
!           if (jn<=5) zwork(nflevg-5:nflevg,js)=_ZERO_
!         enddo
!         endif

!         CALL MXMAOP(SIMO,1,NFLEVG,zwork,1,NFLEVG,ze,1,&
!          &NFLEVG,NFLEVG,NFLEVG,ISPCOL)

IF (JM.EQ.0) THEN
  ZE(:,1:2)=0.
ENDIF

! Copy balanced vorticity for use in later calculations

ZWORK(:,1:ISPCOL)=PSPVORG(:,KSTA:KEND)
PSPVORG(:,KSTA:KEND)=PSPVORG(:,KSTA:KEND)+ZE(:,1:ISPCOL)

! Safety

ZP(:,:)=0. 
DO JSP=KSTA,KEND
  JN=NVALUE(JSP+IOFF)
  IF (JN.GT.0) THEN
    JS=JSP-KSTA+1
    ZP(:,JS)=DMAT(:,JN)*ZWORK(:,JS)
    PSPDIVG(:,JSP)=PSPDIVG(:,JSP)+ZP(:,JS)
    IF (LSPQ) THEN
      PSPQG(:,JSP)=PSPQG(:,JSP)+QMAT(:,JN)*ZWORK(:,JS)
    ENDIF
    IF (LSPO3) THEN
      PSPO3G(:,JSP)=PSPO3G(:,JSP)+O3MAT(:,JN)*ZWORK(:,JS)
    ENDIF
  ENDIF
ENDDO
CALL SITNU(1,NFLEVG,ZP,ZWORK,ZWORKS,ISPCOL)
DO JS=1,ISPCOL
  DO JLEV=1,NFLEVG
    ZWORK(JLEV,JS)=ZWORK(JLEV,JS)/&
     &     (SIRDEL(JLEV)*SILNPR(JLEV))
  ENDDO
ENDDO
DO JSP=KSTA,KEND
  JN=NVALUE(JSP+IOFF)
  IF (JN.GT.0) THEN
    JS=JSP-KSTA+1
    IF (LSPQ) THEN
      ZP(:,JS)=QUMAT(:,JN)*ZWORK(:,JS)
      PSPQG(:,JSP)=PSPQG(:,JSP)+ZP(:,JS)
    ENDIF
    IF (LSPO3) THEN
      ZP(:,JS)=OUMAT(:,JN)*ZWORK(:,JS)
      PSPO3G(:,JSP)=PSPO3G(:,JSP)+ZP(:,JS)
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE BALSTCALCPV
