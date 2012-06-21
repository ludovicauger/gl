SUBROUTINE ESPNHSIAD(CDCONF,KSTA,KEND,LDONEM,&
 & PSPDIVG,PSPTG,PSPSPG,PSPSPDG,PSPSVDG)  

!**** *ESPNHSIAD* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN - ADJOINT
!                   SI SCHEME FOR NH MODEL

!     Purpose.
!     --------
!       Compute the adjoint of the celebrated spectral part of the equations:
!        semi-implicit correction for NH model

!**   Interface.
!     ----------
!        *CALL* *ESPNHSIAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSTA   - first column processed
!                              KEND   - last column processed
!                              LDONEM - T if only one m if processed
!                              PSPDIVG- sens. to divergence - columns
!                              PSPTG  - sens. to temperature - columns
!                              PSPSPG - sens. to surface pressure
!                              PSPSPDG- sens. to nhs pressure departure - col.
!                              PSPSVDG- sens. to nhs vertical divergence - col.

!     Method.
!     -------
!       There is a great description in ESPCM

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Andras Horanyi (original, July 1995)
!        Karim YESSAD (Feb 2005, moving NH SI part in ESPNHSIAD)

!     Modifications.
!     --------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL
USE YOMDYN   , ONLY : TDT      ,BETADT   ,SITR     ,SITRA   ,VESL     ,XIDT
USE YEMDYN   , ONLY : SIEHEL
USE YOMLAP   , ONLY : NVALUE   
USE YEMLAP   , ONLY : RLEPDIM  ,NPME     ,MVALUE
USE YOMGEM   , ONLY : RSTRET

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDONEM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDIVG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPTG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPG(KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSPDG(NFLEVG,KSTA:KEND) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVDG(NFLEVG,KSTA:KEND) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)

REAL(KIND=JPRB) :: ZSVED(NFLEVG,KSTA:KEND),  ZR1D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSNHP(NFLEVG,KSTA:KEND),  ZR2D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSRHS(NFLEVG,KSTA:KEND),  ZWORK(NFLEVG,KSTA:KEND)

INTEGER(KIND=JPIM) :: IM, IN, INBMATP, IOFF, ISP, ISPCOL, JLEV, JSP

REAL(KIND=JPRB) :: ZBDT, ZBTCM, ZBTCMH, ZCC, ZRRT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.intfb.h"
#include "sevead.intfb.h"
#include "siddad.intfb.h"
#include "sigamad.intfb.h"
#include "siptpad.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSIAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

! The use of nvalue must match the definition in suelap.F

IF (LDONEM) THEN
  IOFF=NPTRSVF(MYSETV)-1
ELSE
  IOFF=NPTRSV(MYSETV)-1
ENDIF
ISPCOL=KEND-KSTA+1

!     ------------------------------------------------------------------

!*       1.    Semi-implicit spectral computations
!              ------------------------------------

IF (CDCONF == 'A' .OR. CDCONF == 'I'.OR.&
   & CDCONF == 'S' .OR. CDCONF == 'T') THEN  

  ZST   = 0.0_JPRB
  ZSNHP = 0.0_JPRB
  ZSP   = 0.0_JPRB
  ZWORK = 0.0_JPRB
  ZSRHS = 0.0_JPRB
  ZR1D  = 0.0_JPRB
  ZSDIV = 0.0_JPRB
  ZSVED = 0.0_JPRB
  ZR2D  = 0.0_JPRB

!*       1.3  Increment Temperature and surface pressure

  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*(1.0_JPRB+XIDT)
    ELSE
      ZBDT=(1.0_JPRB+VESL)*0.5_JPRB*TDT*BETADT
    ENDIF
  ELSE
    ZBDT=0.5_JPRB*TDT*BETADT
  ENDIF
  ZRRT =  1.0_JPRB/(RD*SITR)
  ZCC  =  RCPD/RCVD
  ZBTCM=  ZBDT*ZBDT*RD*SITR*ZCC*RSTRET*RSTRET
  ZBTCMH= ZBTCM*RG*RG*ZRRT*ZRRT

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*PSPTG(JLEV,JSP)
      ZSNHP(JLEV,JSP)=ZSNHP(JLEV,JSP)-ZBDT*PSPSPDG(JLEV,JSP)
    ENDDO
  ENDDO
  #ifdef SX4
!cdir nodep
  #endif
  DO JSP=KSTA,KEND
    ZSP(JSP)=ZSP(JSP)-ZBDT*PSPSPG(JSP)
  ENDDO

!*       1.2  Solve Helmholtz equation

  CALL SIPTPAD(1,NFLEVG,ZWORK,PSPSVDG,ZSNHP,ZST,ZSP,ISPCOL)

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)+ZWORK(JLEV,JSP)*RSTRET*RSTRET
      ZWORK(JLEV,JSP)=0.0_JPRB
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZSRHS(JLEV,JSP)=ZSRHS(JLEV,JSP)+&
       & PSPDIVG(JLEV,JSP) /&
       & (1.0_JPRB- ZBTCM*RLEPDIM(ISP))  
      PSPDIVG(JLEV,JSP)=0.0_JPRB
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)+ZSRHS(JLEV,JSP)&
       & *RD*ZCC*SITR*ZBDT*ZBDT*RLEPDIM(ISP)  
      ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)-ZSRHS(JLEV,JSP)&
       & *SITR*ZBDT*ZBDT*RLEPDIM(ISP)  
      ZR1D(JLEV,JSP)=ZR1D(JLEV,JSP)+ZSRHS(JLEV,JSP)
      ZSRHS(JLEV,JSP)=0.0_JPRB
    ENDDO
  ENDDO

  CALL SIGAMAD(1,NFLEVG,ZWORK,PSPSVDG,ZSP,ISPCOL)
  DO JSP=KSTA,KEND
    ZSP(JSP) = 0.0_JPRB
  ENDDO

!        Current space --> vertical eigenmodes space.

  DO JSP=KSTA,KEND,4
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    INBMATP=2*MIN(1,IM)+2
    CALL MXMAOP(SIEHEL(1,1,ISP),NFLEVG,1,PSPSVDG(1,JSP),1,&
     & NFLEVG,ZSRHS(1,JSP),1,NFLEVG,NFLEVG,&
     & NFLEVG,INBMATP)  
  ENDDO

  PSPSVDG(:,:)=0.0_JPRB

!*      1.1  Computes right-hand side of Helmholtz equation

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)-ZSRHS(JLEV,JSP)*ZBTCMH*(SITR/SITRA)
      ZSVED(JLEV,JSP)=ZSVED(JLEV,JSP)+ZSRHS(JLEV,JSP)
      ZSRHS(JLEV,JSP)=ZSRHS(JLEV,JSP)*ZBTCMH*(SITR/SITRA)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)*RCVD*ZRRT
      ZR2D(JLEV,JSP)=ZR2D(JLEV,JSP)+ZSVED(JLEV,JSP)*&
       & (1.0_JPRB-ZBTCM*RLEPDIM(ISP))  
      ZSVED(JLEV,JSP)=0.0_JPRB
    ENDDO
  ENDDO
  CALL SEVEAD (1,NFLEVG,ZST,ZWORK,ISPCOL)
  CALL SITNUAD(1,NFLEVG,ZR1D,ZST,ZSP,ISPCOL)
  CALL SEVEAD (1,NFLEVG,ZR1D,ZSRHS,ISPCOL)
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      PSPSVDG(JLEV,JSP)=PSPSVDG(JLEV,JSP)+ZR2D(JLEV,JSP)
      ZSVED(JLEV,JSP)=ZSVED(JLEV,JSP)-ZR2D(JLEV,JSP)*ZBDT
      ZSDIV(JLEV,JSP)=ZSDIV(JLEV,JSP)+ZR1D(JLEV,JSP)
      ZR2D(JLEV,JSP)=0.0_JPRB
      ZR1D(JLEV,JSP)=0.0_JPRB
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      PSPDIVG(JLEV,JSP)=PSPDIVG(JLEV,JSP)+ZSDIV(JLEV,JSP)
      ZSDIV(JLEV,JSP)=-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO

  CALL SIDDAD(1,NFLEVG,ZSDIV,ZSVED,PSPSPDG,PSPTG,PSPSPG,ISPCOL)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSIAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNHSIAD
