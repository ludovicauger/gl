SUBROUTINE ESPNHSI(CDCONF,KSTA,KEND,LDONEM,&
 & PSPDIVG,PSPTG,PSPSPG,&
 & PSPSPDG,PSPSVDG,PSPSVDAUXG)  

!**** *ESPNHSI* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN

!     Purpose.
!     --------
!       Compute the celebrated spectral part of the equations:
!        semi-implicit correction for NH model

!**   Interface.
!     ----------
!        *CALL* *ESPNHSI(...)

!        Explicit arguments :  CDCONF    - configuration of work (see doc.)
!        --------------------  KSTA      - first column processed
!                              KEND      - last column processed
!                              LDONEM    - T if only one m if processed
!                              PSPDIVG   - divergence columns
!                              PSPTG     - temperature columns
!                              PSPSPG    - surface pressure
!                              PSPSPDG   - nhs pressure departure col.
!                              PSPSVDG   - nhs vertical divergence col.
!                              PSPSVDAUXG- nhs auxiliary vert.divergence col.

!     Method.
!     -------
!       There is a great description in ESPCM

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Sylvie Malardel (original, March 1992)
!        Karim YESSAD (Feb 2005, moving the NH SI scheme part in ESPNHSI)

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
USE YOMDYNA  , ONLY : NVDVAR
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSVDAUXG(NFLEVG,KSTA:KEND) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)

REAL(KIND=JPRB) :: ZSVED(NFLEVG,KSTA:KEND),  ZR1D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSNHP(NFLEVG,KSTA:KEND),  ZR2D (NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSRHS(NFLEVG,KSTA:KEND),  ZWORK(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZBDT, ZBTCM, ZBTCMH, ZCC, ZRRT

INTEGER(KIND=JPIM) :: IM, IN, INBMATP, IOFF, ISP, ISPCOL, JLEV, JSP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.intfb.h"
#include "seve.intfb.h"
#include "sidd.intfb.h"
#include "sigam.intfb.h"
#include "siptp.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSI',0,ZHOOK_HANDLE)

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

!*      1.1  Computes right-hand side of Helmholtz equation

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

  CALL SIDD(1,NFLEVG,ZSDIV,ZSVED,PSPSPDG,PSPTG,PSPSPG,ISPCOL)

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZSDIV(JLEV,JSP)=PSPDIVG(JLEV,JSP)-ZBDT*RLEPDIM(ISP)*ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZR2D (JLEV,JSP)=PSPSVDG(JLEV,JSP)-ZBDT*ZSVED(JLEV,JSP)
      ZR1D (JLEV,JSP)=ZSDIV(JLEV,JSP)
    ENDDO
  ENDDO
  CALL SEVE (1,NFLEVG,ZR1D,ZSRHS,ISPCOL)
  CALL SITNU(1,NFLEVG,ZR1D,ZST,ZSP,ISPCOL)
  CALL SEVE (1,NFLEVG,ZST,ZWORK,ISPCOL)
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZWORK(JLEV,JSP)=ZWORK(JLEV,JSP)*RCVD*ZRRT
      ZSVED(JLEV,JSP)=ZR2D(JLEV,JSP)-ZBTCM*ZR2D(JLEV,JSP)*RLEPDIM(ISP)
    ENDDO
  ENDDO
  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZSRHS(JLEV,JSP)=ZBTCMH*(SITR/SITRA)*&
       & (ZSRHS(JLEV,JSP)-ZWORK(JLEV,JSP))+&
       & ZSVED(JLEV,JSP)  
    ENDDO
  ENDDO

!*       1.2  Solve Helmholtz equation

!        Current space --> vertical eigenmodes space.

  DO JSP=KSTA,KEND,4
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    INBMATP=2*MIN(1,IM)+2
    CALL MXMAOP(SIEHEL(1,1,ISP),1,NFLEVG,ZSRHS(1,JSP),1,&
     & NFLEVG,PSPSVDG(1,JSP),1,NFLEVG,NFLEVG,&
     & NFLEVG,INBMATP)  
  ENDDO

  DO JSP=KSTA,KEND
    ZSP(JSP) = 0.0_JPRB
  ENDDO
  CALL SIGAM(1,NFLEVG,ZWORK,PSPSVDG,ZSP,ISPCOL)

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      IN=NVALUE(JSP+IOFF)
      IM=MVALUE(JSP+IOFF)
      ISP=NPME(IM)+IN
      ZSRHS(JLEV,JSP)=(PSPSVDG(JLEV,JSP)*RD*ZCC &
       & -ZWORK(JLEV,JSP))*SITR*ZBDT*ZBDT*&
       & RLEPDIM(ISP)+ZR1D(JLEV,JSP)  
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
      PSPDIVG(JLEV,JSP)=ZSRHS(JLEV,JSP) /(1.0_JPRB- ZBTCM*RLEPDIM(ISP))
    ENDDO
  ENDDO

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZWORK(JLEV,JSP)=PSPDIVG(JLEV,JSP)*RSTRET*RSTRET
    ENDDO
  ENDDO

  CALL SIPTP(1,NFLEVG,ZWORK,PSPSVDG,ZSNHP,ZST,ZSP,ISPCOL)

  IF (NVDVAR == 4) THEN
    DO JLEV=1,NFLEVG
      #ifdef SX4
!cdir nodep
      #endif
      DO JSP=KSTA,KEND
        PSPSVDAUXG(JLEV,JSP)=PSPSVDAUXG(JLEV,JSP)+PSPSVDG(JLEV,JSP)
      ENDDO
    ENDDO
  ENDIF

!*       1.3  Increment Temperature and surface pressure

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      PSPTG (JLEV,JSP) =PSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)
      PSPSPDG(JLEV,JSP)=PSPSPDG(JLEV,JSP)-ZBDT*ZSNHP(JLEV,JSP)
    ENDDO
  ENDDO
  #ifdef SX4
!cdir nodep
  #endif
  DO JSP=KSTA,KEND
    PSPSPG(JSP)=PSPSPG(JSP)-ZBDT*ZSP(JSP)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPNHSI',1,ZHOOK_HANDLE)
END SUBROUTINE ESPNHSI
