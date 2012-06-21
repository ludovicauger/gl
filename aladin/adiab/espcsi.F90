SUBROUTINE ESPCSI(CDCONF,KSTA,KEND,LDONEM,&
 & PSPDIVG,PSPTG,PSPSPG)  

!**** *ESPCSI* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN
!                 SEMI-IMPLICIT SCHEME (HYDROSTATIC MODEL)

!     Purpose.
!     --------
!       Compute the celebrated spectral part of the equations:
!        semi-implicit correction for hydrostatic model

!**   Interface.
!     ----------
!        *CALL* *ESPCSI(...)

!        Explicit arguments :  CDCONF    - configuration of work (see doc.)
!        --------------------  KSTA      - first column processed
!                              KEND      - last column processed
!                              LDONEM    - T if only one m if processed
!                              PSPDIVG   - divergence columns
!                              PSPTG     - temperature columns
!                              PSPSPG    - surface pressure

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
!        Karim YESSAD (Feb 2005, moving the hydrostatic SI part in ESPCSI)

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP    , ONLY : MYSETV   ,NPTRSV   ,NPTRSVF  
USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL
USE YOMDYN   , ONLY : TDT      ,BETADT   ,VESL     ,XIDT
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

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZST(NFLEVG,KSTA:KEND)
REAL(KIND=JPRB) :: ZSP(KSTA:KEND)
REAL(KIND=JPRB) :: ZBDT

INTEGER(KIND=JPIM) :: IM, IN, INBMATP, IOFF, ISP, ISPCOL, JLEV, JSP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "mxmaop.intfb.h"
#include "sigam.intfb.h"
#include "sitnu.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSI',0,ZHOOK_HANDLE)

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

  CALL SIGAM(1,NFLEVG,ZSDIV,PSPTG,PSPSPG,ISPCOL)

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

!*       1.2  Solve Helmholtz equation

!        Current space --> vertical eigenmodes space.

  DO JSP=KSTA,KEND,4
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    INBMATP=2*MIN(1,IM)+2
    CALL MXMAOP(SIEHEL(1,1,ISP),1,NFLEVG,ZSDIV(1,JSP),1,&
     & NFLEVG,PSPDIVG(1,JSP),1,NFLEVG,NFLEVG,&
     & NFLEVG,INBMATP)  
  ENDDO

  CALL SITNU(1,NFLEVG,PSPDIVG,ZST,ZSP,ISPCOL)

!*       1.3  Increment Temperature and surface pressure

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      PSPTG(JLEV,JSP)=PSPTG(JLEV,JSP)-ZBDT*ZST(JLEV,JSP)*(RSTRET*RSTRET)
    ENDDO
  ENDDO
  #ifdef SX4
!cdir nodep
  #endif
  DO JSP=KSTA,KEND
    PSPSPG(JSP)=PSPSPG(JSP)-ZBDT*ZSP(JSP)*(RSTRET*RSTRET)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSI',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCSI
