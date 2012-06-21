SUBROUTINE ESPCSIAD(CDCONF,KSTA,KEND,LDONEM,&
 & PSPDIVG,PSPTG,PSPSPG)  

!**** *ESPCSIAD* - SPECTRAL SPACE COMPUTATIONS FOR ALADIN - ADJOINT
!                  SI SCHEME FOR HYDROSTATIC MODEL

!     Purpose.
!     --------
!       Compute the adjoint of the celebrated spectral part of the equations:
!        semi-implicit correction for hydrostatic model

!**   Interface.
!     ----------
!        *CALL* *ESPCSIAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KSTA   - first column processed
!                              KEND   - last column processed
!                              LDONEM - T if only one m if processed
!                              PSPDIVG- sens. to divergence - columns
!                              PSPTG  - sens. to temperature - columns
!                              PSPSPG - sens. to surface pressure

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
!        Karim YESSAD (Feb 2005, moving the hydrostatic SI part in ESPCSIAD)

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
#include "sigamad.intfb.h"
#include "sitnuad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSIAD',0,ZHOOK_HANDLE)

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
  ZSP   = 0.0_JPRB
  ZSDIV = 0.0_JPRB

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

  DO JLEV=1,NFLEVG
    #ifdef SX4
!cdir nodep
    #endif
    DO JSP=KSTA,KEND
      ZST(JLEV,JSP)=ZST(JLEV,JSP)-ZBDT*PSPTG(JLEV,JSP)*(RSTRET*RSTRET)
    ENDDO
  ENDDO
  #ifdef SX4
!cdir nodep
  #endif
  DO JSP=KSTA,KEND
    ZSP(JSP)=ZSP(JSP)-ZBDT*PSPSPG(JSP)*(RSTRET*RSTRET)
  ENDDO

!*       1.2  Solve Helmholtz equation

  CALL SITNUAD(1,NFLEVG,PSPDIVG,ZST,ZSP,ISPCOL)

!        Current space --> vertical eigenmodes space.

  DO JSP=KSTA,KEND,4
    IN=NVALUE(JSP+IOFF)
    IM=MVALUE(JSP+IOFF)
    ISP=NPME(IM)+IN
    INBMATP=2*MIN(1,IM)+2
    CALL MXMAOP(SIEHEL(1,1,ISP),NFLEVG,1,PSPDIVG(1,JSP),1,&
     & NFLEVG,ZSDIV(1,JSP),1,NFLEVG,NFLEVG,&
     & NFLEVG,INBMATP)  
  ENDDO

  PSPDIVG(:,:)=0.0_JPRB

!*      1.1  Computes right-hand side of Helmholtz equation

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

  CALL SIGAMAD(1,NFLEVG,ZSDIV,PSPTG,PSPSPG,ISPCOL)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPCSIAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPCSIAD
