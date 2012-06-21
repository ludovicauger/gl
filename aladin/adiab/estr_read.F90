SUBROUTINE ESTR_READ(KST,KEND,PGPNH,&
 & PCU1,PCV1,PCT1,&
 & PCPD1,PCVD1,PCSP1 )  

!**** *ESTR_READ* - Copy of stranger "Y" - lagged part if SL scheme

!     Purpose.
!     --------
!          The "Y" term is ready in CPGLAG if SL, copy of it to GPNH bufr
!**   Interface.
!     ----------

!        Explicit arguments :  KST    : start of work
!        --------------------  KEND   : end of work

!        Implicit arguments :
!        --------------------

!        Method.
!        -------

!        Externals.
!        ----------
!             SC2RDG
!             SC2WRG
!             Called by CPGLAG

!        Reference.
!        ----------

!        Author.
!        -------
!        J.Vivoda, 01-2002
!     ------------------------------------------------------------------

!        Modifications.
!        --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFGPNH, NFTHER
USE YOMCT0   , ONLY : LNHDYN

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPNH(NPROMA,NFGPNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCU1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCV1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCPD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCVD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCSP1(NPROMA) 
INTEGER(KIND=JPIM) :: JLEV, JROF
INTEGER(KIND=JPIM) :: IGPNH,IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW 
INTEGER(KIND=JPIM) :: IGPNH_U, IGPNH_V, IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "estr_pointers.intfb.h"

!     ------------------------------------------------------------------

!     1. Read in GPNH buffer

IF (LHOOK) CALL DR_HOOK('ESTR_READ',0,ZHOOK_HANDLE)
CALL ESTR_POINTERS(IGPNH,IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW,&
 & IGPNH_U, IGPNH_V, IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP &
 & )  

!     ------------------------------------------------------------------

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    IF( NFLEVG> 1)THEN
      PCU1(JROF,JLEV) = PGPNH(JROF,JLEV+IGPNH_U-1)
      PCV1(JROF,JLEV) = PGPNH(JROF,JLEV+IGPNH_V-1)
    ENDIF
    IF( NFTHER>0 )THEN
      PCT1(JROF,JLEV) = PGPNH(JROF,JLEV+IGPNH_T-1)
    ENDIF
    IF( LNHDYN )THEN
      PCPD1(JROF,JLEV) = PGPNH(JROF,JLEV+IGPNH_PD-1)
      PCVD1(JROF,JLEV) = PGPNH(JROF,JLEV+IGPNH_VD-1)
    ENDIF
  ENDDO
ENDDO

DO JROF=KST,KEND
  PCSP1(JROF)=PGPNH(JROF,IGPNH_SP)
ENDDO

IF (LHOOK) CALL DR_HOOK('ESTR_READ',1,ZHOOK_HANDLE)
END SUBROUTINE ESTR_READ
