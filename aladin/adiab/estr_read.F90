SUBROUTINE ESTR_READ(KST,KEND,PGPNH &
    &, PCU1,PCV1,PCT1 &
    &, PCPD1,PCVD1,PCSP1 )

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


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFGPNH, NFTHER
USE YOMCT0   , ONLY : LNHDYN

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M,INTENT(IN) :: KEND
INTEGER_M,INTENT(IN) :: KST
REAL_B,INTENT(IN) :: PGPNH(NPROMA,NFGPNH)

REAL_B,INTENT(OUT) :: PCU1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCV1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCT1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCPD1(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCVD1(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCSP1(NPROMA)


!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF
INTEGER_M :: IGPNH,IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW 
INTEGER_M :: IGPNH_U, IGPNH_V, IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP

!     ------------------------------------------------------------------

!     1. Read in GPNH buffer

CALL ESTR_POINTERS(IGPNH,IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW &
     &,IGPNH_U, IGPNH_V, IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP &
     &)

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

RETURN
END SUBROUTINE ESTR_READ
