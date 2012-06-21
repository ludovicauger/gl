SUBROUTINE ESTRCPL(KST,KEND,KSTC,KENDC,KSTGLO,KPCT,PE3Y &
    &, PCU1,PCV1,PCT1 &
    &, PCPD1,PCVD1,PCSP1 )

!**** *ESTRCPL* - Copy of stranger "Y" - lagged part if SL scheme

!     Purpose.
!     --------
!          The "Y" term is ready in CPGLAG if SL, copy of it to GPNH bufr
!**   Interface.
!     ----------

!        Explicit arguments :  KST    : start of work
!        --------------------  KEND   : end of work
!                              KSTC   : starting index of the buffer
!                              KENDC  : ending index of the buffer
!                              KSTGLO : global offset in message passing v.
!                              KPCT   : working packet
!                              PE3Y   : stranger Y

!        Implicit arguments :
!        --------------------

!        Method.
!        -------
!             Read GPNH buffer, replace Y-term by PE3Y and write out buffer

!        Externals.
!        ----------
!             SC2RDG
!             SC2WRG
!             Called by CPGLAG

!        Reference.
!        ----------

!        Author.
!        -------
!        R. BUBNOVA  AND M. JANOUSEK:  CNRM/GMAP/EXT

!        Original : March 1996
!        Modified : May   1997: by R. Bubnova: adaptation to lmessp=.T.
!                 : June  1998: by P. Le Moigne: call to sc2rdg and sc2wrg
!                 : October 2000 by C. Fischer: gridpoint_buffer type for CY23
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXX keys)
!    R. El Khatib : 01-12-06 Cleaning sm variables
!     ------------------------------------------------------------------

!        Modifications.
!        --------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NFGPNH
USE YEMIOS   , ONLY : NPCKFGN  ,NEXPBGN
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMCT0   , ONLY : LNHDYN,  LPC_OLD, LPC_NOTR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KENDC
INTEGER_M :: KPCT
INTEGER_M :: KST
INTEGER_M :: KSTC
INTEGER_M :: KSTGLO




REAL_B :: PE3Y (NPROMA,NFLEVG)

REAL_B :: PCU1 (NPROMA,NFLEVG)
REAL_B :: PCV1 (NPROMA,NFLEVG)
REAL_B :: PCT1 (NPROMA,NFLEVG)
REAL_B :: PCPD1(NPROMA,NFLEVG)
REAL_B :: PCVD1(NPROMA,NFLEVG)
REAL_B :: PCSP1(NPROMA)

REAL_B :: ZGPNH(NPROMA,NFGPNH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF
INTEGER_M :: IGPNH,IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW 
INTEGER_M :: IGPNH_U, IGPNH_V, IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP

!     LOCAL LOGICAL SCALARS


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE
!     ------------------------------------------------------------------

!     1. Read in GPNH buffer

CALL ESTR_POINTERS(IGPNH,IGPN3Y,IGPNRR,IGPNGL,IGPNGM,IGPNWW &
     &,IGPNH_U, IGPNH_V, IGPNH_T, IGPNH_PD, IGPNH_VD, IGPNH_SP &
     &)

IF( LPC_OLD.AND.LNHDYN)THEN
  CALL SC2RDG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,ZGPNH)
ELSE
  ZGPNH = _ZERO_ 
ENDIF

!     ------------------------------------------------------------------

!     2. Replace relevant part of GPNH by PE3Y

IF( LPC_OLD.AND.LNHDYN )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZGPNH(JROF,JLEV+IGPN3Y-1)=PE3Y(JROF,JLEV)
    ENDDO
  ENDDO
ELSEIF( LPC_NOTR )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      ZGPNH(JROF,JLEV+IGPNH_U-1)=PCU1(JROF,JLEV)
      ZGPNH(JROF,JLEV+IGPNH_V-1)=PCV1(JROF,JLEV)
      ZGPNH(JROF,JLEV+IGPNH_T-1)=PCT1(JROF,JLEV)
    ENDDO
  ENDDO

  IF( LNHDYN )THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        ZGPNH(JROF,JLEV+IGPNH_PD-1)=PCPD1(JROF,JLEV)
        ZGPNH(JROF,JLEV+IGPNH_VD-1)=PCVD1(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  DO JROF=KST,KEND
     ZGPNH(JROF,IGPNH_SP)=PCSP1(JROF)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!     3. Write out GPNH

CALL SC2WRG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,ZGPNH)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESTRCPL
