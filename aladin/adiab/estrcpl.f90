SUBROUTINE ESTRCPL(KST,KEND,KSTC,KENDC,KSTGLO,KPCT,PE3Y)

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
!     ------------------------------------------------------------------

!        Modifications.
!        --------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA   ,NFGPNH
USE YEMIOS   , ONLY : NIOGPNH  ,NPCKFGN  ,NEXPBGN
USE YEMGNHB  , ONLY : NLENGNB  ,GPNHBUF  ,NSTAGNB


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KENDC
INTEGER_M :: KPCT
INTEGER_M :: KST
INTEGER_M :: KSTC
INTEGER_M :: KSTGLO




REAL_B :: PE3Y (NPROMA,NFLEVG)

REAL_B :: ZGPNH(NPROMA,NFGPNH)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGPNH, JLEV, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLIOGPN


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE
!     ------------------------------------------------------------------

!     1. Read in GPNH buffer

IGPNH= 1
LLIOGPN = .FALSE.

CALL SC2RDG(NPROMA,KPCT,NFGPNH,NIOGPNH,NDGSA &
 &,GPNHBUF,NLENGNB,NSTAGNB(KPCT),KSTGLO,LLIOGPN &
 &,KSTC,KENDC,NPCKFGN,NEXPBGN,ZGPNH(1,IGPNH))

!     ------------------------------------------------------------------

!     2. Replace relevant part of GPNH by PE3Y

!      N.B.: Rather simple assignement to ZGPNH here thanks to the fact
!            that Y-term is within GPNH as the first field. To be more
!            general one should write ZGPNH(JROF,JLEV+IGP3Y-1)=...

DO JLEV=1,NFLEVG
  DO JROF=KST,KEND
    ZGPNH(JROF,JLEV)=PE3Y(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!     3. Write out GPNH

CALL SC2WRG(NPROMA,KPCT,NFGPNH,NIOGPNH,NDGSA &
 &,GPNHBUF,NLENGNB,NSTAGNB(KPCT),KSTGLO,LLIOGPN &
 &,KSTC,KENDC,NPCKFGN,NEXPBGN,ZGPNH(1,IGPNH))

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESTRCPL
