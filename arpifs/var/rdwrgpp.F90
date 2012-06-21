SUBROUTINE RDWRGPP

!**** *RDWRGPP*  - reads in and writes out grid-point fields to be used
!                  in the trajectory

!     Purpose.
!     --------
!     Read in and write out the trajectory (grid-points)

!**   Interface.
!     ----------
!        *CALL* *RDWRGPP


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Florence Rabier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-12-01
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of LLPOLE and code under LRPOLE, LLPOLE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVPD     ,NGP5     ,NPH0     ,NPH5
USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
USE YOMGPPB  , ONLY : GPPBUF
USE YOMGP5B  , ONLY : GP5BUF
USE PTRGP5   , ONLY : MGP5
USE PTRGPD5  , ONLY : MGPD5
USE PTRGP0   , ONLY : MGP0
USE PTRGPD   , ONLY : MGPD


IMPLICIT NONE


REAL_B :: ZGP(NPROMA,NGP)
REAL_B :: ZGP5(NPROMA,NGP5)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IGL1, IGL2, IGLEN, IGLST, IMAXRECS,&
             &IPCT, IREADS, IST, JF, JJPCT, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------


!*       1.    COPY SURFACE FIELDS
!              -------------------

IF(NPH0 /= 0.AND. NPH5 /= 0) THEN


!*       1.2  LOOP OVER PACKETS

  DO JJPCT=NDGSA,NSLBR
    IF(NSLBCT(3,JJPCT) == 1) THEN
      IPCT = JJPCT
      IGL1 = NSLBCT(1,IPCT)
      IGL2 = NSLBCT(2,IPCT)
      IGLST = MAX(1,IGL1)
      IGLEN = MIN(NDGL,IGL2)
      IST  = NCIST(IGLST)
      IEND = NCIEND(IGLEN)

      CALL SC2RDG(GPPBUF,IPCT,1,IST,IEND,ZGP)

      DO JF=1,NGPP
        DO JROF=IST,IEND
          ZGP5(JROF,JF+MGP5-1) = ZGP(JROF,JF+MGP0-1)
        ENDDO
      ENDDO

      DO JF=1,NVPD
        DO JROF=IST,IEND
          ZGP5(JROF,JF+MGPD5-1) = ZGP(JROF,JF+MGPD-1)
        ENDDO
      ENDDO

      CALL SC2WRG (GP5BUF,IPCT,1,IST,IEND,ZGP5)
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RDWRGPP
