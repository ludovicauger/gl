SUBROUTINE CPGRIDF(PBIN,PBOUT)

!**** *CPGRIDF*  - copy grid point fields

!     Purpose.
!     --------
!        To copy a grid point buffer/workfile on another buffer/workfile. 

!**   Interface.
!     ----------
!        *CALL* *CPGRIDF

!        Explicit arguments :      
!        --------------------

!             PBIN    : Buffer to copy from
!             PBOUT   : Buffer to copy to 

!        Implicit arguments :      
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
!        R. El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original   : 95-07-20
!        L. Isaksen : 96-05-05  Adapted for Message Passing
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of code under LRPOLE.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NLATPBF  ,NSLBR
USE YOMGEM   , ONLY : NGPTOT
USE YOMLUN   , ONLY : NULOUT
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEXPBGP
INTEGER_M :: KPCKFGP



TYPE(gridpoint_buffer),INTENT(IN)  :: PBIN
TYPE(gridpoint_buffer),INTENT(OUT) :: PBOUT
REAL_B :: ZGP(NPROMA,PBIN%IFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUFLEN, IEND, IENDROW, IMAXRECS, INUMB,&
             &IPCT, IST, ISTROW, IUSERS, IZBUFF, JLAT


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (PBIN%IFIELDS /= PBOUT%IFIELDS) THEN
  WRITE (NULOUT,*) 'CPGRIDF: PBIN%IFIELDS /= PBOUT%IFIELDS : ',&
                  & PBIN%IFIELDS,PBOUT%IFIELDS
  CALL ABOR1 ('CPGRIDF HAS PBIN%IFIELDS /= PBOUT%IFIELDS')
ENDIF

IF (LMESSP) THEN

!*       1.    PREAMBLE (MESSAGE PASSING VERSION)
!              ----------------------------------

  PBOUT%GPBUF(:) = PBIN%GPBUF(:)
  PBOUT%LFILLED  = .TRUE.
ELSE

!*       1.    PREAMBLE (SHARED MEMORY VERSION)
!              --------------------------------

  IUSERS=1
  IMAXRECS=NDGEN-NDGSA+1
  INUMB=1
  IZBUFF=0
  IBUFLEN=0


!*       2.   COPY GRID-POINT DATA

  SMPACKET_LOOP: DO JLAT=NDGSA,NSLBR

    IF(NSLBCT(3,JLAT) == 1) THEN
      ISTROW=MAX(1,NSLBCT(1,JLAT))
      IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
      IPCT = NLATPBF(ISTROW)
      IST  = NCIST(ISTROW)
      IEND = NCIEND(IENDROW)
      CALL SC2RDG(PBIN ,IPCT,1,IST,IEND,ZGP)
      CALL SC2WRG(PBOUT,IPCT,1,IST,IEND,ZGP)
    ENDIF

  ENDDO SMPACKET_LOOP

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPGRIDF
