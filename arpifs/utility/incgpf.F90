SUBROUTINE INCGPF(KFIELDS,PGPBUF,KFLDPTP,KSTAF,PREAL)

!**** *INCGPF*  - include 2-D fields into array/workfile

!     Purpose.
!     --------
!     Write model fields into a model gridpoint buffer. 
!     Performs a transpose from ordering by fields to an ordering by the
!     NPROMA based packets used in the gridpoint calculations.

!**   Interface.
!     ----------
!        *CALL* *INCGPF(..)

!        Explicit arguments :     
!        --------------------

!        KFIELDS   - number of fields to include into wrk file
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KFLDPTP   - array of field pointers for inclusion
!        KSTAF     - first field to be included
!        PREAL     - included fields (output)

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
!        Original : 95-07-19
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         -> polar values are not computed and stored any longer, only
!            non polar values are stored in the elements 1 to NGPTOTG of PREAL,
!            only non polar values are written on PGPBUF.
!        Modified 98-12-15 by R. El Khatib : Poles aspect fully removed
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLL    ,NDGSAL   ,NDGENL   ,NDLON    ,&
            &NDLSM    ,NPROMA
USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,&
            &NSLBR    ,NLATPBF
USE YOMCT0   , ONLY : LMESSP
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer


IMPLICIT NONE


TYPE(gridpoint_buffer), INTENT(INOUT) :: PGPBUF
INTEGER_M, INTENT(IN)  :: KFIELDS, KSTAF
INTEGER_M, INTENT(IN)  :: KFLDPTP(PGPBUF%IFIELDS)
REAL_B,    INTENT(IN)  :: PREAL(NGPTOT,KFIELDS)

REAL_B :: ZFIELD(0:NDLSM,KFIELDS,NDGLL)
REAL_B :: ZGPP(NPROMA,PGPBUF%IFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IGL1, IGL2, IGLEN, IGLST, IMAXRECS,&
             &INDEX, IPCT, IREADS, IROF, IST, JF, JGL, &
             &JJPCT, JKGLO, JLON, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (LMESSP) THEN

!*       1.    COPY FROM LOCAL FIELD FORMAT TO NPROMA FORMAT
!              ---------------------------------------------

  IST=1
  IPCT=NLATPBF(1)
  DO JKGLO=1,NGPTOT,NPROMA
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IF (KFIELDS /= PGPBUF%IFIELDS) THEN
!           Read the fields that will not be overwritten
      CALL SC2RDG(PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
    ENDIF
    DO JF=1,KFIELDS
      DO JROF=IST,IEND
        ZGPP(JROF,KFLDPTP(JF))=PREAL(JROF+JKGLO-1,JF)
      ENDDO
    ENDDO
    CALL SC2WRG(PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  ENDDO

ELSE

!*       2.1   PREPARATIONS.
!             --------------

  DO JF=1,KFIELDS

!         Memory transfer : 
    INDEX=0
    DO JGL=1,NDGLL
      DO JLON=1,NLOENG(JGL)
        ZFIELD(JLON,JF,JGL)=PREAL(INDEX+JLON,JF)
      ENDDO
      INDEX=INDEX+NLOENG(JGL)
    ENDDO

!         Meridional extension :  
    DO JGL=1,NDGLL
      ZFIELD(0,JF,JGL)=ZFIELD(NLOENG(JGL),JF,JGL)
      ZFIELD(NLOENG(JGL)+1,JF,JGL)=ZFIELD(1,JF,JGL)
      ZFIELD(NLOENG(JGL)+2,JF,JGL)=ZFIELD(2,JF,JGL)
    ENDDO

  ENDDO


!*       2.2   COPY FROM FIELD FORMAT TO NPROMA FORMAT
!              ---------------------------------------


  DO JJPCT=NDGSAL,NSLBR
    IF(NSLBCT(3,JJPCT) == 1) THEN
      IPCT=JJPCT
      IGL1=NSLBCT(1,IPCT)
      IGL2=NSLBCT(2,IPCT)
      IGLST=MAX(1,IGL1)
      IGLEN=MIN(NDGLL,IGL2)
      IST=NCIST(IGLST)
      IEND=NCIEND(IGLEN)
      IF (KFIELDS /= PGPBUF%IFIELDS) THEN
!             Read the fields that will not be overwritten
        CALL SC2RDG(PGPBUF,IPCT,1,IST,IEND,ZGPP)
      ENDIF
      DO JF=1,KFIELDS
        IROF=NSTABUF(IGLST)-1
        DO JGL =IGLST,IGLEN
          DO JLON=0,NLOENG(JGL)+2
            IROF=IROF+1
            ZGPP(IROF,KFLDPTP(JF+KSTAF-1))=ZFIELD(JLON,JF,JGL)
          ENDDO
        ENDDO
      ENDDO
      CALL SC2WRG(PGPBUF,IPCT,1,IST,IEND,ZGPP)
    ENDIF
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE INCGPF
