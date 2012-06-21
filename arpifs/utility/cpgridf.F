      SUBROUTINE CPGRIDF(KIOOUT,KIOIN,KGP,PBIN,PBOUT,KLENBUF,KSTABUF,
     &                   LDIOIN,LDIOOUT,KPCKFGP,KEXPBGP)

!**** *CPGRIDF*  - copy grid point fields

!     Purpose.
!     --------
!        To copy a grid point buffer/workfile on another buffer/workfile. 

!**   Interface.
!     ----------
!        *CALL* *CPGRIDF

!        Explicit arguments :      
!        --------------------

!             KIOOUT  : wrkfile number to copy to
!             KIOIN   : wrkfile number to copy from
!             KGP     : number of fields
!             PBIN    : Buffer to copy from
!             PBOUT   : Buffer to copy to 
!             KLENBUF : Buffer length to copy
!             KSTABUF : start adresses in Buffer 
!             LDIOIN  : .TRUE. if real IO on input data
!             LDIOOUT : .TRUE. if real IO on output data
!             KPCKFGP : packing factor for IO
!             KEXPBGP : number of bits for exponent in packed data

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
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LRPOLE   ,LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NLATPBF  ,
     &            NSLBR
      USE YOMGEM   , ONLY : NGPTOT

      IMPLICIT LOGICAL(L)

      INTEGER,       INTENT(IN)  :: KIOOUT, KIOIN,KGP,KLENBUF
      INTEGER,       INTENT(IN)  :: KSTABUF(NDGSA:NSLBR)
      REAL,          INTENT(IN)  :: PBIN(KLENBUF)
      REAL,          INTENT(OUT) :: PBOUT(KLENBUF)
      LOGICAL,       INTENT(IN)  :: LDIOIN,LDIOOUT
      REAL ZGP(NPROMA,KGP)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

      IF (LMESSP) THEN

!*       1.    PREAMBLE (MESSAGE PASSING VERSION)
!              ----------------------------------

        IPCT=1

!*       2.   ADD/SUB GRID-POINT DATA

        DMPACKET_LOOP: DO JKGLO=1,NGPTOT,NPROMA
          IBL=(JKGLO-1)/NPROMA+1
          IST=1
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,KGP,KIOIN,NDGSA,PBIN,KLENBUF,
     &                KSTABUF(IPCT)+(JKGLO-1)*KGP,LDIOIN,IST,IEND,
     &                KPCKFGP,KEXPBGP,ZGP)
          CALL SC2WRG(NPROMA,IPCT,KGP,KIOOUT,NDGSA,PBOUT,KLENBUF,
     &                KSTABUF(IPCT)+(JKGLO-1)*KGP,LDIOOUT,IST,IEND,
     &                KPCKFGP,KEXPBGP,ZGP)

        ENDDO DMPACKET_LOOP

      ELSE

!*       1.    PREAMBLE (SHARED MEMORY VERSION)
!              --------------------------------

        IUSERS=1
        IMAXRECS=NDGEN-NDGSA+1
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        IF (LDIOOUT) THEN
          CALL MIOBUFR(KIOOUT,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(KIOOUT,-1,0,IMAXRECS,0,0)
        ENDIF
        IF (LDIOIN) THEN
          CALL MIOBUFR(KIOIN,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(KIOIN,-1,0,IMAXRECS,0,0)
        ENDIF


!*       2.   COPY GRID-POINT DATA

        SMPACKET_LOOP: DO JLAT=NDGSA,NSLBR

          IF(NSLBCT(3,JLAT).EQ.1) THEN
            IF(LRPOLE) THEN
              ISTROW=MAX(0,NSLBCT(1,JLAT))
              IENDROW=MIN(NDGL+1,NSLBCT(2,JLAT))
            ELSE
              ISTROW=MAX(1,NSLBCT(1,JLAT))
              IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
            ENDIF
            IPCT = NLATPBF(ISTROW)
            IST  = NCIST(ISTROW)
            IEND = NCIEND(IENDROW)
            CALL SC2RDG(NPROMA,IPCT,KGP,KIOIN,NDGSA,PBIN,KLENBUF,
     &                  KSTABUF(IPCT),LDIOIN,IST,IEND,KPCKFGP,KEXPBGP,
     &                  ZGP)
            CALL SC2WRG(NPROMA,IPCT,KGP,KIOOUT,NDGSA,PBOUT,KLENBUF,
     &                  KSTABUF(IPCT),LDIOOUT,IST,IEND,KPCKFGP,KEXPBGP,
     &                  ZGP)
          ENDIF

        ENDDO SMPACKET_LOOP

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPGRIDF
