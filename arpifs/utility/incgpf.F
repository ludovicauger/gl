      SUBROUTINE INCGPF(KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                  PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
     &                  KPCKF,KEXPB,PREAL)

!**** *INCGPF*  - include 2-D fields into array/workfile

!     Purpose.
!     --------
!     Write in model fields into the model gridpoint buffer. 
!     Performs a transpose from ordering by fields to an ordering by the
!     NPROMA based packets used in the gridpoint calculations.
!     Warning : it is considered that PREAL never contain polar values.

!**   Interface.
!     ----------
!        *CALL* *INCGPF(KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
!                       PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
!                       KPCKF,KEXPB,PREAL)  

!        Explicit arguments :     
!        --------------------

!        KFIELDS   - number of fields to include into wrk file
!        KGP       - number of fields in wrk file
!        KIOGP     - MIO file reference number
!        KIOBFGP   - number of buffers for IO
!        KBLIOGP   - buffer length for IO
!        LDIOGP    - .TRUE. for real IO
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KLENGPB   - lenght of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        KFLDPTP   - array of field pointers for inclusion
!        KSTAF     - first field to be included
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing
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
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LELAM
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NPROMA
      USE YOMGEM   , ONLY : NLOEN
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR

      IMPLICIT LOGICAL(L)
      INTEGER KSTAGPB(NDGSA:NSLBR),KFLDPTP(KGP)
!     * first dimension of PREAL is kept to NDLON*(NDGL+2) for consistency with
!       routines calling INCGPF, but the useful dimension is actually NGPTOTG.
      REAL PREAL(NDLON*(NDGL+2),KFIELDS)
      REAL ZFIELD(0:NDLSM,KFIELDS,NDGSA:NDGEN)
      REAL PGPBUF(KLENGPB)
      REAL ZGPP(NPROMA,KGP)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

!     Find start index : 
      IINDEX=0
!     Find first and last latitudes : 
      IDEB=1
      IFIN=NDGL

      DO JF=1,KFIELDS

!     Memory transfer : 
        INDEX=IINDEX
        DO JGL=IDEB,IFIN
          DO JLON=1,NLOEN(JGL)
            ZFIELD(JLON,JF,JGL)=PREAL(INDEX+JLON,JF)
          ENDDO 
          INDEX=INDEX+NLOEN(JGL)
        ENDDO

!     Meridional extension :  
        DO JGL=IDEB,IFIN
          ZFIELD(0,JF,JGL)=ZFIELD(NLOEN(JGL),JF,JGL)
          ZFIELD(NLOEN(JGL)+1,JF,JGL)=ZFIELD(1,JF,JGL)
          ZFIELD(NLOEN(JGL)+2,JF,JGL)=ZFIELD(2,JF,JGL)
        ENDDO

      ENDDO


!*       2.    COPY FROM FIELD FORMAT TO NPROMA FORMAT
!              ---------------------------------------
      IF(LDIOGP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
        CALL MIOSREC(KIOGP,IREADS,0,IMAXRECS,0,0)
      ENDIF

      DO JJPCT=NDGSA,NSLBR
        IF(NSLBCT(3,JJPCT).EQ.1) THEN
          IPCT=JJPCT
          IGL1=NSLBCT(1,IPCT)
          IGL2=NSLBCT(2,IPCT)
          IGLST=MAX(1,IGL1)
          IGLEN=MIN(NDGL,IGL2)
          IST=NCIST(IGLST)
          IEND=NCIEND(IGLEN)
          CALL SC2RDG(NPROMA,IPCT,KGP,KIOGP,NDGSA,
     &     PGPBUF,KLENGPB,KSTAGPB(IPCT),1,LDIOGP,
     &     IST,IEND,KPCKF,KEXPB,ZGPP)
          DO JF=1,KFIELDS
            IROF=NSTABUF(IGLST)-1
            DO JGL =IGLST,IGLEN
              DO JLON=0,NLOEN(JGL)+2
                IROF=IROF+1
                ZGPP(IROF,KFLDPTP(JF+KSTAF-1))=ZFIELD(JLON,JF,JGL)
              ENDDO
            ENDDO
          ENDDO
          CALL SC2WRG(NPROMA,IPCT,KGP,KIOGP,NDGSA,
     &     PGPBUF,KLENGPB,KSTAGPB(IPCT),1,LDIOGP,
     &     IST,IEND,KPCKF,KEXPB,ZGPP)


        ENDIF
      ENDDO


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE INCGPF
