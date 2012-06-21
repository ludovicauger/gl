      SUBROUTINE EXTGPF(KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                  PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
     &                  KPCKF,KEXPB,PREAL)

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NPROMA
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NLOEN

#ifdef DOC

!**** *EXTGPF*  - extracts 2-D fields from gridpoint file

!     Purpose.
!     --------
!     Write out the model level fileds of the model
!     gridpoint buffer. Performs a transpose from ordering by the
!     NPROMA based packets used in the gridpoint calculations
!     to an ordering by fields. The result is in the form of an
!     array PREAL dimensioned PREAL(NDLON*(NDGL+2),KFIELDS) containing
!     the extracted fields stored from the north pole to the south
!     (poles excluded) stored in a compact way taking into
!     account the reduced grid. The result is suitable for being
!     fed directly to the output routines (FAIENC) or grib packing
!     routines (GRIBEX)

!**   Interface.
!     ----------
!        *CALL* *EXTGPF(...)

!        Explicit arguments :
!        --------------------

!        KFIELDS   - number of fields to be extracted from wrk file
!        KGP       - number of fields in wrk file
!        KIOGP     - MIO file reference number
!        KIOBFGP   - number of buffers for IO
!        KBLIOGP   - buffer length for IO
!        LDIOGP    - .TRUE. for real IO
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KLENGPB   - lenght of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        KFLDPTP   - array of field pointers for extraction
!        KSTAF     - first field to be extracted
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing
!        PREAL     - extracted fields (output)

!        Implicit arguments :      None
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
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-01
!        M.Hamrud : 95-10-15 Interface block
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         -> polar values are not computed and stored any longer, only
!            non polar values are stored in the elements 1 to NGPTOTG of PREAL.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTEGER,INTENT(IN)  :: KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP
      LOGICAL,INTENT(IN)  :: LDIOGP
      INTEGER,INTENT(IN)  :: KLENGPB,KSTAF,KPCKF,KEXPB
      INTEGER,INTENT(IN)  :: KSTAGPB(NDGSA:NSLBR),KFLDPTP(KGP)
      REAL   ,INTENT(IN)  :: PGPBUF(:)
!     * first dimension of PREAL is kept to NDLON*(NDGL+2) for consistency with
!       routines calling EXTGPF, but the useful dimension is actually NGPTOTG.
      REAL   ,INTENT(OUT) :: PREAL(NDLON*(NDGL+2),KFIELDS)

! === END OF INTERFACE BLOCK ===


      REAL ZGPP(NPROMA,KGP)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT
      IF(LDIOGP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
        CALL MIOSREC(KIOGP,IREADS,0,IMAXRECS,0,0)
      ENDIF

      INDEX=0

      PACKETS_LOOP : DO JJPCT=NDGSA,NSLBR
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

          LATITUDE_LOOP : DO JGL =IGLST,IGLEN
            IROF=NSTABUF(JGL)
            LONGITUDE_LOOP : DO JLON=1,NLOEN(JGL)
              IROF=IROF+1
              FIELD_LOOP : DO JF=1,KFIELDS
                PREAL(INDEX+JLON,JF)=ZGPP(IROF,KFLDPTP(JF+KSTAF-1))
              ENDDO FIELD_LOOP
            ENDDO LONGITUDE_LOOP
            INDEX=INDEX+NLOEN(JGL)
          ENDDO LATITUDE_LOOP

        ENDIF
      ENDDO PACKETS_LOOP

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXTGPF
