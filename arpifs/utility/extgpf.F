      SUBROUTINE EXTGPF(KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                  PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
     &                  KPCKF,KEXPB,PREAL)

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NPROMA
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMCT0   , ONLY : LRPOLE   ,LELAM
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
!     (including the poles) stored in a compact way taking into
!     account the reduced grid. The result is suitable for being
!     fed directly to the output routines (FAIENC) or grib packing
!     routines (GRIBEX)

!**   Interface.
!     ----------
!        *CALL* *WRMLPP(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTEGER,INTENT(IN)  :: KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP
      LOGICAL,INTENT(IN)  :: LDIOGP
      INTEGER,INTENT(IN)  :: KLENGPB,KSTAF,KPCKF,KEXPB
      INTEGER,INTENT(IN)  :: KSTAGPB(NDGSA:NSLBR),KFLDPTP(KGP)
      REAL   ,INTENT(IN)  :: PGPBUF(:)
      REAL   ,INTENT(OUT) :: PREAL(NDLON*(NDGL+2),KFIELDS)

! === END OF INTERFACE BLOCK ===


      REAL ZGPP(NPROMA,KGP)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

      LLPOLE=LRPOLE.AND.NDGSA.LE.0

!*       4.1   COPY FROM NPROMA FORMAT TO FIELD FORMAT
      IF(LDIOGP) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
        CALL MIOSREC(KIOGP,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF(LLPOLE.OR.LELAM) THEN
        INDEX=0
      ELSE
        INDEX=NLOEN(1)
      ENDIF

      PACKETS_LOOP : DO JJPCT=NDGSA,NSLBR
        IF(NSLBCT(3,JJPCT).EQ.1) THEN
          IPCT=JJPCT
          IGL1=NSLBCT(1,IPCT)
          IGL2=NSLBCT(2,IPCT)
          IF(LLPOLE) THEN
            IGLST=MAX(0,IGL1)
            IGLEN=MIN(NDGL+1,IGL2)
          ELSE
            IGLST=MAX(1,IGL1)
            IGLEN=MIN(NDGL,IGL2)
          ENDIF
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

!*       4.2   COMPUTE POLE POINTS AS MEAN OF NEAREST ROW

      IF(.NOT.LLPOLE.AND..NOT.LELAM) THEN
        IROWN=NLOEN(1)
        IROWS=INDEX-NLOEN(NDGL)
        DO JF=1,KFIELDS
          ZNP=0.0
          ZSP=0.0
          DO JLON=1,NLOEN(1)
            ZNP=ZNP+PREAL(IROWN+JLON,JF)/NLOEN(1)
            ZSP=ZSP+PREAL(IROWS+JLON,JF)/NLOEN(1)
          ENDDO
          DO JLON=1,NLOEN(1)
            PREAL(JLON,JF)=ZNP
            PREAL(INDEX+JLON,JF)=ZSP
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXTGPF
