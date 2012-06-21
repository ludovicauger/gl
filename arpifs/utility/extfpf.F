      SUBROUTINE EXTFPF(KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                  PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
     &                  KPCKF,KEXPB,PREAL,KFPD1,KST)


      USE YOMDIM   , ONLY : NDGSAL
      USE YOMCT0   , ONLY : LMESSP
      USE YOMSC2   , ONLY : NSLBR
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
      USE YOMFPSC2B, ONLY : NFPROF   ,NFPSORT  ,NFPSTAP

#ifdef DOC

!**** *EXTFPF*  - extracts 2-D fields from gridpoint post-processing file

!     PURPOSE.
!     --------
!        Write out the post-processed fields of the post-processing gridpoint
!        buffer. Performs a transpose from ordering by the NFPROMAL based
!        sub-rows of packets used in the gridpoint calculations to an ordering
!        by fields. The result is in the form of an array PREAL dimensioned
!        PREAL(KFPD1,KFIELDS) containing the extracted fields sorted out from
!        the first subdomain to the last subdomain.

!**   INTERFACE.
!     ----------
!       *CALL* *EXTFPF*

!        EXPLICIT ARGUMENTS
!        --------------------
!        Variables KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,KFLDPTP,KSTAF,
!                  KPCKF,KEXPB are DM-global.
!        Variables PGPBUF,KLENGPB,KSTAGPB,KFPD1,KST,PREAL are DM-local.

!        INPUT:
!          KFIELDS  - number of fields to be extracted from work file
!          KGP      - number of fields in work file
!          KIOGP    - MIO file reference number
!          KIOBFGP  - number of buffers for IO
!          KBLIOGP  - buffer length for IO
!          LDIOGP   - .TRUE. for real IO
!          PGPBUF   - memory buffer ( used in case of no real IO)
!          KLENGPB  - length of memory buffer
!          KSTAGPB  - start adresses in memory buffer.
!          KFLDPTP  - array of field pointers for extraction
!          KSTAF    - first field to be extracted
!          KPCKF    - packing factor
!          KEXPB    - number of bits used for exponent when packing
!          KFPD1    - first dimension of output array PREAL
!          KST      - adress of the first output point in PREAL minus 1

!        OUTPUT:
!          PREAL    - extracted fields (output)

!        IMPLICIT ARGUMENTS
!        --------------------
!          YOMCT0 PARDIM YOMDIM YOMSC2 YOMFPSC2 YOMFPSC2B

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls SC2RDG, MIOBUFR, MIOSREC.
!      Is called by WRHFP.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP
      INTEGER,INTENT(IN) :: KLENGPB,KSTAF,KPCKF,KEXPB,KFPD1,KST
      LOGICAL,INTENT(IN) :: LDIOGP
      INTEGER,INTENT(IN) :: KSTAGPB(NDGSAL:NSLBR),KFLDPTP(KGP)
      REAL,INTENT(OUT) :: PREAL(KFPD1,KFIELDS)
      REAL,INTENT(IN) :: PGPBUF(KLENGPB)
!     LOCAL:
      REAL ZGFP(NFPROMAL,KGP)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1. INFORMATION ON WORKFILE
!           -----------------------

      IF(LDIOGP) THEN
        IF (LMESSP) CALL ABOR1
     &   (' EXTFPF : IO SCHEME NOT AVAILABLE WITH DM ')
        IREADS=0
        CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
        CALL MIOSREC(KIOGP,IREADS,0,NFPTBSRL,0,0)
      ENDIF

!     ------------------------------------------------------------------

!*       2. COPY FROM NFPROMAL FORMAT TO FIELD FORMAT
!           ----------------------------------------

      DO JSLBR=NDGSAL,NSLBR
        DO JBSR=1,NFPBSR(JSLBR)

          ISTAFPB=KSTAGPB(JSLBR)+NFPROMAL*KGP*(JBSR-1)-1
          IFPTR=NFPSTAP(JSLBR)+JBSR
          IFPCT=IFPTR+NDGSAL-1
          IST=1
          IEND=NFPROF(IFPTR)

          CALL SC2RDG(NFPROMAL,IFPCT,KGP,KIOGP,NDGSAL,PGPBUF,
     &     KLENGPB,ISTAFPB,1,LDIOGP,IST,IEND,KPCKF,KEXPB,ZGFP)

          DO JFLD=1,KFIELDS
            DO JFP=IST,IEND
              PREAL(NFPSORT(JFP,IFPTR)+KST,JFLD)=
     &         ZGFP(JFP,KFLDPTP(JFLD+KSTAF-1))
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXTFPF
