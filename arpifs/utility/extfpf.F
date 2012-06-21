      SUBROUTINE EXTFPF(KFIELDS,KNFL,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                  PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
     &                  KPCKF,KEXPB,PREALG,KFPD1,KSTROUT,LDCIRC)


      USE YOMDIM   , ONLY : NDGSAL
      USE YOMSC2   , ONLY : NSLBR
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
      USE YOMFPSC2B, ONLY : NFPINT   ,NFPSORT  ,NFPSTAP
      USE YOMFPG   , ONLY : NFPRGPL, NFPRGPLX
      USE YOMCT0   , ONLY : NPROC
      USE YOMFPGIND, ONLY : NFPRGPNUM, NFPRGPIND
#ifdef DOC

!**** *EXTFPF*  - extracts 2-D fields from gridpoint post-processing file

!     PURPOSE.
!     --------
!        Write out the post-processed fields of the post-processing gridpoint
!        buffer. 
!        Performs a transposision from ordering by the NFPROMAL-based
!        sub-rows of packets used in the gridpoint calculations to an ordering
!        by fields. The result is in the form of an array PREALG dimensioned
!        PREALG(KFPD1,KNFL) containing the global extracted fields sorted out
!        from the first subdomain to the last subdomain.

!**   INTERFACE.
!     ----------
!       *CALL* *EXTFPF*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!          KFIELDS  - number of fields to be extracted from work file
!          KNFL     - (local) number of global field treated by my proc.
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
!          KFPD1    - first dimension of output array PREALG
!          KSTROUT  - number of processors to get some global fields
!          LDCIRC   - if true==> circular field distribution (else: continuous) 
!        OUTPUT:
!          PREALG   - extracted fields (output)

!        IMPLICIT ARGUMENTS
!        --------------------
!          YOMCT0 PARDIM YOMDIM YOMSC2 YOMFPSC2 YOMFPSC2B

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls SC2RDG, MIOBUFR, MIOSREC.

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
!        Modified : R. El Khatib 98-08-20 : cleanups ; Remove poles aspect
!                   G. Radnoti   98-09-21: go from circular to continuous
!                                          distribution (optional for the
!                                                       time being)
!        R. El Khatib : 98-10-07 Simplified scanning
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP,KNFL
      INTEGER,INTENT(IN) :: KLENGPB,KSTAF,KPCKF,KEXPB,KFPD1,KSTROUT
      LOGICAL,INTENT(IN) :: LDIOGP
      INTEGER,INTENT(IN) :: KSTAGPB(NFPTBSRL),KFLDPTP(KFIELDS)
      REAL,   INTENT(IN) :: PGPBUF(KLENGPB)

      REAL,INTENT(OUT)   :: PREALG(KFPD1,KNFL)

!     LOCAL:
      REAL ZGFP(NFPROMAL,KGP), ZREALL(NFPRGPL,KFIELDS)
      INTEGER IFLSTAE(KSTROUT)
      INTEGER IAFPIO(KFIELDS)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1. INFORMATION ON WORKFILE
!           -----------------------

      IF(LDIOGP) THEN
        IREADS=0
        CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
        CALL MIOSREC(KIOGP,IREADS,0,NFPTBSRL,0,0)
      ENDIF

!     ------------------------------------------------------------------

!*       2. COPY FROM LOCAL NFPROMAL FORMAT TO LOCAL FIELD FORMAT
!           -----------------------------------------------------

      DO JSLBR=NDGSAL,NSLBR
        DO JBSR=1,NFPBSR(JSLBR)

          IFPCT=NFPSTAP(JSLBR)+JBSR
          IST =NFPINT(IFPCT,1)
          IEND=NFPINT(IFPCT,2)

          CALL SC2RDG(NFPROMAL,IFPCT,KGP,KIOGP,1,PGPBUF,KLENGPB,
     &     KSTAGPB(IFPCT),1,LDIOGP,IST,IEND,KPCKF,KEXPB,ZGFP)

          DO JFLD=1,KFIELDS
            IFLDPTP=KFLDPTP(JFLD+KSTAF-1)
            DO JFP=IST,IEND
              ISORT=NFPSORT(JFP,IFPCT)
              IF (ISORT.GT.0) THEN
                ZREALL(ISORT,JFLD)=ZGFP(JFP,IFLDPTP)
              ENDIF
            ENDDO
          ENDDO

        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       3. SEND LOCAL FIELDS TO / RECIEVE LOCAL FIELDS IN : KSTROUT PROCS
!           --------------------------------------------------------------

      IF (KSTROUT.GT.NPROC) THEN
        CALL ABOR1(' EXTFPF : KSTROUT IS GREATER THAN NPROC !')
      ENDIF 
      IF (NPROC.GT.1) THEN
        IF (.NOT.LDCIRC) THEN
          IFLDSL=KFIELDS/KSTROUT
          IMOD=KFIELDS-(IFLDSL*KSTROUT)
          ISUM=0
          DO JPROC=1,KSTROUT
            IFLSTAE(JPROC)=ISUM+1
            ISUM=ISUM+IFLDSL+MIN(1,IMOD/JPROC)
          ENDDO 
          IAFPIO(:) = -999
          DO JPROC=1,KSTROUT-1
            IAFPIO(IFLSTAE(JPROC):IFLSTAE(JPROC+1)-1)=JPROC
          ENDDO
          IAFPIO(IFLSTAE(KSTROUT):KFIELDS)=KSTROUT
        ELSE
          IAFPIO(:) = -999
          DO JFIELD=1,KFIELDS
            IAFPIO(JFIELD)=MOD(JFIELD-1,KSTROUT)+1
          ENDDO 
        ENDIF
        CALL DIWRGRFP(PREALG,ZREALL,KFIELDS,KFPD1,IAFPIO,NFPRGPL,
     &   NFPRGPLX,NFPRGPIND,NFPRGPNUM,KNFL)
      ELSE
!       Single processor case : plain copy (necessarily KFIELDS=KNFL)
        IF (KFIELDS.EQ.KNFL) THEN
          DO JFIELD=1,KFIELDS
            PREALG(1:NFPRGPL,JFIELD)=ZREALL(1:NFPRGPL,JFIELD)
          ENDDO
        ELSE
          CALL ABOR1('EXTFPF INTERNAL ERROR : KNFL .NE. KFIELDS')
        ENDIF 
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXTFPF
