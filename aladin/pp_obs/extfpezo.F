      SUBROUTINE EXTFPEZO(KFIELDS,KNFL,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                  PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KSTAF,
     &                  KPCKF,KEXPB,PREALG,KFPD1,KSTROUT,
     &                  KNUMSEG,LDCIRC)

      
      USE YOMDIM   , ONLY : NDGSAL
      USE YOMSC2   , ONLY : NSLBR
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
      USE YOMFPSC2B, ONLY : NFPSORT  ,NFPSTAP
      USE YOMFPG   , ONLY : NFPRGPL
      USE YOMCT0   , ONLY : NPROC
      USE YOMFPEZO , ONLY : NFPEL,NFPEX,NFPEG,NSTREFP,NFPROMEL
#ifdef DOC

!**** *EXTFPEZO*  - extracts 2-D fields from gridpoint ezone buffer/workfile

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
!       *CALL* *EXTFPEZO*

!        EXPLICIT ARGUMENTS
!        --------------------
!        INPUT:
!          KFIELDS  - number of fields to be extracted from work file
!          KNFL     - number of fields going to local processor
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
!          KNUMSEG  - number of segments in ezone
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
!        G. Radnoti: 98:09:24
! based on Mr RYAD's famous routine: EXTFPF

!     MODIFICATIONS.
!     --------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KFIELDS,KGP,KIOGP,KIOBFGP,KBLIOGP
      INTEGER,INTENT(IN) :: KLENGPB,KSTAF,KPCKF,KEXPB,KFPD1,KSTROUT
      LOGICAL,INTENT(IN) :: LDIOGP
      INTEGER,INTENT(IN) :: KSTAGPB(1:KNUMSEG),KFLDPTP(KGP)
      REAL,INTENT(OUT)   :: PREALG(KFPD1,KNFL)
      REAL,INTENT(IN)    :: PGPBUF(KLENGPB)
!     LOCAL:
      REAL ZGFP(NFPROMEL,KGP), ZREALL(NFPEL,KFIELDS)
      INTEGER IFLSTAE(KSTROUT)     
      INTEGER IAFPIO(KFIELDS)
      INTEGER IFPRGPIND(NFPEX,NPROC),IFPRGPNUM(NPROC)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1. INFORMATION ON WORKFILE
!           -----------------------
      IF(LDIOGP) THEN
        IREADS=0
        CALL MIOBUFR(KIOGP,KIOBFGP,ZDUM,ZDUM,KBLIOGP)
        CALL MIOSREC(KIOGP,IREADS,0,KNUMSEG,0,0)
      ENDIF

!     ------------------------------------------------------------------

!*       2. COPY FROM LOCAL NFPROMAL FORMAT TO LOCAL FIELD FORMAT
!           -----------------------------------------------------
      ILAST=MOD(NFPEL,NFPROMEL)
      IF (ILAST.EQ.0) ILAST=NFPROMEL
      DO JSLBR=1,KNUMSEG
          ISTAFPB=KSTAGPB(JSLBR)
          IFPCT=JSLBR
          IST=1
          IEND=(1-JSLBR/KNUMSEG)*NFPROMEL + (JSLBR/KNUMSEG) * ILAST

          CALL SC2RDG(NFPROMEL,IFPCT,KGP,KIOGP,NDGSAL,PGPBUF,
     &     KLENGPB,ISTAFPB,1,LDIOGP,IST,IEND,KPCKF,KEXPB,ZGFP)

          DO JFLD=1,KFIELDS
            DO JFP=IST,IEND
              ZREALL((JSLBR-1)*NFPROMEL+JFP,JFLD)=
     &         ZGFP(JFP,KFLDPTP(JFLD+KSTAF-1))
            ENDDO
          ENDDO

      
      ENDDO

!     ------------------------------------------------------------------

!*       3. SEND LOCAL FIELDS TO / RECIEVE LOCAL FIELDS IN : KSTROUT PROCS
!           --------------------------------------------------------------

      IF (KSTROUT.GT.NPROC) THEN
        CALL ABOR1(' EXTFPF : KSTROUT IS GREATER THAN NPROC !')
      ENDIF 
      IF (NSTREFP.GT.1.OR.KSTROUT.GT.1) THEN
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
        IFPEL=NFPEG/NSTREFP
        IMOD=MOD(NFPEG,NSTREFP)
        ISUM=0
        IFPRGPNUM(:)=0
        IFPRGPIND(:,:)=-999
        DO JPROC=1,NSTREFP
         IFPRGPNUM(JPROC)=IFPEL+MIN(1,IMOD/JPROC)
         DO J=1,IFPRGPNUM(JPROC)
          IFPRGPIND(J,JPROC)=ISUM+J
         ENDDO
         ISUM=ISUM+IFPEL+MIN(1,IMOD/JPROC)
        ENDDO           
        CALL DIWRGRFP(PREALG,ZREALL,KFIELDS,KFPD1,IAFPIO,
     &   NFPEL,NFPEX,IFPRGPIND,IFPRGPNUM,KNFL)
      ELSE
!       Single processor case : plain copy
        IF (KFIELDS.NE.KNFL) CALL ABOR1
     &   ('KFIELDS.NE.KNFL in EXTFPEZO although KSTROUT=1')
        DO JFIELD=1,KFIELDS
          PREALG(1:NFPEL,JFIELD)=ZREALL(1:NFPEL,JFIELD)
        ENDDO        
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXTFPEZO
