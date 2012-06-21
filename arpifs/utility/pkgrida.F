      SUBROUTINE PKGRIDA(KGP,KFIELDG,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                   PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,KPCKF,KEXPB)

      USE YOMLUN   , ONLY : NSCRTCH  ,NULOUT
      USE YOMOP    , ONLY : CNMCA
      USE YOMCT0   , ONLY : LMESSP   ,NPROC    ,LOUTPUT
      USE YOMMP    , ONLY : MYPROC
      USE YOMSC2   , ONLY : NSLBR    ,NLATPBF
      USE YOMDIM   , ONLY : NDGSAG   ,NDGSAL   ,NDGLG    ,NDLON
     &      ,NPROMA
      USE YOMGEM   , ONLY : NGPTOT   ,NLOENG   ,NGPTOTG

#ifdef DOC

!**** *PKGRIDA*  - PACK GRIDPOINT DATA THROUGH ARPEGE FILE

!     PURPOSE.
!     --------
!        To pack model gridpoint fields by writing to, then reading from a
!         file ARPEGE
!        In SM version : loop on bunches of fields to write & read back, 
!        to limit the cost of memory/extraction.  
!        In DM version : Fields are distributed between the processors ; 
!        Each processor performs its own loop on fields to write & read back
!        on a local file.
!
!**   INTERFACE.
!     ----------
!       *CALL* *PKGRIDA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KGP       - number of fields in buffer
!        KFIELDG   - number of fields to pack
!        KIOGP     - MIO file reference number
!        KIOBFGP   - number of buffers for IO
!        KBLIOGP   - buffer length for IO
!        LDIOGP    - .TRUE. for real IO
!        KLENGPB   - length of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        KFLDPTP   - field pointers for extraction (initialized up to KFIELDG)
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing
!        PGPBUF    - memory buffer (used in case of no real IO)
!
!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-07-18
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!        Modified by K. YESSAD (OCT 1997): residual bugs corrections in DM code
!        Modified : 98-02-11 R. El Khatib Restructuration & actual DM version
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - ZREALG does not contain polar values any longer, and non polar
!            values are stored from its element 1.
!          - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN)    :: KFIELDG, KGP, KIOGP, KIOBFGP, KBLIOGP
      INTEGER, INTENT(IN)    :: KLENGPB, KEXPB, KPCKF
      INTEGER, INTENT(IN)    :: KFLDPTP(KGP),KSTAGPB(NDGSAG:NSLBR)
      LOGICAL, INTENT(IN)    :: LDIOGP
      REAL   , INTENT(INOUT) :: PGPBUF(KLENGPB)

      CHARACTER*16 CLSCRTCH
      INTEGER IASPIO(KFIELDG)

      REAL,ALLOCATABLE :: ZREALG(:,:),ZREALL(:,:), ZGPP(:,:)

!     IASPIO(j): Processor number which packs fields #j
!     IFIELDS  : Number of fields packed by MYPROC
!     ZREALG   : global array of fields
!     ZREALL   : local  array of fields
!     ZGPP     : local gridpoint buffer

      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE
!     ------------------------------------------------------------------

      IF (LMESSP) THEN


!*       1.1 DISTRIBUTE FIELDS
!            -----------------
      
        DO JF=1,KFIELDG
          IASPIO(JF)=MOD(JF-1,NPROC)+1
        ENDDO
        IFIELDS=0
        DO JF=1,KFIELDG
          IF (IASPIO(JF).EQ.MYPROC) THEN
            IFIELDS=IFIELDS+1
          ENDIF
        ENDDO
        IF (LOUTPUT) THEN
          WRITE(NULOUT,*) 'PKGRIDA : IFIELDS = ',IFIELDS, ' IASPIO = '
          WRITE(NULOUT,'(15(1X,I4))') IASPIO
        ENDIF

!*       1.2 OPEN A SCRATCH FILE ARPEGE
!            --------------------------

        IF (IFIELDS.GT.0) THEN
          WRITE(UNIT=CLSCRTCH,FMT='(''SCRATCH.'',I4.4)') MYPROC
          CALL NEWFA(1,CNMCA,NSCRTCH,'NEW',CLSCRTCH,.FALSE.,0,' ')
        ENDIF

!*       1.3 PACK DATA THROUGH WRITE AND READ
!            --------------------------------

!       * Remark: the actual useful dimension for ZREALG is NGPTOTG.
!       Dimension NDLON*(NDGLG+2) is kept for consistency with
!       EXTGPF, INCGPF, DIWRGRID and DISGRID_C.
        IDIMG=NDLON*(NDGLG+2)
        ALLOCATE(ZGPP(NPROMA,KGP))
        ALLOCATE(ZREALL(NGPTOT,KFIELDG))
        ALLOCATE(ZREALG(IDIMG,1)) 

!*       1.3.1 Extract all fields to pack and send those I do not pack

        IST=1
        IPCT=NLATPBF(1)
        DO JKGLO=1,NGPTOT,NPROMA
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,KGP,KIOGP,NDGSAL,PGPBUF,KLENGPB,
     &     KSTAGPB(IPCT),JKGLO,LDIOGP,IST,IEND,KPCKF,KEXPB,
     &     ZGPP)
          DO JF=1,KFIELDG
            DO JROF=IST,IEND
              ZREALL(JROF+JKGLO-1,JF)=ZGPP(JROF,KFLDPTP(JF))
            ENDDO
          ENDDO
        ENDDO

        DO JF=1,KFIELDG
          IF (IASPIO(JF).NE.MYPROC) THEN
            CALL DIWRGRID(IASPIO(JF),JF,0,NGPTOT,ZREALL(1,JF))
          ENDIF
        ENDDO

!*       1.3.2 Receive, pack and send back the fields I pack

        DO JF=1,KFIELDG
          IF (IASPIO(JF).EQ.MYPROC) THEN
            ZREALG(1:NGPTOT,1)=ZREALL(1:NGPTOT,JF)
            CALL DIWRGRID(IASPIO(JF),JF,1,IDIMG,ZREALG)
            CALL FAIENC(IREP,NSCRTCH,'SURF',0,'FIELD',ZREALG,.FALSE.)
            CALL FACILE(IREP,NSCRTCH,'SURF',0,'FIELD',ZREALG,.FALSE.)
            CALL DISGRID_C(IASPIO(JF),JF,0,NGPTOTG,ZREALG(1,1))
            ZREALL(1:NGPTOT,JF)=ZREALG(1:NGPTOT,1)
          ENDIF
        ENDDO

!*       1.3.3 Receive fields I have not packed and iclude back all fields

        DO JF=1,KFIELDG
          IF (IASPIO(JF).NE.MYPROC) THEN
            CALL DISGRID_C(IASPIO(JF),JF,1,NGPTOT,ZREALL(1,JF))
          ENDIF
        ENDDO

        IST=1
        IPCT=NLATPBF(1)
        DO JKGLO=1,NGPTOT,NPROMA
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,KGP,KIOGP,NDGSAL,PGPBUF,KLENGPB,
     &     KSTAGPB(IPCT),JKGLO,LDIOGP,IST,IEND,KPCKF,KEXPB,
     &     ZGPP)
          DO JF=1,KFIELDG
            DO JROF=IST,IEND
              ZGPP(JROF,KFLDPTP(JF))=ZREALL(JROF+JKGLO-1,JF)
            ENDDO
          ENDDO
          CALL SC2WRG(NPROMA,IPCT,KGP,KIOGP,NDGSAL,PGPBUF,KLENGPB,
     &     KSTAGPB(IPCT),JKGLO,LDIOGP,IST,IEND,KPCKF,KEXPB,
     &     ZGPP)
        ENDDO

        DEALLOCATE(ZGPP)
        DEALLOCATE(ZREALL)
        DEALLOCATE(ZREALG) 

!*       1.4 CLOSE AND DELETE THE SCRATCH FILE
!            ---------------------------------

        IF (IFIELDS.GT.0) THEN
          CALL FAIRME(IREP,NSCRTCH,'DELETE')
        ENDIF


      ELSE


!*       2.1 OPEN A SCRATCH FILE ARPEGE
!            --------------------------

        WRITE(UNIT=CLSCRTCH,FMT='(''SCRATCH.'',I4.4)') MYPROC
        CALL NEWFA(1,CNMCA,NSCRTCH,'NEW',CLSCRTCH,.FALSE.,0,' ')

!*       2.2 PACK BUNCHES OF FIELDS THROUGH WRITE AND READ
 !           ---------------------------------------------

        IMAXFL=14        ! Tunable for efficiency : maximum size of a bunch
        IDIMG=NDLON*(NDGLG+2)
        ALLOCATE(ZREALG(IDIMG,IMAXFL)) 
        ICHUNKS=(KFIELDG-1)/IMAXFL+1

        DO JCH=1,ICHUNKS
          IBF=(JCH-1)*IMAXFL+1
          IEF=MIN(JCH*IMAXFL,KFIELDG)
          INF=IEF-IBF+1
          CALL EXTGPF(INF,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB,KFLDPTP,IBF,KPCKF,KEXPB,ZREALG)
          DO JF=1,INF
            CALL FAIENC(IREP,NSCRTCH,'SURF',0,'FIELD',ZREALG(1,JF),
     &       .FALSE.)
            CALL FACILE(IREP,NSCRTCH,'SURF',0,'FIELD',ZREALG(1,JF),
     &       .FALSE.)
          ENDDO
          CALL INCGPF(INF,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &     KLENGPB,KSTAGPB,KFLDPTP,IBF,KPCKF,KEXPB,ZREALG)
        ENDDO

        DEALLOCATE(ZREALG)

!*       2.3 CLOSE AND DELETE THE SCRATCH FILE
!            ---------------------------------

        CALL FAIRME(IREP,NSCRTCH,'DELETE')

      ENDIF


      RETURN
      END SUBROUTINE PKGRIDA
