      SUBROUTINE PKGRIDA(KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,PGPBUF,
     &                   KLENGPB,KSTAGPB,KFLDPTP,KPCKF,KEXPB)


      USE YOMCT0   , ONLY : NPROCA   ,LELAM    ,LMESSP
      USE YOMLUN   , ONLY : NSCRTCH
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAL   ,NDGENG   ,
     &            NDLON    ,NPROMA
      USE YOMSC2   , ONLY : NSLBR
      USE YOMOP    , ONLY : CNMCA
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NBDYSZ
      USE YOMMP    , ONLY : MYSETA   ,MYSETB

#ifdef DOC

!**** *PKGRIDA*  - PACK GRID POINT DATA THROUGH ARPEGE FILE

!     PURPOSE.
!     --------
!        To pack model grid point variables by writing to then reading from a
!         file ARPEGE

!**   INTERFACE.
!     ----------
!       *CALL* *PKGRIDA*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------
!        Variables KGP,KIOGP,KIOBFGP,LDIOGP,KFLDPTP,KPCKF,KEXPB are DM-global.
!        Variables KBLIOGP,PGPBUF,KLENGPB,KSTAGPB are DM-local.
!        INPUT:
!        KGP       - number of fields     (input)
!        KIOGP     - MIO file reference number
!        KIOBFGP   - number of buffers for IO
!        KBLIOGP   - buffer length for IO
!        LDIOGP    - .TRUE. for real IO
!        KLENGPB   - length of memory buffer
!        KSTAGPB   - start adresses in memory buffer
!        KFLDPTP   - array of field pointers for extraction
!        KPCKF     - packing factor
!        KEXPB     - number of bits used for exponent when packing

!        INPUT/OUTPUT:
!        PGPBUF    - memory buffer (used in case of no real IO)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-07-18
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        K. YESSAD (APRIL 1997): parallelisation of FULL-POS.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN)     :: KGP,KIOGP,KIOBFGP,KBLIOGP,KLENGPB,KEXPB
      INTEGER,INTENT(IN)     :: KFLDPTP(KGP),KSTAGPB(NDGSAL:NSLBR),KPCKF
      LOGICAL,INTENT(IN)     :: LDIOGP
      REAL   ,INTENT(INOUT)  :: PGPBUF(KLENGPB)

!     LOCAL:
      CHARACTER*16 CLSCRTCH, CLFIELD
      PARAMETER(JPMAXFL=14)
      INTEGER IDATEF(11)
      REAL ZREAL(NDLON*(NDGLG+2),JPMAXFL)
      REAL,ALLOCATABLE :: ZREALL(:,:)
      REAL,ALLOCATABLE :: ZGPP(:,:)

      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE            
!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS.
!           ----------------------------

!     * Define "main" processor IPROC1.

      IPROCA1=1
      IPROCB1=1
      IPROC1=(IPROCB1-1)*NPROCA+IPROCA1
      LLPROC1=(MYSETA.EQ.IPROCA1).AND.(MYSETB.EQ.IPROCB1)
      LLDMGLOBAL=(LMESSP.AND.LLPROC1).OR.(.NOT.LMESSP)

!     ------------------------------------------------------------------

!*       1. OPEN A SCRATCH FILE ARPEGE.
!           ---------------------------

      IF (LLDMGLOBAL) THEN

        IREP=0
        INBARP = JPMAXFL
        INIMES = 0
        INBARI = 0
        CLSCRTCH='SCRATCH'
        IDATEF(1)=1993
        IDATEF(2)=6
        IDATEF(3)=15
        IDATEF(4)=0
        IDATEF(5)=0
        IDATEF(6)=1
        IDATEF(7)=0
        IDATEF(8)=0
        IDATEF(9)=0
        IDATEF(10)=0
        IDATEF(11)=0
        CALL FAITOU(IREP,NSCRTCH,.FALSE.,CLSCRTCH,'SCRATCH',
     &   .TRUE.,.FALSE.,INIMES,INBARP,INBARI,CNMCA)
        CALL LFIMST(IREP,NSCRTCH,.FALSE.)
        CALL FANDAR(IREP,NSCRTCH,IDATEF)

      ENDIF

!     ------------------------------------------------------------------

!*       2. PACK DATA THROUGH WRITE AND READ
!           --------------------------------

      IF (LMESSP) THEN

!        2.1 DISTRIBUTED MEMORY.

        IFIELDST=KGP
        IFLDSCH=JPMAXFL
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1

        DO JCH=1,ICHUNKS

          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1

!          * extracts DM-local data, put them in ZREALL.

          ALLOCATE(ZREALL(NBDYSZ,JPMAXFL))

          DO JKGLO=1,NGPTOT,NPROMA

            ALLOCATE(ZGPP(NPROMA,KGP))

            IBL=(JKGLO-1)/NPROMA+1
            IST=1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

            IF (LDIOGP) CALL ABOR1
     &       (' PKGRIDA : IO SCHEME NOT AVAILABLE WITH DM ')

            CALL SC2RDG(NPROMA,IBL,KGP,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IBL),LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              DO JROF=IST,IEND
                ZREALL(JROF+JKGLO-1,JF)=ZGPP(JROF,KFLDPTP(JF+IBF-1))
              ENDDO
            ENDDO 

            DEALLOCATE(ZGPP)

          ENDDO

!          * communicates DM-local data to the DM-global array ZREAL of the
!            "main" processor IPROC1. NBDYSZ=NGPTOT in this case.

          IMARG0=NLOENG(MAX(NDGSAG,0))
          IF (LELAM) THEN
            IMARG1=0
          ELSE
            IMARG1=IMARG0
          ENDIF
          IMARG2=NDLON*(NDGLG+2)-IMARG1-NGPTOTG
          IMYP=0
          CALL FPSENDTOPROC2(IPROC1,0,IMYP,IMARG1,IMARG2,INF,ZREALL)
          IF (LLPROC1) THEN
            ZREAL(1:NGPTOT,1:INF)=ZREALL(1:NGPTOT,1:INF)
            IMYP=1
          ELSE
            IMYP=0
          ENDIF
          CALL FPSENDTOPROC2(IPROC1,1,IMYP,IMARG1,IMARG2,INF,ZREAL)

!          * compute polar values of ZREAL as mean of nearest row.

          IF (LLPROC1.AND.(.NOT.LELAM)) THEN

            IROWNN=0
            IROWN =NLOENG(MAX(NDGSAG,0))
            IROWS =NLOENG(MAX(NDGSAG,0))+NGPTOTG-NLOENG(NDGLG)
            IROWSS=NLOENG(MAX(NDGSAG,0))+NGPTOTG

            DO JF=1,INF
              ZNP=0.
              DO JLON=1,NLOENG(1)
                ZNP=ZNP+ZREAL(IROWN+JLON,JF)
              ENDDO
              ZNP=ZNP/NLOENG(1)
              DO JLON=1,NLOENG(MAX(NDGSAG,0))
                ZREAL(IROWNN+JLON,JF)=ZNP
              ENDDO
              ZSP=0.
              DO JLON=1,NLOENG(NDGLG)
                ZSP=ZSP+ZREAL(IROWS+JLON,JF)
              ENDDO
              ZSP=ZSP/NLOENG(NDGLG)
              DO JLON=1,NLOENG(MIN(NDGENG,NDGLG))
                ZREAL(IROWSS+JLON,JF)=ZSP
              ENDDO
            ENDDO

          ENDIF

!          * writes then reads ZREAL on an ARPEGE file.

          IF (LLPROC1) THEN

            DO JF=1,INF
              WRITE(UNIT=CLFIELD,FMT='(''FIELD.'',I3.3)') JF
              CALL FAIENC
     &         (IREP,NSCRTCH,'SURF',1,CLFIELD,ZREAL(1,JF),.FALSE.)
              CALL FACILE
     &         (IREP,NSCRTCH,'SURF',1,CLFIELD,ZREAL(1,JF),.FALSE.)
            ENDDO

          ENDIF

!          * dispatches the DM-global array ZREAL of the
!            "main" processor IPROC1 to DM-local data ZREALL.

          IMARG0=NLOENG(MAX(NDGSAG,0))
          IF (LELAM) THEN
            IMARG1=0
          ELSE
            IMARG1=IMARG0
          ENDIF
          IMARG2=NDLON*(NDGLG+2)-IMARG1-NGPTOTG
          IF (LLPROC1) THEN
            IMYP=1
          ELSE
            IMYP=0
          ENDIF
          CALL FPDISPTOPROC2(IPROC1,0,IMYP,IMARG1,IMARG2,INF,ZREAL)
          IF (LLPROC1) THEN
            ZREALL(1:NGPTOT,1:INF)=ZREAL(1:NGPTOT,1:INF)
          ENDIF
          IMYP=0
          CALL FPDISPTOPROC2(IPROC1,1,IMYP,IMARG1,IMARG2,INF,ZREALL)

!          * stores DM-local data of ZREALL in a buffer PGPBUF.

          DO JKGLO=1,NGPTOT,NPROMA

            ALLOCATE(ZGPP(NPROMA,KGP))

            IBL=(JKGLO-1)/NPROMA+1
            IST=1
            IEND=MIN(NPROMA,NGPTOT-JKGLO+1)

            IF (LDIOGP) CALL ABOR1
     &       (' PKGRIDA : IO SCHEME NOT AVAILABLE WITH DM ')

            CALL SC2RDG(NPROMA,IBL,KGP,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IBL),LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DO JF=1,INF
              DO JROF=IST,IEND
                ZGPP(JROF,KFLDPTP(JF+IBF-1))=ZREALL(JROF+JKGLO-1,JF)
              ENDDO
            ENDDO

            CALL SC2WRG(NPROMA,IBL,KGP,KIOGP,NDGSAL,
     &       PGPBUF,KLENGPB,KSTAGPB(IBL),LDIOGP,
     &       IST,IEND,KPCKF,KEXPB,ZGPP)

            DEALLOCATE(ZGPP)

          ENDDO

          DEALLOCATE(ZREALL)

        ENDDO

      ELSE

!        2.2 NOT DISTRIBUTED MEMORY.

        IFIELDST=KGP
        IFLDSCH=JPMAXFL
        ICHUNKS=(IFIELDST-1)/IFLDSCH+1

        DO JCH=1,ICHUNKS

          IBF=(JCH-1)*IFLDSCH+1
          IEF=MIN(JCH*IFLDSCH,IFIELDST)
          INF=IEF-IBF+1

!         * extracts data, put them in ZREAL (polar values are computed
!           in EXTGPF).

          CALL EXTGPF(INF,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,IBF,
     &                KPCKF,KEXPB,ZREAL)

!         * writes then reads ZREAL on an ARPEGE file.

          DO JF=1,INF
            WRITE(UNIT=CLFIELD,FMT='(''FIELD.'',I3.3)') JF
            CALL FAIENC(IREP,NSCRTCH,'SURF',1,CLFIELD,ZREAL(1,
     &       JF),.FALSE.)
            CALL FACILE(IREP,NSCRTCH,'SURF',1,CLFIELD,ZREAL(1,
     &       JF),.FALSE.)
          ENDDO      

!         * stores data of ZREAL in a buffer PGPBUF or an IO file.

          CALL INCGPF(INF,KGP,KIOGP,KIOBFGP,KBLIOGP,LDIOGP,
     &                PGPBUF,KLENGPB,KSTAGPB,KFLDPTP,IBF,
     &                KPCKF,KEXPB,ZREAL)

        ENDDO      

      ENDIF

!     ------------------------------------------------------------------

!*       3. CLOSE AND DELETE THE SCRATCH FILE
!           ---------------------------------

      IF (LLDMGLOBAL) THEN
        CALL FAIRME(IREP,NSCRTCH,'DELETE')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PKGRIDA
