      SUBROUTINE CPCLIMI(KMESSP,KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &                   PFIELD,KL0,KFPRGP,KFIELDS,CDNAME)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC    ,LIOGPP   ,LRPOLE
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NDGENL   ,NDLON    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX    ,NDGSAFPH ,NDGENFPH ,NPROMA   ,
     &            NGPBLKS
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMDPHY  , ONLY : NGP
      USE YOMPHYDS , ONLY : NFLDPTP
      USE PTRGPD   , ONLY : MVFITM
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMAFN   , ONLY : CNLSM    ,CNST
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR    ,NFPWIDE
      USE YOMMP    , ONLY : NFPSTA   ,NFPONL   ,NFPOFF   ,
     &            NFPEXT   ,NAFPB1   ,NFRSTLOFF,NFPCOMM  ,
     &            NFPPROCS ,NFPMPBUFSZ,NFPRPT  ,NFPSPT   ,
     &            NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,
     &            NFPCORE

#ifdef DOC

!**** *CPCLIMI*  - STORES INPUT CLIMATOLOGY IN AN INTERPOLATION BUFFER.

!     PURPOSE.
!     --------
!        Extracts fields from buffer/workfile or array (for ex. land/sea mask),
!        then put them in an interpolation buffer.
!        Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!        Points number 1 to 12 are used if 12 points interpolations.
!        Points number 1 to 4 are used if bilinear interpolations.
!        If distributed memory, computations are DM-local.

!**   INTERFACE.
!     ----------
!       *CALL* *CPCLIMI*

!        EXPLICIT ARGUMENTS
!        --------------------

!     INPUT:
!      KMESSP   : 1 if distributed memory, 0 elsewhere.
!                 (DM-global).
!      KBINL    : Options for choice of interpolations:
!                 = 0 ==> 12 points interpolation
!                 = 1 ==> bilinear interpolation
!                 (DM-global).
!      KLA      : Latitude index of the point numbered 1
!                 (DM-local).
!      KLON     : Longitude index of the point numbered 7
!                 (DM-local).
!      KLONN    : Longitude index of the point numbered 13
!                 (DM-local).
!      KLOS     : Longitude index of the point numbered 9
!                 (DM-local).
!      KLOSS    : Longitude index of the point numbered 15
!                 (DM-local).
!      KFPRGP   : Number of output points.
!                 (DM-local).
!      KFIELDS  : Number of output fields.
!                 (DM-global).
!      CDNAME   : ARPEGE names of the fields to be interpolated.
!                 (DM-global).

!     OUTPUT:
!      PFIELD   : Output fields array containing interpolation buffer.
!                 (DM-local).
!      KL0      : Contains the position in the interpolation buffer of
!                 data concerning the points numbered 13,7,9 and 15.
!                 (DM-local).

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!         MIOBUFR, MIOSREC, SC2RDG, FPSCAW.
!         INIPEX, EXTMERB, EXTPOLB for SM code.
!         SLCOMM, SLEXTPOL for DM code.
!         Called by SUWFPBUF.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        K. YESSAD (MARCH 1997) after routine CPCLIMO.

!     MODIFICATIONS.
!     --------------
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of bugs and false comments.
!        K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!          relative to the halo.
!          - call to FPEXTPOL replaced by call to SLEXTPOL.
!          - call to FPREAD+FPWRIT replaced by call to SLCOMM.
!          - call to FPADD3P replaced by a simple memory transfer.

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KMESSP,KBINL
      INTEGER,INTENT(IN) :: KLA(KFPRGP)
      INTEGER,INTENT(IN) :: KLON(KFPRGP)
      INTEGER,INTENT(IN) :: KLONN(KFPRGP)
      INTEGER,INTENT(IN) :: KLOS(KFPRGP)
      INTEGER,INTENT(IN) :: KLOSS(KFPRGP)
      INTEGER,INTENT(IN) :: KFPRGP,KFIELDS
      CHARACTER*16,INTENT(IN) :: CDNAME(KFIELDS)
      REAL,INTENT(OUT) :: 
     & PFIELD(KMESSP*NAFPB1+(1-KMESSP)*(NSLBR-NDGSAG+1)*NPROMA,KFIELDS)
      INTEGER,INTENT(OUT) :: KL0(KFPRGP,0:3) 

!     LOCAL:
      CHARACTER*39 CL
      REAL,ALLOCATABLE :: ZGPP(:,:)
      REAL,ALLOCATABLE :: ZFPBUF1(:,:)
      REAL,ALLOCATABLE :: ZFPBUFB1(:,:)
      INTEGER,ALLOCATABLE :: ISTALAT(:)
      INTEGER,ALLOCATABLE :: IIBUFP(:)

      INTERFACE
#include "extgpf.h"
#include "sc2rdg.h"
      END INTERFACE            

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS.
!           ----------------------------

      IF (KMESSP.EQ.1) THEN
        LLMESSP=.TRUE.
      ELSEIF (KMESSP.EQ.0) THEN
        LLMESSP=.FALSE.
      ELSE
        CALL ABOR1(' CPCLIMI : UNAUTHORIZED VALUE OF KMESSP. ')
      ENDIF

      LLPOLE=.FALSE.

!     ------------------------------------------------------------------

!*       1. STORE MODEL FIELDS.
!           -------------------

      IF (LLMESSP) THEN

!*       1.1 DISTRIBUTED MEMORY: COMPUTATIONS ARE DM-LOCAL.
!            Storage is made with no point at the pole.

!*         1.1.1 Preliminary initialisations, call FPSCAW to compute
!                array KL0.

        IERR=0
        IGPTOT=NGPTOT
        IFPB1=NGPBLKS
        IST=1
        IFLDX=1

        ALLOCATE(ISTALAT(NDGSAFPH:NDGENFPH))
        DO JGLLOC=NDGSAFPH,NDGENFPH
          ISTALAT(JGLLOC)=NFPOFF(JGLLOC)
        ENDDO

        IDIM1N=1-NDLON
        IDIM1X=NDLON+NDLON
        IDIM2N=NDGSAL-NFPWIDE
        IDIM2X=NDGENL+NFPWIDE

!        IIBUFP not used if LLMESSP=.T.

        CALL FPSCAW(LRPOLE,LLPOLE,NDGLG,NFRSTLOFF,
     &   LLMESSP,NAFPB1,KFPRGP,1,KFPRGP,NDGSAFPH,NDGENFPH,
     &   IDIM1N,IDIM1X,IDIM2N,IDIM2X,
     &   NDLUN,NDLUX,NDGUN,NDGUX,
     &   IFLDX,ISTALAT,NFPEXT,IIBUFP,KBINL,
     &   KLONN,KLON,KLOS,KLOSS,KLA,KL0)

        DO JFLD=1,KFIELDS

!*         1.1.2 Extract field then transfer useful data in an 
!                interpolation buffer. 

          ALLOCATE(ZFPBUFB1(NAFPB1,1))

          IF (CDNAME(JFLD).EQ.CNLSM) THEN

!             * Land-sea mask:

            IFLDPTP=MVFITM
            ISTAF=0
            DO JF=1,NGP
              IF(NFLDPTP(JF).EQ.IFLDPTP) ISTAF=JF
            ENDDO
            IF (ISTAF.EQ.0) THEN
              CALL ABOR1
     &         (' CPCLIMI : CANNOT FIND INPUT LAND/SEA MASK !! ')
            ENDIF

            IF (LIOGPP) THEN
              CALL ABOR1(' CPCLIMI: IO SCHEME NOT AVAILABLE WITH DM ')
!               -??? NDGSAG,NDGENG or 1,NDGL or NDGSAL,NDGENL here?
              IMAXRECS=NDGENG-NDGSAG+1
              IREADS=0
              CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
              CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
            ENDIF

            ALLOCATE(ZGPP(NPROMA,NGP))
            DO JKGLO=1,IGPTOT,NPROMA
              IEND=MIN(NPROMA,IGPTOT-JKGLO+1)
              CALL SC2RDG(NPROMA,1,NGP,NIOGPP,NDGSAL,GPPBUF,
     &         NLENGPPB,NSTAGPPB(1),JKGLO,LIOGPP,
     &         IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
              DO JROF=IST,IEND
                ZFPBUFB1(NFPCORE(JROF+JKGLO-1),1)
     &           =ZGPP(JROF,NFLDPTP(ISTAF))
              ENDDO
            ENDDO

            ZPARFP1=1.

            DEALLOCATE(ZGPP)

          ELSEIF (CDNAME(JFLD).EQ.CNST) THEN

!             * Surface temperature (currently set to -999):

            DO JKGLO=1,IGPTOT,NPROMA
              IEND=MIN(NPROMA,IGPTOT-JKGLO+1)
              DO JROF=IST,IEND
                ZFPBUFB1(NFPCORE(JROF+JKGLO-1),1)=-999
              ENDDO
            ENDDO

            ZPARFP1=1.

          ELSE

!             * Unknown field -> abort:

            IERR=IERR+1
            CL=CDNAME(JFLD)//' IS UNKNOWN IN CPCLIMI'
            WRITE(NULOUT,*) CL
            CALL ABOR1('CPCLIMI: ABOR1 CALLED')

          ENDIF

!          1.1.3 Add 3 points, constitute the halo.

          IF (NPROC.GT.1) THEN
            CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,NFPRPT,
     &       NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,
     &       NFPCOMM,IFLDX,ZFPBUFB1)
          ENDIF

          CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,
     &     IFLDX,ZFPBUFB1,ZPARFP1)

!          1.1.4 Final memory transfer.

          DO JAFPB1=1,NAFPB1
            PFIELD(JAFPB1,JFLD)=ZFPBUFB1(JAFPB1,1)
          ENDDO

          DEALLOCATE(ZFPBUFB1)

!*         1.1.5 Signal event.

          WRITE(NULOUT,FMT='('' CPCLIMI : FIELD '',A16,
     &     '' STORED IN AN INTERPOLATION BUFFER '')') CDNAME(JFLD)

        ENDDO

        DEALLOCATE(ISTALAT)

      ELSE

!*       1.2 NOT DISTRIBUTED MEMORY: COMPUTATIONS FOR ALL POINTS,
!            THIS PART IS NOT MULTITASKED.

!*         1.2.1 Preliminary initialisations, call FPSCAW to compute
!                array KL0.

        IF (KMESSP.NE.0) CALL ABOR1
     &   (' CPCLIMI : KMESSP has to be equal to 0 if LLMESSP=.F. ')

        IERR=0
        IFPB1=NSLBR+1-NDGSAG
        IFLDX=1
!        * Assumes IDLSURWEST=1 additional western longitude.
        IDLSURWEST=1
!        * Assumes IDLSUREAST=(NDLSUR-NDLON-IDLSURWEST)=2 additional 
!          eastern longitudes.
        IDLSUREAST=2

        ALLOCATE(ISTALAT(NDGSAG:NDGENG))
        ALLOCATE(IIBUFP(NDGSAG:NDGENG))
        DO JGL=NDGSAG,NDGENG
          ISTALAT(JGL)=NSTABUF(JGL)
        ENDDO
        DO JSLBR=NDGSAG,NSLBR
          ISTROW =NSLBCT(1,JSLBR)
          IENDROW=NSLBCT(2,JSLBR)
          DO JGL=ISTROW,IENDROW
!            -??? IIBUFP=NLATPBF ?
            IIBUFP(JGL)=JSLBR+1-NDGSAG
          ENDDO
        ENDDO

        IDIM1N=0
        IDIM1X=NDLON+2
        IDIM2N=NDGSAG
        IDIM2X=NDGENG

        CALL FPSCAW(LRPOLE,LLPOLE,NDGLG,NFRSTLOFF,
     &   LLMESSP,NPROMA,KFPRGP,1,KFPRGP,NDGSAG,NDGENG,
     &   IDIM1N,IDIM1X,IDIM2N,IDIM2X,
     &   NDLUN,NDLUX,NDGUN,NDGUX,
     &   IFLDX,ISTALAT,NFPEXT,IIBUFP,KBINL,
     &   KLONN,KLON,KLOS,KLOSS,KLA,KL0)

        DO JFLD=1,KFIELDS

!*         1.2.2 Extract field then transfer useful data in an
!                interpolation buffer.

          ALLOCATE(ZFPBUF1(NPROMA,IFPB1))

          IF (CDNAME(JFLD).EQ.CNLSM) THEN

!             * Land-sea mask:

            IFLDPTP=MVFITM
            ISTAF=0
            DO JF=1,NGP
              IF(NFLDPTP(JF).EQ.IFLDPTP) ISTAF=JF
            ENDDO
            IF (ISTAF.EQ.0) THEN
              CALL ABOR1
     &         (' CPCLIMI : CANNOT FIND INPUT LAND/SEA MASK !! ')
            ENDIF

            IF (LIOGPP) THEN
              IMAXRECS=NDGENG-NDGSAG+1
              IREADS=0
              CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
              CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
            ENDIF

            ALLOCATE(ZGPP(NPROMA,NGP))
            DO JSLBR=NDGSAG,NSLBR
              IF (NSLBCT(3,JSLBR).EQ.1) THEN
                IF (LRPOLE.AND.(NDGSUR.GE.1)) THEN
                  ISTROW=MAX(0,NSLBCT(1,JSLBR))
                  IENDROW=MIN(NDGLG+1,NSLBCT(2,JSLBR))
                ELSE
                  ISTROW=MAX(1,NSLBCT(1,JSLBR))
                  IENDROW=MIN(NDGLG,NSLBCT(2,JSLBR))
                ENDIF
                IST=NCIST(ISTROW)
                IEND=NCIEND(IENDROW)
                CALL SC2RDG(NPROMA,JSLBR,NGP,NIOGPP,NDGSAG,GPPBUF,
     &           NLENGPPB,NSTAGPPB(JSLBR),1,LIOGPP,
     &           IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
                DO JGL=ISTROW,IENDROW
                  DO JLON=1,NLOENG(JGL)
                    ZFPBUF1(NSTABUF(JGL)+JLON,JSLBR+1-NDGSAG)
     &               =ZGPP(NSTABUF(JGL)+JLON,NFLDPTP(ISTAF))
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
            DEALLOCATE(ZGPP)

            IF (LRPOLE.AND.(NDGSUR.GE.1)) THEN
!                Add poles as mean of nearest row.
!                * North pole.
              ISLBRNP=IIBUFP(0)
              ISLBR1 =IIBUFP(1)
              ZNP=0.
              DO JLON=1,NLOENG(1)
                ZNP=ZNP+ZFPBUF1(NSTABUF(1)+JLON,ISLBR1)
              ENDDO
              ZNP=ZNP/NLOENG(1)
              DO JLON=1,NLOENG(0)
                ZFPBUF1(NSTABUF(0)+JLON,ISLBRNP)=ZNP
              ENDDO
!                * South pole.
              ISLBRSP=IIBUFP(NDGLG+1)
              ISLBRNDGL=IIBUFP(NDGLG)
              ZSP=0.
              DO JLON=1,NLOENG(NDGLG)
                ZSP=ZSP+ZFPBUF1(NSTABUF(NDGLG)+JLON,ISLBRNDGL)
              ENDDO
              ZSP=ZSP/NLOENG(NDGLG)
              DO JLON=1,NLOENG(NDGLG+1)
                ZFPBUF1(NSTABUF(NDGLG+1)+JLON,ISLBRSP)=ZSP
              ENDDO
            ENDIF

            ZPARFP1=1.

          ELSEIF (CDNAME(JFLD).EQ.CNST) THEN

!             * Surface temperature (currently set to -999):

            DO JSLBR=NDGSAG,NSLBR
              ISTROW=MAX(1,NSLBCT(1,JSLBR))
              IENDROW=MIN(NDGLG,NSLBCT(2,JSLBR))
              DO JGL=ISTROW,IENDROW
                DO JLON=1,NLOENG(JGL)
                  ZFPBUF1(NSTABUF(JGL)+JLON,JSLBR+1-NDGSAG)=-999
                ENDDO
              ENDDO
            ENDDO

            IF (LRPOLE.AND.(NDGSUR.GE.1)) THEN
!                Add poles as mean of nearest row.
!                * North pole.
              ISLBRNP=IIBUFP(0)
              DO JLON=1,NLOENG(0)
                ZFPBUF1(NSTABUF(0)+JLON,ISLBRNP)=-999
              ENDDO
!                * South pole.
              ISLBRSP=IIBUFP(NDGLG+1)
              DO JLON=1,NLOENG(NDGLG+1)
                ZFPBUF1(NSTABUF(NDGLG+1)+JLON,ISLBRSP)=-999
              ENDDO
            ENDIF

            ZPARFP1=1.

          ELSE

!             * Unknown field -> abort:

            IERR=IERR+1
            CL=CDNAME(JFLD)//' IS UNKNOWN IN CPCLIMI'
            WRITE(NULOUT,*) CL
            CALL ABOR1('CPCLIMI: ABOR1 CALLED')

          ENDIF

!          1.2.3 Extrapolar latitudes and extra-longitudes extensions.

          INCR=0
          IF (LRPOLE) INCR=1

          DO JSLBR=NDGSAG,NSLBR

            ISTROW=MAX(1-INCR,NSLBCT(1,JSLBR))
            IENDROW=MIN(NDGLG+INCR,NSLBCT(2,JSLBR))

            CALL EXTMERB(ISTROW,IENDROW,NPROMA,IFLDX,NDGSAG,NDGENG,
     &       NSTABUF,NLOENG,ZFPBUF1(1,JSLBR+1-NDGSAG))

          ENDDO

          DO JGL=1,NDGSUR-INCR

            CALL INIPEX(JGL,LRPOLE,NDGLG,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN

              IB1=IIBUFP(IX)
              IB1Y=IIBUFP(IY)
              CALL EXTPOLB(IX,IY,NPROMA,IFLDX,NSTABUF,NLOENG(IX),
     &         ZFPBUF1(1,IB1),ZFPBUF1(1,IB1Y),ZPARFP1)
              CALL EXTMERB(IY,IY,NPROMA,IFLDX,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,ZFPBUF1(1,IB1Y))

            ENDIF

          ENDDO

          DO JGL=NDGLG+1-NDGSUR+INCR,NDGLG

            CALL INIPEX(JGL,LRPOLE,NDGLG,NDGSUR,IX,IY)

            IF(IX.NE.-999)THEN

              IB1=IIBUFP(IX)
              IB1Y=IIBUFP(IY)
              CALL EXTPOLB(IX,IY,NPROMA,IFLDX,NSTABUF,NLOENG(IX),
     &         ZFPBUF1(1,IB1),ZFPBUF1(1,IB1Y),ZPARFP1)
              CALL EXTMERB(IY,IY,NPROMA,IFLDX,NDGSAG,NDGENG,
     &         NSTABUF,NLOENG,ZFPBUF1(1,IB1Y))

            ENDIF

          ENDDO

!          1.2.4 Final memory transfer.

          DO JSLBR=NDGSAG,NSLBR
            ISTROW=NSLBCT(1,JSLBR)
            IENDROW=NSLBCT(2,JSLBR)
            DO JGL=ISTROW,IENDROW
              DO JLON=1-IDLSURWEST,NLOENG(JGL)+IDLSUREAST
                PFIELD(NSTABUF(JGL)+JLON+(JSLBR-NDGSAG)*NPROMA,JFLD)
     &           =ZFPBUF1(NSTABUF(JGL)+JLON,JSLBR+1-NDGSAG)
              ENDDO
            ENDDO
          ENDDO

          DEALLOCATE(ZFPBUF1)

!*         1.2.5 Signal event.

          WRITE(NULOUT,FMT='('' CPCLIMI : FIELD '',A16,
     &     '' STORED IN AN INTERPOLATION BUFFER '')') CDNAME(JFLD)

        ENDDO

        DEALLOCATE(ISTALAT)
        DEALLOCATE(IIBUFP)

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPCLIMI
