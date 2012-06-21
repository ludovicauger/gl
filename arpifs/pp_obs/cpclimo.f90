      SUBROUTINE CPCLIMO(KBINL,KLA,KLON,KLONN,KLOS,KLOSS,PDLAT,
     & PDLO,PDLO1,PDLO2,PDLO3,PFIELD,KFPRGP)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC    ,LIOGPP   ,LELAM    ,LMESSP
      USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGSAL   ,
     &            NDGENG   ,NDGENL   ,NDLON    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX    ,NDGSAFPH ,NDGENFPH ,NPROMA   ,
     &            NGPBLKS
      USE YOMGEM   , ONLY : NLOENG   ,NSTAGP   ,NGPTOT
      USE YOMLEG   , ONLY : RLATIG
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP
      USE YOMDPHY  , ONLY : NGP
      USE PTRGPD   , ONLY : MVFITM
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR    ,NFPWIDE
      USE YOMMP    , ONLY : NFPSTA   ,NFPONL   ,NFPOFF   ,
     &            NFPEXT   ,NAFPB1   ,NFRSTLOFF,NFPCOMM  ,
     &            NFPPROCS ,NFPMPBUFSZ,NFPRPT  ,NFPSPT   ,
     &            NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,
     &            NFPCORE
      USE YEMGEO   , ONLY : EDELY
      USE YOMFPG   , ONLY : LFPOSHOR
      USE YOMAFN   , ONLY : CNLSM

#ifdef DOC

!**** *CPCLIMO*  - INTERPOLATION OF LAND-SEA MASK

!     PURPOSE.
!     --------
!        To interpolate land-sea mask, prior to interpolation : 
!        needed to compute weights afterward (taking into account the
!        land-sea mask) when external climatology is missing.
!        Extracts fields from buffer/workfile or array,
!        then performs horizontal interpolations.

!**   INTERFACE.
!     ----------
!       *CALL* *CPCLIMO*

!        EXPLICIT ARGUMENTS
!        --------------------

!     INPUT:
!      KBINL    : Options for choice of interpolations:
!                 = 0 ==> 12 points interpolation
!                 = 1 ==> bilinear interpolation
!      KLA      : Latitude index of the point numbered 1
!      KLON     : Longitude index of the point numbered 7
!      KLONN    : Longitude index of the point numbered 13
!      KLOS     : Longitude index of the point numbered 9
!      KLOSS    : Longitude index of the point numbered 15
!      PDLAT    : Meridian linear weight.
!      PDLO     : Zonal linear weight for the latitude of the point numbered 5.
!      PDLO1    : Zonal linear weight for the latitude of the point numbered 1.
!      PDLO2    : Zonal linear weight for the latitude of the point numbered 3.
!      PDLO3    : Zonal linear weight for the latitude of the point numbered 11.
!      KFPRGP   : Number of output points.
!     OUTPUT:
!      PFIELD   : Output field array.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!         MIOBUFR, MIOSREC, SC2RDG, SUHOW2, SUEHOW2, FPSCAW, FPINT12.
!         INIPEX, EXTMERB, EXTPOLB for SM code.
!         SLCOMM, SLEXTPOL for DM code.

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
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        K.YESSAD : (MARCH 1997):
!          - optimisations.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of bugs and false comments.
!        C.Fischer: 97-11-13 Plug in SUEHOW2 for Aladin
!        K. YESSAD (JAN 1998): merge of some FULL-POS and SL routines
!          relative to the halo.
!          - call to FPEXTPOL replaced by call to SLEXTPOL.
!          - call to FPREAD+FPWRIT replaced by call to SLCOMM.
!          - call to FPADD3P replaced by a simple memory transfer.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0, LLPOLE and code under LRPOLE, LLPOLE.
!          - removal of NDGLG, LRPOLE, LLPOLE in 'CALL FPSCAW' and 'CALL SUHOW2'
!          - removal of LRPOLE in 'CALL INIPEX'.
!        R. El Khatib : 98-09-15 New FPINT12 + FPCORPHY ; land-sea mask only
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

      INTEGER, INTENT(IN) :: KBINL, KFPRGP
      INTEGER, INTENT(IN) :: KLA (KFPRGP),  KLON (KFPRGP), KLONN(KFPRGP)
      INTEGER, INTENT(IN) :: KLOS(KFPRGP),  KLOSS(KFPRGP)
      REAL,    INTENT(IN) :: PDLAT(KFPRGP), PDLO (KFPRGP), PDLO1(KFPRGP)
      REAL,    INTENT(IN) :: PDLO2(KFPRGP), PDLO3(KFPRGP)

      REAL,INTENT(OUT) :: PFIELD(KFPRGP)

      REAL ZGPP(NPROMA,NGP)
      INTEGER IIBUFP(NDGSAFPH:NDGENFPH), ISTALAT(NDGSAFPH:NDGENFPH)
      LOGICAL LLCLI(1), LLNIL(1), LLINT(1)
      CHARACTER*16 CLP(1)

      REAL ZW(KFPRGP,4*NFPWIDE)
      INTEGER IL0(KFPRGP,NFPWIDE+1)

      REAL,ALLOCATABLE :: ZBUF(:,:)

      INTERFACE
#include "sc2rdg.h"
      END INTERFACE            
!     ------------------------------------------------------------------

!*    1. COMPUTE STANDART WEIGHTS FOR HORIZONTAL INTERPOLATIONS
!        ------------------------------------------------------

      
      IF (NFPWIDE.GT.0) THEN
        IF (LELAM) THEN
          CALL SUEHOW2(NDGLG,NDGSAFPH,NDGENFPH,NFRSTLOFF,
     &                 KBINL,KFPRGP,KLA,
     &                 PDLAT,PDLO,PDLO1,PDLO2,PDLO3,EDELY,ZW)
        ELSE
          CALL SUHOW2(NDGSAFPH,NDGENFPH,NFRSTLOFF,
     &                RLATIG(NDGSAFPH+NFRSTLOFF),
     &                KBINL,KFPRGP,KLA,
     &                PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZW)
        ENDIF
      ENDIF


!*    2. INTERPOLATE MODEL FIELDS.
!        -------------------------

!*    2.1 Preliminary initialisations

      IF (LIOGPP) THEN
        IMAXRECS=NDGENL-NDGSAL+1
        IREADS=0
        CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
        CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IFLDX=1
      IPKT=NSLBR+1-NDGSAL

      IF (LMESSP) THEN
        ISTALAT(NDGSAFPH:NDGENFPH)=NFPOFF(NDGSAFPH:NDGENFPH)
        IDIM1N=1-NDLON
        IDIM1X=NDLON+NDLON
        IDIM2N=NDGSAL-NFPWIDE
        IDIM2X=NDGENL+NFPWIDE
        IFLDOFF=NAFPB1
      ELSE
        ISTALAT(NDGSAFPH:NDGENFPH)=NSTABUF(NDGSAFPH:NDGENFPH)
        IDIM1N=0
        IDIM1X=NDLON+2
        IDIM2N=NDGSAG
        IDIM2X=NDGENG
        IFLDOFF=NPROMA
      ENDIF

      IF (.NOT.LMESSP) THEN
        DO JSLBR=NDGSAL,NSLBR
          ISTROW =NSLBCT(1,JSLBR)
          IENDROW=NSLBCT(2,JSLBR)
          DO JGL=ISTROW,IENDROW
            IIBUFP(JGL)=JSLBR+1-NDGSAL
          ENDDO
        ENDDO
      ENDIF

      CALL FPSCAW(NFRSTLOFF,
     & LMESSP,NPROMA,KFPRGP,1,KFPRGP,NDGSAFPH,NDGENFPH,
     & IDIM1N,IDIM1X,IDIM2N,IDIM2X,
     & NDLUN,NDLUX,NDGUN,NDGUX,
     & IFLDX,ISTALAT,NFPEXT,IIBUFP,NFPWIDE,ISTROW,
     & KLONN,KLON,KLOS,KLOSS,KLA,IL0,1)

      ZPARFP1=1.

!*    2.3 Extract field and put it in interpolation buffer

      ALLOCATE(ZBUF(IFLDOFF,IPKT))


      IF (LMESSP) THEN

        IST=1

        DO JKGLO=1,NGPTOT,NPROMA
          IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,1,NGP,NIOGPP,NDGSAL,GPPBUF,
     &     NLENGPPB,NSTAGPPB(1),JKGLO,LIOGPP,
     &     IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
          DO JROF=IST,IEND
            ZBUF(NFPCORE(JROF+JKGLO-1),1)=ZGPP(JROF,MVFITM)
          ENDDO
        ENDDO

        IF (NPROC.GT.1) THEN
          CALL SLCOMM(NFPWIDE,NAFPB1,NFPPROCS,NFPMPBUFSZ,NFPRPT,
     &     NFPSPT,NFPSENDPOS,NFPRECVPOS,NFPSENDPTR,NFPRECVPTR,
     &     NFPCOMM,IFLDX,ZBUF)
        ENDIF

        CALL SLEXTPOL(NFPWIDE,NFPSTA,NFPONL,NFPOFF,NAFPB1,
     &   IFLDX,ZBUF,ZPARFP1)


      ELSE

        DO JSLBR=NDGSAG,NSLBR
          IF (NSLBCT(3,JSLBR).EQ.1) THEN
            ISTROW=MAX(1,NSLBCT(1,JSLBR))
            IENDROW=MIN(NDGLG,NSLBCT(2,JSLBR))
            IST=NCIST(ISTROW)
            IEND=NCIEND(IENDROW)
            CALL SC2RDG(NPROMA,JSLBR,NGP,NIOGPP,NDGSAG,GPPBUF,
     &       NLENGPPB,NSTAGPPB(JSLBR),1,LIOGPP, 
     &       IST,IEND,NPCKFGP,NEXPBGP,ZGPP)
            DO JGL=ISTROW,IENDROW
              DO JLON=1,NLOENG(JGL)
                ZBUF(NSTABUF(JGL)+JLON,JSLBR+1-NDGSAG)
     &           =ZGPP(NSTABUF(JGL)+JLON,MVFITM)
              ENDDO
            ENDDO
          ENDIF
        ENDDO

!       Extrapolar latitudes and extra-longitudes extensions.

        DO JSLBR=NDGSAG,NSLBR
          ISTROW=MAX(1,NSLBCT(1,JSLBR))
          IENDROW=MIN(NDGLG,NSLBCT(2,JSLBR))
          CALL EXTMERB(ISTROW,IENDROW,NPROMA,IFLDX,NDGSAG,NDGENG,
     &     NSTABUF,NLOENG,ZBUF(1,JSLBR+1-NDGSAG))
        ENDDO

        DO JGL=1,NDGSUR
          CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)
          IF(IX.NE.-999)THEN
            IB1=IIBUFP(IX)
            IB1Y=IIBUFP(IY)
            CALL EXTPOLB(IX,IY,NPROMA,IFLDX,NSTABUF,NLOENG(IX),
     &       ZBUF(1,IB1),ZBUF(1,IB1Y),ZPARFP1)
            CALL EXTMERB(IY,IY,NPROMA,IFLDX,NDGSAG,NDGENG,
     &       NSTABUF,NLOENG,ZBUF(1,IB1Y))
          ENDIF
        ENDDO

        DO JGL=NDGLG+1-NDGSUR,NDGLG
          CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)
          IF(IX.NE.-999)THEN
            IB1=IIBUFP(IX)
            IB1Y=IIBUFP(IY)
            CALL EXTPOLB(IX,IY,NPROMA,IFLDX,NSTABUF,NLOENG(IX),
     &       ZBUF(1,IB1),ZBUF(1,IB1Y),ZPARFP1)
            CALL EXTMERB(IY,IY,NPROMA,IFLDX,NDGSAG,NDGENG,
     &       NSTABUF,NLOENG,ZBUF(1,IB1Y))
          ENDIF
        ENDDO

      ENDIF


!*    2.4  Interpolations & corrections all (local) points at once,
!          rather than per NFPROMAL packets (not yet possible) :

      IFLDSIZB=IFLDOFF*IPKT 

      LLCLI(:)=.FALSE.
      LLNIL(:)=.FALSE.
      LLINT(:)=.FALSE.
      IF (LFPOSHOR) THEN
        CLP(1)=CNLSM
!       Interpolation : 
        CALL FPINTPHY(1,IFLDOFF,1,KFPRGP,PFIELD,ZW,ZW,ZBUF,IL0,
     &   1,KFPRGP,1,IFLDSIZB,NFPWIDE,LLCLI,LLNIL,LLINT,CLP)
!       Correction : 
        LLAUX=.FALSE.
        CALL FPCORPHY(1,KFPRGP,KFPRGP,1,1,PFIELD,1,PFIELD,1,PFIELD,
     &   CLP,LLAUX)
      ELSE
!       Sampling :
        CALL FPSAMPL(1,1,1,KFPRGP,KFPRGP,IFLDSIZB,IFLDOFF,
     &   1,ZBUF,PFIELD,ZW,IL0,NFPWIDE,LLCLI,LLINT)
      ENDIF


!*    2.5  Signal event

      WRITE(NULOUT,*) 'LAND-SEA MASK COMPUTED FROM MODEL BUFFER'

      DEALLOCATE(ZBUF)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPCLIMO
