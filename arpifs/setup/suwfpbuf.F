      SUBROUTINE SUWFPBUF(KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &                    PDLAT,PDLO,PDLO1,PDLO2,PDLO3)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROCA   ,LRPOLE   ,LELAM    ,LMESSP   ,
     &            NPROC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMAFN   , ONLY : CNLSM    ,CNST
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM   ,NFPCLI
      USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGSAFPH ,NDGENFPH ,
     &            NPROMA
      USE YOMFPD   , ONLY : NFPSIZEL
      USE YOMLEG   , ONLY : RLATIG
      USE YOMFPG   , ONLY : NFPRGPG  ,NFPRGPL  ,NFPRGPLX
      USE YOMSC2   , ONLY : NSLBR
      USE YOMPHY1  , ONLY : TMERGL
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
      USE YOMFPSC2B, ONLY : NFPROF   ,NFPSORT  ,NFPSTAP
      USE YOMFPIOS , ONLY : NIOFPW   ,NBLIOFPW ,NIOBFFPW ,NPCKFFPW ,
     &            NEXPBFPW ,LIOFPW
      USE YOMWFPDS , ONLY : NWFPOS   ,MBOX     ,MILA     ,MILON    ,
     &            MILOS    ,MILONN   ,MILOSS   ,MWSTD    ,MWLSM
      USE YOMWFPB  , ONLY : NLENWFPBL,WFPBUF   ,NSTAWFPB
      USE YOMMP    , ONLY : MYSETA   ,MYSETB   ,NUMPROCFP,NAFPB1   ,
     &            NFRSTLOFF
      USE YEMGEO   , ONLY : EDELY

#ifdef DOC

!**** *SUWFPBUF*  - INITIALIZE BUFFER WFPBUF, WHICH CONTAINS THE WORKING FIELDS
!                   FOR HORIZONTAL INTERPOLATIONS : SIZE OF THE BOX, INDEXES
!                   AND WEIGHTS

!     PURPOSE.
!     --------
!        READ OR COMPUTE INPUT/OUTPUT LAND-SEA MASK, COMPUTE WEIGHTS AND INDEX,
!        THEN FILL BUFFER
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.

!**   INTERFACE.
!     ----------
!       *CALL* *SUWFPBUF*

!        EXPLICIT ARGUMENTS
!        --------------------
!     INPUT:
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
!      PDLAT    : Meridian linear weight.
!                 (DM-local).
!      PDLO     : Zonal linear weight for the latitude of the point numbered 5.
!                 (DM-local).
!      PDLO1    : Zonal linear weight for the latitude of the point numbered 1.
!                 (DM-local).
!      PDLO2    : Zonal linear weight for the latitude of the point numbered 3.
!                 (DM-local).
!      PDLO3    : Zonal linear weight for the latitude of the point numbered 11.
!                 (DM-local).

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls:
!       - CPCLIMI,CPCLIMO,RDCLIMO,RDECCLIMO,SUHOW2,SUHOWLSM,SC2WRG
!       - the DM processor communication routine FPDISPTOPROC1
!       - some MIO routines
!      Is called by SU3FPOS.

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
!        g. radnoti 95-01-30: call suehow in ALADIN case
!        M.Hamrud : 95-10-20 Interface block for EXTGPF
!        Modified by K. YESSAD (MARCH 1997):
!          - optimisations.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        C.Fischer: 97-10-23 Plug in SUEHOW2, SUEHOWLSM for Aladin
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL(L)

!     DUMMY:
      INTEGER,INTENT(IN) :: KBINL
      INTEGER,INTENT(IN) :: KLA(NFPRGPL)
      INTEGER,INTENT(IN) :: KLON(NFPRGPL)
      INTEGER,INTENT(IN) :: KLONN(NFPRGPL)
      INTEGER,INTENT(IN) :: KLOS(NFPRGPL)
      INTEGER,INTENT(IN) :: KLOSS(NFPRGPL)
      REAL,INTENT(IN) :: PDLAT(NFPRGPL)
      REAL,INTENT(IN) :: PDLO (NFPRGPL)
      REAL,INTENT(IN) :: PDLO1(NFPRGPL)
      REAL,INTENT(IN) :: PDLO2(NFPRGPL)
      REAL,INTENT(IN) :: PDLO3(NFPRGPL)

!     LOCAL:
      INTEGER,ALLOCATABLE :: IL0(:,:)
      REAL,ALLOCATABLE :: ZITMIN(:), ZTSIN(:)
      REAL,ALLOCATABLE :: ZITMOUT(:), ZITMOUTG(:), ZTSOUT(:)
      REAL,ALLOCATABLE :: ZWORK(:,:)
      REAL,ALLOCATABLE :: ZFP(:,:)

      INTERFACE
#include "sc2wrg.h"
#include "extgpf.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS AND ALLOCATIONS.
!           --------------------------------------------

      IF (LMESSP) THEN
        ISLBRN=1
        ISLBRX=NSLBR
        IMESSP=1
        IAFPB=NAFPB1
        IPKTBUF=1
        ILENBUF=IAFPB*IPKTBUF
      ELSE
        ISLBRN=NDGSAG
        ISLBRX=NSLBR
        IMESSP=0
        IAFPB=NPROMA
        IPKTBUF=NSLBR-NDGSAG+1
        ILENBUF=IAFPB*IPKTBUF
      ENDIF

      IF (MWLSM.GT.0) THEN
        ALLOCATE(ZITMIN(ILENBUF))
        ALLOCATE(ZTSIN(ILENBUF))
        IF (NFPRGPLX.GT.0) ALLOCATE(ZITMOUT(NFPRGPLX))
        IF (NFPRGPL.GT.0) ALLOCATE(ZTSOUT(NFPRGPL))
        IF (NFPRGPL.GT.0) ALLOCATE(IL0(NFPRGPL,0:3))
      ENDIF

!     * Define "main" processor IPROC1.

      IPROCA1=1
      IPROCB1=1
      IPROC1=(IPROCB1-1)*NPROCA+IPROCA1
      LLPROC1=(MYSETA.EQ.IPROCA1).AND.(MYSETB.EQ.IPROCB1)

!     ------------------------------------------------------------------

!*       1. READ INPUT LAND-SEA MASK, FILL INTERPOLATION BUFFER ZITMIN
!           ----------------------------------------------------------

      IF (MWLSM.GT.0) THEN
        CALL CPCLIMI(IMESSP,KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &   ZITMIN,IL0,NFPRGPL,1,CNLSM)
      ENDIF

!     ------------------------------------------------------------------

!*       2. FOR SURFACE TEMPERATURE, FILL INTERPOLATION BUFFER WITH -999
!           ------------------------------------------------------------

      IF (MWLSM.GT.0) THEN
        CALL CPCLIMI(IMESSP,KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &   ZTSIN,IL0,NFPRGPL,1,CNST)
      ENDIF

!     ------------------------------------------------------------------

!*       3. READ OR COMPUTE OUTPUT LAND-SEA MASK
!           ------------------------------------

      IF (MWLSM.GT.0) THEN

        IPARAM=172
        IF (NFPCLI.EQ.0) THEN

!           * Compute DM-local array ZITMOUT in CPCLIMO.

          CALL CPCLIMO(KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &     PDLAT,PDLO,PDLO1,PDLO2,PDLO3,
     &     ZITMOUT,NFPRGPL,1,CNLSM)

        ELSEIF (NFPCLI.GE.1.AND.NFPCLI.LE.3) THEN

          IF (LMESSP) THEN

!              * in the "main" processor IPROC1, reads the DM-global data
!                ZITMOUTG in a ARPEGE or GRIB file. ZITMOUTG does not contain
!                any polar value.

            IF (LLPROC1) THEN

              ALLOCATE(ZITMOUTG(NFPRGPG))
              IF (LECMWF) THEN
                CALL RDECCLIMO(ZITMOUTG,NFPRGPG,1,CNLSM,NFPCLI)
              ELSE
                CALL RDCLIMO(ZITMOUTG,NFPRGPG,1,CNLSM,NFPCLI)
              ENDIF

            ENDIF

!              * dispatches DM-global data ZITMOUTG to the DM-local array 
!                ZITMOUT of each processor where NFPRGPL is non zero.

            IF (LLPROC1) THEN
              CALL ISNDGPFFP(ZITMOUTG,ZITMOUT,IPARAM,0)
            ENDIF

            CALL IRCVGPFFP(ZITMOUT,ZITMOUTG,IPARAM,0,IPROC1)
            IF (LLPROC1) DEALLOCATE(ZITMOUTG)
            
            IF( NPROC.GT.1 )THEN
              CALL MPE_BARRIER(IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1(' SURFPBUF: ERROR IN MPE_BARRIER')
              ENDIF
            ENDIF

          ELSE

!              * reads the data ZITMOUT in a ARPEGE or GRIB file.

            IF (LECMWF) THEN
              CALL RDECCLIMO(ZITMOUT,NFPRGPG,1,CNLSM,NFPCLI)
            ELSE
              CALL RDCLIMO(ZITMOUT,NFPRGPG,1,CNLSM,NFPCLI)
            ENDIF

          ENDIF

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       4. FOR SURFACE TEMPERATURE, FILL OUTPUT ARRAY WITH -999
!           ----------------------------------------------------

      IF (MWLSM.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZTSOUT(JFP)=-999.
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       5. COMPUTE WEIGHTS AND INDEXES
!           ---------------------------

      LLPOLE=.FALSE.

      IF (NWFPOS.GT.0) ALLOCATE(ZWORK(MAX(1,NFPRGPL),NWFPOS))

      IF (MWSTD.GT.0) THEN
!        Weights without land/sea mask.
        IF (LELAM) THEN
          CALL SUEHOW2(NDGLG,
     &     NDGSAFPH,NDGENFPH,NFRSTLOFF,
     &     KBINL,NFPRGPL,KLA,
     &     PDLAT,PDLO,PDLO1,PDLO2,PDLO3,
     &     EDELY,ZWORK(1,MWSTD))
        ELSE
          CALL SUHOW2(LRPOLE,LLPOLE,NDGLG,
     &     NDGSAFPH,NDGENFPH,NFRSTLOFF,
     &     RLATIG(NDGSAFPH+NFRSTLOFF),
     &     KBINL,NFPRGPL,KLA,
     &     PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZWORK(1,MWSTD))
        ENDIF
      ENDIF

      IF (MWLSM.GT.0) THEN
!        Weights with land/sea mask.
        ILSIM=1
        IF (LELAM) THEN
          CALL SUEHOWLSM(NDGLG,
     &     NDGSAFPH,NDGENFPH,NFRSTLOFF,
     &     IAFPB,IPKTBUF,
     &     TMERGL,ZTSIN,ZITMIN,ZTSOUT,ZITMOUT,
     &     ILSIM,KBINL,NFPRGPL,KLA,IL0,
     &     PDLAT,PDLO,PDLO1,PDLO2,PDLO3,
     &     EDELY,ZWORK(1,MWLSM))
        ELSE
          CALL SUHOWLSM(LRPOLE,LLPOLE,NDGLG,
     &     NDGSAFPH,NDGENFPH,NFRSTLOFF,
     &     RLATIG(NDGSAFPH+NFRSTLOFF),
     &     IAFPB,IPKTBUF,TMERGL,ZTSIN,ZITMIN,ZTSOUT,ZITMOUT,
     &     ILSIM,KBINL,NFPRGPL,KLA,IL0,
     &     PDLAT,PDLO,PDLO1,PDLO2,PDLO3,ZWORK(1,MWLSM))
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       6. DEALLOCATE SOME ARRAYS.
!           -----------------------

      IF (MWLSM.GT.0) THEN
        DEALLOCATE(ZITMIN)
        DEALLOCATE(ZTSIN)
        IF (NFPRGPLX.GT.0) DEALLOCATE(ZITMOUT)
        IF (NFPRGPL.GT.0) DEALLOCATE(ZTSOUT)
        IF (NFPRGPL.GT.0) DEALLOCATE(IL0)
      ENDIF

!     ------------------------------------------------------------------

!*       7. INITIALIZE BUFFER/WORKFILE VIA AN INTERMEDIATE MEMORY
!           TRANSFER IN ARRAY ZWORK.
!           -----------------------------------------------------

!*       7.1 ALLOCATE ZFP.

      IF (NWFPOS.GT.0) ALLOCATE(ZFP(NFPROMAL,NWFPOS))

!*       7.2 FILL ZWORK.

      IF (MILA.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZWORK(JFP,MILA)=REAL(KLA(JFP))
        ENDDO 
      ENDIF

      IF (MILON.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZWORK(JFP,MILON)=REAL(KLON(JFP))
        ENDDO
      ENDIF

      IF (MILOS.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZWORK(JFP,MILOS)=REAL(KLOS(JFP))
        ENDDO
      ENDIF

      IF (MILONN.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZWORK(JFP,MILONN)=REAL(KLONN(JFP))
        ENDDO
      ENDIF

      IF (MILOSS.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZWORK(JFP,MILOSS)=REAL(KLOSS(JFP))
        ENDDO
      ENDIF

      IF (MBOX.GT.0) THEN
        IF (CFPFMT.EQ.'GAUSS'.OR.
     &   (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
          DO JFP=1,NFPRGPL
            ZWORK(JFP,MBOX)=1.
          ENDDO
        ELSE
          I=0
          DO JDOM=1,NFPDOM
            DO JFP=1,NFPSIZEL(JDOM)
              ZWORK(I+JFP,MBOX)=REAL(JDOM)
            ENDDO
            I=I+NFPSIZEL(JDOM)
          ENDDO
        ENDIF
      ENDIF

!*       7.3 INFORMATION ON WORKFILE IF IO SCHEME.

      IF(LIOFPW) THEN
        IF (LMESSP) CALL ABOR1
     &   (' SUWFPBUF : IO SCHEME NOT AVAILABLE WITH DM ')
        IREADS=0
        CALL MIOBUFR(NIOFPW,NIOBFFPW,ZDUM,ZDUM,NBLIOFPW)
        CALL MIOSREC(NIOFPW,IREADS,0,NFPTBSRL,0,0)
      ENDIF

!*       7.4 ALLOCATE BUFFER WFPBUF IF NOT IO SCHEME.

      IF (.NOT.LIOFPW) THEN     
        IF (NLENWFPBL.GT.0) ALLOCATE(WFPBUF(NLENWFPBL))
        WRITE(NULOUT,9990) 'WFPBUF   ',SIZE(WFPBUF   ),SHAPE(WFPBUF   )
      ENDIF

!*       7.5 FILL BUFFER AND WRITE RECORD

      DO JSLBR=ISLBRN,ISLBRX
        DO JBSR=1,NFPBSR(JSLBR)

          ISTAWFPB=NSTAWFPB(JSLBR)+NFPROMAL*NWFPOS*(JBSR-1)-1
          IFPTR=NFPSTAP(JSLBR)+JBSR
          IFPCT=IFPTR+ISLBRN-1
          IST=1
          IEND=NFPROF(IFPTR)

          DO JFLD=1,NWFPOS
            DO JFP=IST,IEND
              ZFP(JFP,JFLD)=ZWORK(NFPSORT(JFP,IFPTR),JFLD)
            ENDDO
            DO JFP=IEND+1,NFPROMAL
              ZFP(JFP,JFLD)=0.
            ENDDO
          ENDDO

          CALL SC2WRG(NFPROMAL,IFPCT,NWFPOS,NIOFPW,ISLBRN,WFPBUF,
     &     NLENWFPBL,ISTAWFPB,1,LIOFPW,IST,IEND,NPCKFFPW,NEXPBFPW,ZFP)

        ENDDO
      ENDDO

!*       7.6 DEALLOCATE ZWORK AND ZFP.

      IF (NWFPOS.GT.0) DEALLOCATE(ZWORK)
      IF (NWFPOS.GT.0) DEALLOCATE(ZFP)

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SUWFPBUF
