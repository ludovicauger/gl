      SUBROUTINE SURFPBUF(KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &                    PDLAT,PDLO,PDLO1,PDLO2,PDLO3)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMAFN   , ONLY : CNGFIS
      USE YOMFPC   , ONLY : NFPCLI   ,RFPMXZ
      USE YOMDIM   , ONLY : NDGSAG
      USE YOMSC2   , ONLY : NSLBR
      USE YOMFPG   , ONLY : RFPGM    ,RFPNORX  ,RFPNORY  ,NFPRGPG  ,
     &            NFPRGPL  ,NFPRGPLX
      USE YOMFPSC2 , ONLY : NFPBSR   ,NFPROMAL ,NFPTBSRL
      USE YOMFPSC2B, ONLY : NFPROF   ,NFPSORT  ,NFPSTAP
      USE YOMFPIOS , ONLY : NIOFPR   ,NBLIOFPR ,NIOBFFPR ,NPCKFFPR ,
     &            NEXPBFPR ,LIOFPR
      USE YOMRFPDS , ONLY : CFPVSO   ,NFPVSO   ,NRFPOS   ,MFPGMO   ,
     &            MFPGNXO  ,MFPGNYO  ,MFPFISO  ,MFPFISI
      USE YOMRFPB  , ONLY : NLENRFPBL,RFPBUF   ,NSTARFPB
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMMP    , ONLY : MYSETA   ,MYSETB

#ifdef DOC

!**** *SURFPBUF*  - INITIALIZE BUFFER RFPBUF, WHICH CONTAINS THE THE OUTPUT
!                   CLIMATOLOGY AND GEOMETRY

!     PURPOSE.
!     --------
!       READ OR COMPUTE OUTPUT CLIMATOLOGY, COPY GEOMETRY THEN FILL BUFFER
!       Numbering of points if 12 points interpolations:
!                              5       6
!                      7       1       2       8
!                      9       3       4      10
!                             11      12
!       Numbering of points if bilinear interpolations:
!                              1       2
!                              3       4

!**   INTERFACE.
!     ----------
!       *CALL* *SURFPBUF*

!        EXPLICIT ARGUMENTS
!        --------------------
!     INPUT:
!      KBINL    : Options for choice of interpolations:
!                 = 0 ==> 12 points interpolation
!                 = 1 ==> bilinear interpolation
!                 (DM-global).
!      KLA      : First north latitude vector (point numbered 1).
!                 (DM-local).
!      KLON     : Longitude point number immediately to the north-west
!                 (point numbered 1).
!                 (DM-local).
!      KLONN    : Longitude nearest point number immediately to the north of
!                 KLON (point numbered 5).
!                 (DM-local).
!      KLOS     : Longitude point number immediately to the south-west
!                 (point numbered 3).
!                 (DM-local).
!      KLOSS    : Longitude nearest point number immediately to the south of
!                 KLOS (point numbered 11).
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
!       CPCLIMO,RDCLIMO,RDECCLIMO,MIOBUFR,MIOSREC,SC2WRG.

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
!        Modified by K. YESSAD and Ryad EL KHATIB (MARCH 1997): 
!          - optimisations.
!          - parallelisation of FULL-POS.
!          - RFPCORR is replaced by RFPMXZ. 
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
      REAL ZFIELD(NFPRGPLX,NRFPOS)
      REAL ZFLDL(NFPRGPLX)
      REAL,ALLOCATABLE :: ZFIELDG(:,:)
      REAL ZFP(NFPROMAL,NRFPOS)

      INTERFACE
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS 
!           ---------------------------

      IF (LMESSP) THEN
        ISLBRN=1
        ISLBRX=NSLBR
      ELSE
        ISLBRN=NDGSAG
        ISLBRX=NSLBR
      ENDIF

!     * Define "main" processor IPROC1.

      IPROCA1=1
      IPROCB1=1
      IPROC1=(IPROCB1-1)*NPROCA+IPROCA1
      LLPROC1=(MYSETA.EQ.IPROCA1).AND.(MYSETB.EQ.IPROCB1)
      LLDMGLOBAL=(LMESSP.AND.LLPROC1).OR.(.NOT.LMESSP)

      IF (LMESSP.AND.LLPROC1.AND.(NFPRGPG*NRFPOS.GT.0))
     &  ALLOCATE(ZFIELDG(NFPRGPG,NRFPOS))

!     ------------------------------------------------------------------

!*       1. READ OR COMPUTE OUTPUT CLIMATOLOGY
!           ----------------------------------

      IF (NFPVSO.GT.0) THEN

        IF (NFPCLI.EQ.0) THEN

!           * Compute DM-local array ZFIELD (fields 1 to NFPVSO) in CPCLIMO.

          DO JFIELD=1,NFPVSO

            CALL CPCLIMO(KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &       PDLAT,PDLO,PDLO1,PDLO2,PDLO3,
     &       ZFIELD(1,JFIELD),NFPRGPL,1,CFPVSO(JFIELD))

            IF (LMESSP) THEN

!              * collects DM-local data ZFIELD (fields 1 to NFPVSO)
!                to the DM-global array ZFIELDG of the main processor IPROC1.

              IPARAM=JFIELD+250
              CALL OSNDGPFFP(ZFIELD(1,JFIELD),IPARAM,0,IPROC1)

              IF (LLPROC1) THEN
                CALL ORCVGPFFP(ZFIELDG(1,JFIELD),ZFLDL,IPARAM,0)
              ENDIF

              IF( NPROC.GT.1 )THEN
                CALL MPE_BARRIER(IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1(' SURFPBUF: ERROR IN MPE_BARRIER')
                ENDIF
              ENDIF
            ENDIF
          ENDDO

        ELSEIF (NFPCLI.GE.1.AND.NFPCLI.LE.3) THEN

          IF (LMESSP) THEN

!              * in the "main" processor IPROC1, reads the DM-global data
!                ZFIELDG (fields 1 to NFPVSO) in a ARPEGE or GRIB file. 
!                ZFIELD does not contain any polar value. 

            IF (LLPROC1) THEN

              IF (LECMWF) THEN 
                CALL RDECCLIMO
     &           (ZFIELDG(1,1),NFPRGPG,NFPVSO,CFPVSO,NFPCLI)
              ELSE
                CALL RDCLIMO
     &           (ZFIELDG(1,1),NFPRGPG,NFPVSO,CFPVSO,NFPCLI)
              ENDIF

            ENDIF

!              * dispatches DM-global data ZFIELDG (fields 1 to NFPVSO)
!                to the DM-local array ZFIELD of each processor where 
!                NFPRGPL is non zero.


            DO JFIELD=1,NFPVSO

              IPARAM=JFIELD+250
              IF (LLPROC1) THEN
                CALL ISNDGPFFP(ZFIELDG(1,JFIELD),ZFIELD(1,JFIELD),
     &           IPARAM,0)
              ENDIF

              CALL IRCVGPFFP(ZFIELD(1,JFIELD),ZFIELDG(1,JFIELD),
     &         IPARAM,0,IPROC1)

              IF( NPROC.GT.1 )THEN
                CALL MPE_BARRIER(IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1(' SURFPBUF: ERROR IN MPE_BARRIER')
                ENDIF
              ENDIF

            ENDDO

          ELSE

!              * reads the data ZFIELD in a ARPEGE or GRIB file.

            IF (LECMWF) THEN
              CALL RDECCLIMO
     &         (ZFIELD(1,1),NFPRGPG,NFPVSO,CFPVSO,NFPCLI)
            ELSE
              CALL RDCLIMO(ZFIELD(1,1),NFPRGPG,NFPVSO,CFPVSO,NFPCLI)
            ENDIF

          ENDIF

        ENDIF

      ENDIF

      IF (MFPFISI.GT.0) THEN

!        * Compute DM-local array ZFIELD (field MFPFISI) in CPCLIMO.

        CALL CPCLIMO(KBINL,KLA,KLON,KLONN,KLOS,KLOSS,
     &   PDLAT,PDLO,PDLO1,PDLO2,PDLO3,
     &   ZFIELD(1,MFPFISI),NFPRGPL,1,CNGFIS)

        IF (LMESSP) THEN

!           * collects DM-local data ZFIELD (field MFPFISI)
!             to the DM-global array ZFIELDG of the main processor IPROC1.

          IPARAM=MFPFISI+250
          CALL OSNDGPFFP(ZFIELD(1,MFPFISI),IPARAM,0,IPROC1)

          IF (LLPROC1) THEN
            CALL ORCVGPFFP(ZFIELDG(1,MFPFISI),ZFLDL,IPARAM,0)
          ENDIF

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1(' SURFPBUF: ERROR IN MPE_BARRIER')
            ENDIF
          ENDIF
        ENDIF

      ENDIF

!     ** Prints the maximum value of the difference between target and model
!        orographies.

      IF (LMESSP) THEN

        IF (LLPROC1) THEN
          ZDIFMAX=0.
          DO JI=1,NFPRGPG
            ZDIFMAX
     &       =MAX(ZDIFMAX,ABS(ZFIELDG(JI,MFPFISO)-ZFIELDG(JI,MFPFISI)))
          ENDDO
          WRITE (NULOUT,FMT='(
     &     '' MAX. DIFFERENCE'',
     &     '' BETWEEN TARGET AND MODEL OROGRAPHIES :  '',
     &     F9.2, '' J/kg '')') ZDIFMAX
          WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &     F9.2,'' J/kg '')') RFPMXZ
          IF (ZDIFMAX.GT.RFPMXZ) THEN
            WRITE (NULOUT,*) ' SURFPBUF :'
            WRITE (NULOUT,FMT='(
     &       '' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',
     &       ''OR INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
            CALL ABOR1 
     &       (' SURFPBUF : TARGET AND MODEL OROGRAPHIES MISMATCH ')
          ENDIF
        ENDIF

      ELSE

        ZDIFMAX=0.
        DO JI=1,NFPRGPG
          ZDIFMAX=
     &     MAX(ZDIFMAX,ABS(ZFIELD(JI,MFPFISO)-ZFIELD(JI,MFPFISI)))
        ENDDO
        WRITE (NULOUT,FMT='(
     &   '' MAX. DIFFERENCE BETWEEN TARGET AND MODEL OROGRAPHIES :  '',
     &   F9.2, '' J/kg '')') ZDIFMAX
        WRITE (NULOUT,FMT='('' ALLOWED DIFFERENCE : '',
     &   F9.2,'' J/kg '')') RFPMXZ
        IF (ZDIFMAX.GT.RFPMXZ) THEN
          WRITE (NULOUT,*) ' SURFPBUF :'
          WRITE (NULOUT,FMT='(
     &     '' TOO MUCH DIFFERENCE >> RERUN CONFIGURATION 923 '',
     &     ''OR INCREASE RFPMXZ IN NAMELIST NAMFPC '')')
          CALL ABOR1 
     &     (' SURFPBUF : TARGET AND MODEL OROGRAPHIES MISMATCH ')
        ENDIF

      ENDIF

      IF (LMESSP.AND.LLPROC1.AND.(NFPRGPG*NRFPOS.GT.0)) 
     &  DEALLOCATE(ZFIELDG)

!     ------------------------------------------------------------------

!*       2. COPY OUTPUT GEOMETRY
!           --------------------

      IF (MFPGMO.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZFIELD(JFP,MFPGMO)=RFPGM(JFP)
        ENDDO
      ENDIF
      IF (MFPGNXO.GT.0.AND.MFPGNYO.GT.0) THEN
        DO JFP=1,NFPRGPL
          ZFIELD(JFP,MFPGNXO)=RFPNORX(JFP)
          ZFIELD(JFP,MFPGNYO)=RFPNORY(JFP)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       3. INITIALIZE BUFFER/WORKFILE
!           --------------------------

!*       3.1 INFORMATION ON WORKFILE

      IF(LIOFPR) THEN
        IF (LMESSP) THEN
          CALL ABOR1(' SURFPBUF: IO SCHEME NOT AVAILABLE WITH DM ')
        ENDIF
        IREADS=0
        CALL MIOBUFR(NIOFPR,NIOBFFPR,ZDUM,ZDUM,NBLIOFPR)
        CALL MIOSREC(NIOFPR,IREADS,0,NFPTBSRL,0,0)
      ENDIF

!*       3.2 ALLOCATE BUFFER

      IF ((.NOT.LIOFPR).AND.(NLENRFPBL.GT.0)) THEN     
        ALLOCATE(RFPBUF(NLENRFPBL))
        WRITE(NULOUT,9990) 'RFPBUF   ',SIZE(RFPBUF   ),SHAPE(RFPBUF   )
      ENDIF

!*       3.3 FILL BUFFER AND WRITE RECORD

      DO JSLBR=ISLBRN,ISLBRX
        DO JBSR=1,NFPBSR(JSLBR)

          ISTARFPB=NSTARFPB(JSLBR)+NFPROMAL*NRFPOS*(JBSR-1)-1
          IFPTR=NFPSTAP(JSLBR)+JBSR
          IFPCT=IFPTR+ISLBRN-1
          IST=1
          IEND=NFPROF(IFPTR)

          DO JFLD=1,NRFPOS
            DO JFP=IST,IEND
              ZFP(JFP,JFLD)=ZFIELD(NFPSORT(JFP,IFPTR),JFLD)
            ENDDO
            DO JFP=IEND+1,NFPROMAL
              ZFP(JFP,JFLD)=0.
            ENDDO
          ENDDO

          CALL SC2WRG(NFPROMAL,IFPCT,NRFPOS,NIOFPR,ISLBRN,RFPBUF,
     &     NLENRFPBL,ISTARFPB,LIOFPR,IST,IEND,NPCKFFPR,NEXPBFPR,ZFP)

        ENDDO
      ENDDO

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     

      RETURN
      END SUBROUTINE SURFPBUF
