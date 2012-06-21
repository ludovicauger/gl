      SUBROUTINE FLTMODE(KVMOD,KVMODPP,KUMVMO)


      USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NCPEC    ,
     &            NCPEC2   ,NTMAX    ,NTPEC2
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : NPROCB
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPSP
      USE YOMLAP   , ONLY : NSTREL
      USE YOMNMIA  , ONLY : NVMODF   ,NVMODM   ,LTIDEDG  ,LINITER  ,
     &            LRPIMP   ,LNPROJ   ,LRPROJ   ,LGPROJ
      USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *FLTMODE*  - PROJECTION ONTO SUBSETS OF NORMAL MODES

!     Purpose.
!     --------
!                 Filtering of fields.

!**   Interface.
!     ----------
!        *CALL* *FLTMODE

!        Explicit arguments :   KVMOD   - number of vertical modes
!        --------------------   KVMODPP - number of vertical modes cal-
!                                         culated on this PE
!                               KUMVMO  - number of vertical modes for
!                                         each B-set

!        Implicit arguments :  - spectral arrays SPVOR,SPDIV,SPT and SPSP
!        --------------------                              (via YOMSP comdeck)
!                              - Logical switches are in YOMNMI

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!              RDPINMI : reading help arrays for implicit NMI
!              MO3DPRJ : projection 3D

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        BILL HECKLEY   *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-06-12
!     P. MARQUET  : 91-04-01  MIXED NMI ON THE GEOGRAPHIC SPHERE (TRAGEO)
!     P. MARQUET  : 91-07-07  psi AND khi TRANSFORMATION FOR TRAGEO
!     F. Rabier   : 91-08-28  call to MO3DPRJ
!     D. Giard    : 91-12-13  suppression of LLGEO and LLTRAGEO (useless)
!     D. Giard    : 92-01-16  correction of CALL ABOR1
!     D. Giard    : 92-01-20  read of help arrays for implicit nmi scheme
!     D. Giard    : 92-09-03  call to REMARK2
!     ECMWF       : 93-??-??  NVMOD --> NVMODM ; call to RDPINMI
!     D. Giard    : 93-03-19  truncation NTMAX in call to MO3DPRJ
!     M. Hamrud   : 93-11-09  memory savings
!     L Isaksen   : 95-06-06  reordering of spectral arrays
!     D. Giard    : 95-08-30  corrections
!     L Isaksen   : 96-05-05  more flexible handling of normal modes
!     E.Andersson : 96-07-08  Fujitsu vectorisation
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTEGER KUMVMO(NPROCB)

!*******************************************************
!**  ARRAYS ON THE T"NTMAX" OF THE TRANSFORMED SPHERE **
!*******************************************************
      REAL ZVORDI(NFLEVL,NTPEC2),ZDIVDI(NFLEVL,NTPEC2)
      REAL ZTDI(NFLEVL,NTPEC2),ZSPDI(NTPEC2)
!***********************************************************
!**  ARRAYS ON THE T"NCMAX" OF THE REAL GEOGRAPHIC SPHERE **
!***********************************************************
      REAL ZC(NCPEC2,NVMODM),ZDIAG(NCPEC2,NVMODM)
      REAL ZFP(NCPEC),ZFQ(NCPEC),ZB(NCPEC2),ZLOW(NCPEC2),ZUP(NCPEC2)

      CHARACTER*39 CLMARK

!      -----------------------------------------------------------------

!*       1.    PREAMBLE.
!              ---------

!         1.1   READ OF HELP ARRAYS FOR IMPLICIT NMI SCHEME

      IF (LRPIMP) THEN
        IMODES = NVMODF
        CALL RDPINMI(IMODES,ZFP,ZFQ,ZB,ZLOW,ZUP,ZC,ZDIAG)
      ENDIF

!         1.2  CHOOSE SUBSET OF HORIZONTAL MODES TO BE USED FOR PROJECTIONS

!        LINITER   LNPROJ   LRPROJ   LGPROJ      ISPACE   IMODE

!           T       ---      ---      ---          2        0
!           F        F       ---      ---          1        0
!           F        T        F        F           A B O R T
!           F        T        T        T           1        0
!           F        T        T        F           1        1
!           F        T        F        T           1        2

      IF (LINITER) THEN
        IMODE  = 0
        ISPACE = 2
      ELSE  IF (LNPROJ) THEN
        ISPACE = 1
        IF (LRPROJ) THEN
          IF (LGPROJ) THEN
            IMODE = 0
          ELSE
            IMODE = 1
          ENDIF
        ELSEIF (LGPROJ) THEN
          IMODE = 2
        ELSE
          WRITE(NULOUT,'('' *** PROJECTION REQUESTED BUT, BOTH '',
     &                   ''LRPROJ AND LGPROJ SET TO FALSE ***'')')
          CALL ABOR1('FLTMODE: ABOR1 CALLED')
        ENDIF
      ELSE
        IMODE  = 0
        ISPACE = 1
      ENDIF

!      -----------------------------------------------------------------

!*       2.    INITIALISATION OF FIELDS TO BE PROJECTED
!              ----------------------------------------


!         2.1  FIRST FILLING ARRAYS WITH 0. IF NSMAX < NTMAX (CAUTION)

!         2.2  COPYING SPECTRAL ARRAYS UP TO m=n=NSMAX


      IF (NSMAX.LT.NTMAX) THEN
        ZVORDI(:,:) = 0.
        ZDIVDI(:,:) = 0.
        ZTDI  (:,:) = 0.
        ZSPDI (:)   = 0.

        DO JK=1,NFLEVL
          DO J=1,NSPEC2
            I=NSTREL(J)
            ZVORDI(JK,I)=SPVOR(JK,J)
            ZDIVDI(JK,I)=SPDIV(JK,J)
            ZTDI  (JK,I)=SPT  (JK,J)
          ENDDO
        ENDDO

        IF (NPSP.EQ.1) THEN
          DO J=1,NSPEC2
            I=NSTREL(J)
            ZSPDI(I)=SPSP(J)
          ENDDO
        ELSE
          ZSPDI(:)=-99999.
        ENDIF
      ELSE
        ZVORDI(1:NFLEVL,:)=SPVOR(1:NFLEVL,:)
        ZDIVDI(1:NFLEVL,:)=SPDIV(1:NFLEVL,:)
        ZTDI  (1:NFLEVL,:)=SPT  (1:NFLEVL,:)

        IF (NPSP.EQ.1) THEN
          ZSPDI(:)=SPSP(:)
        ELSE
          ZSPDI(:)=-99999.
        ENDIF
      ENDIF

!      -----------------------------------------------------------------

!*       3.    PROJECTION ON MODES
!              -------------------


      LTIDEDG = .FALSE.
      CALL MO3DPRJ(IMODE,ISPACE,KVMOD,KVMODPP,KUMVMO,ZVORDI,ZDIVDI,ZTDI,
     &             ZSPDI,ZC,ZB,ZUP,ZDIAG,ZLOW,ZFQ,ZFP)

!      -----------------------------------------------------------------

!*       4.    UPDATE VARIABLES
!              ----------------

      IF (NSMAX.LT.NTMAX) THEN
        DO JK=1,NFLEVL
!OCL NOALIAS
          DO J=1,NSPEC2
            I=NSTREL(J)
            SPVOR(JK,J)=ZVORDI(JK,I)
            SPDIV(JK,J)=ZDIVDI(JK,I)
            SPT  (JK,J)=ZTDI  (JK,I)
          ENDDO
        ENDDO

        IF (NPSP.EQ.1) THEN
!OCL NOALIAS
          DO J=1,NSPEC2
            I=NSTREL(J)
            SPSP(J)=ZSPDI(I)
          ENDDO
        ENDIF
      ELSE
        SPVOR(1:NFLEVL,:)=ZVORDI(1:NFLEVL,:)
        SPDIV(1:NFLEVL,:)=ZDIVDI(1:NFLEVL,:)
        SPT  (1:NFLEVL,:)=ZTDI  (1:NFLEVL,:)

        IF (NPSP.EQ.1) THEN
          SPSP(:)=ZSPDI(:)
        ENDIF
      ENDIF

      IF (LNPROJ) THEN
        WRITE (UNIT=CLMARK,FMT='('' INITIAL. , PROJECTION '')')
        WRITE(NULERR,*) CLMARK
      ENDIF

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE FLTMODE
