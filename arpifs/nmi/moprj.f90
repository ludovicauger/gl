      SUBROUTINE MOPRJ(PVORI,PDIVI,PHGTI,PVORO,PDIVO,PHGTO,
     &                 PCL,PBL,PUPL,PDIAGL,PLOWL,PFQ,PFP,
     &                 KVMOD,KMO,KVMO,KM,KSPACE)


      USE YOMDIM   , ONLY : NCMAX    ,NXMAX
      USE YOMCST   , ONLY : ROMEGA
      USE YOMCT0   , ONLY : NPRINTLEV
      USE YOMLUN   , ONLY : NULOUT   ,NTIDE    ,NULERR
      USE YOMDYN   , ONLY : SIVP
      USE YOMNMIA  , ONLY : NLEX     ,NTIDLEN  ,NVMODT   ,NTIDL    ,
     &            NTIDMIN  ,NOPTEME  ,NOPTDIA  ,LNMIDB   ,LEXTIDE  ,
     &            LTIDEDG  ,LTIDCEP  ,LTIDEME  ,LRPIMP   ,LFLTBAL  ,
     &            LIFILT
      USE YOMNMIB  , ONLY : LTYPGR   ,LTYPDB   ,LTYPTD   ,FREQ     ,
     &            FREQ2    ,FILT     ,TIDET    ,TIDE
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NPROCM

#ifdef DOC

!**** *MOPRJ* - ROUTINE TO PROJECT ON ROSSBY OR GRAVITY MODES,
!               FOR A SINGLE VERTICAL MODE (EXPLICIT, IMPLICIT OR MIXED SCHEME)

!     PURPOSE.   TO PROJECT VORTICITY,DIVERGENCE AND HEIGHT ON
!     --------   THE ROSSBY MODES OR THE GRAVITY MODES. KMO INDICATES
!                THE KIND OF PROJECTION REQUESTED IN HOUGH SPACE.
!                    KMO = 0 : NO PROJECTION REQUESTED
!                    KMO = 1 : PROJECT ON ROSSBY  MODES
!                    KMO = 2 : PROJECT ON GRAVITY MODES
!                    KMO = 3 : COMPUTE THE NMI INCREMENTS
!                              (PROJ. ON GRAV. MODES AND DIVIDE BY FREQ.)
!                    KMO = 4 : SAME AS 3 EXCEPT FOR THE PHYSICAL TENDENCIES


!**   INTERFACE.
!     ----------
!        *CALL* *MOPRJ(PVORI,PDIVI,PHGTI,PVORO,PDIVO,PHGTO,
!    1                 PCL,PBL,PUPL,PDIAGL,PLOWL,PFQ,PFP,
!    2                 KMO,KVMO,KM,KSPACE)*

!        EXPLICIT ARGUMENTS :
!        --------------------
!    PVORI     - VORTICITY     I
!    PDIVI     - DIVERGENCE    I - INPUT
!    PHGTI     - GEOPOTENTIAL  I
!    PVORO     - VORTICITY     O
!    PDIVO     - DIVERGENCE    O - OUTPUT
!    PHGTO     - GEOPOTENTIAL  O
!    PCL to PFP - HELP ARRAYS FOR IMPLICIT NMI
!    KMO       - SWITCH FOR PROJECTION REQUESTED
!    KVMO      - INDEX OF VERTICAL MODE
!    KM    - INDEX OF WAVE NUMBER
!    KSPACE- SWITCH FOR FINAL SPACE OF FIELDS
!       1 - Results in the spectral space (arrays PVORO, PDIVO and PHGTO)
!       2 - Results left in HOUGH space (diab. tend. : array FILT in YOMNMIB)

!        IMPLICIT ARGUMENTS :
!        --------------------
!    LRPIMP (YOMNMIA) : .T. if IMPLICIT or MIXED NMI req. (otherwise EXPLICIT)
!    LTIDEDG (YOMNMIA): .T. ->  CEP scheme : if diagnostic of TIDES req.
!              In such case the total tendencies are first set up in TIDE array.
!                           ->  EME scheme : if diabatic treatments req.
!              (including exclusion of tides)
!    LFLTBAL (YOMNMIA): .T. if Hough filtering in variational analysis
!    other logical switches in YOMNMIA (LNMIDB,LEXTIDE,LTIDCEP,LTIDEME,LIFILT)
!    NLEX   (YOMNMIA) : IMPLICIT NMI above N=NLEX
!    LTYPGR (YOMNMIB) : .F. ==> ROSSBY, .T. ==> GRAVITY
!    LTYPDB (YOMNMIB) : .T. for diabatic components
!    LTYPTD (YOMNMIB) : .T. for  tidal   components
!    FREQ(2)(YOMNMIB) : Frequencies of HOUGH modes
!   used for CEP scheme only :
!    FILT   (YOMNMIB) : Filtered diabatic tendencies
!    TIDET  (YOMNMIB) : Time-filtered tidal signal to be excluded
!    TIDE   (YOMNMIB) : Tidal signal (time series)
!    NOPTDIA(YOMNMIA) -> contents of the tidal file
!   used for EMERAUDE scheme only :
!    NOPTEME(YOMNMIA) : filtering of total tendencies at the last iteration :
!         1 : no filtering
!         2 : explicit components only
!         3 : diabatic (explicit) components only (according to LTYPDB)

!   (LTYPxx, FILT, TIDET, TIDE, FREQ and FREQ2 are arrays, see YOMNMIB)


!     METHOD.   THE FIELDS ARE REORDERED AND NORMALIZED. WE GO INTO NORMAL
!     -------   MODE SPACE BY MULTIPLYING BY THE MATRIX CONSISTING OF THE
!               "STANDARD SPACE" EXPRESSED IN NORMAL MODES.THIS MATRIX HAS
!               BEEN PREVIOUSLY COMPUTED BY SUMODE3. AFTER THAT A FILTER IS
!               APPLIED TO THE NORMAL MODES (EXPLICIT NMI CASE), OR IMPLICIT
!               MACHENHAUER INCREMENTS ARE COMPUTED (IMPLICIT NMI CASE).
!               FINALLY WE GO BACK TO " STANDARD SPACE" AND PUT THE FIELD
!               BACK IN "PVOR-PDIV-PHGT" FORM (WITH MIXED SCHEME IF NEEDED).

!     EXTERNALS.
!     ----------  SPEHOU3 - SPECTRAL TO HOUGH TRANSFORM (NCMAX --> NXMAX)
!                 HOUSPE3 - HOUGH TO SPECTRAL TRANSFORM (NXMAX --> NCMAX)
!                 SPEIMP  - SPECTRAL TO "IMPLICIT" TRANSFORM (AND REVERSE)
!                 MULTF   - MULTIPLY BY IMPLICIT OPERATOR "F"
!                 SGTSL   - CRAY ROUTINE TO SOLVE TRIDIAG. LINEAR SYSTEMS
!                           (A LINPACK SUBROUTINE)
!                 FTIDEME - MODIFY TENDENCIES FOR TIDAL WAVES (EME)

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        CLIVE TEMPERTON *ECMWF*
!        -- BASED ON THE ROUTINE SCMPRJ WRITTEN BY
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 88-05-25   (SCMPRJ)
!        BILL HECKLEY : 88-12-07   SEPARATE CODE FOR HOUGH TO SPECTRAL
!                                  AND SPECTRAL TO HOUGH TRANSFORMS.
!        C. TEMPERTON : 90-01-09   SCMPRJ => MOPRJ
!        P. MARQUET   : 90-12-15   INTRODUCTION OF IMPLICIT NMI (T"NSMAX")
!        P. MARQUET   : 91-02-15   MIXED "EXPLICIT/IMPLICIT" (NXMAX and NCMAX)
!                     I          : 1. Transformation back to spectral space
!                     I 91-01-22 :    optional for filter scheme (LIFILT and
!        Bill HECKLEY I          :    KSPACE=2)
!           and       I    to    : 2. During NMI (KMO=3), add filtered diabatic
!        P.   MARQUET I          :    tendencies to adiabatic terms (LNMIDB).
!                     I 91-04-01 : 3. Option to exclude tidal signal from the
!                     I          :    initialisation scheme (KMO=2 and LEXTIDE).
!                     I          : 4. New arrays LTYPxx and new dim. of FREQ2
!        P. MARQUET   : 91-10-15   The treatment of tidal components is checked
!                                  The array TIDE is updated for the present run
!                                  (sections 1.2.1 and 1.2.2)
!        D. GIARD     : 92-10-30   EMERAUDE diabatic scheme
!        C. TEMPERTON : 93-11-01 : Changes to shape and contents of tidal file
!                                  (for ECMWF tidal treatment)
!        D. GIARD     : 94-02-08   restoring ARPEGE tidal file ; NOPTDIA
!        L. ISAKSEN   : 94-11-11   Move MACROTASKING TO A HIGHER LEVEL
!        D. GIARD and
!        L. ISAKSEN   : 95-02-08   Cleaning and local treatment of implicit help arrays
!        J.N THEPAUT  : 96-06-20   Introduction of KMO = 4.
!        L. ISAKSEN   : 95-06-06   Change interface to PFQ, PFP

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!***************************************************************
!**   LARGE IMPLICIT TRUNCATION ON THE REAL GEOGRAPHIC SPHERE **
!***************************************************************
      REAL PVORI(2*(NCMAX+1-KM)),PDIVI(2*(NCMAX+1-KM)),
     &     PHGTI(2*(NCMAX+1-KM))
      REAL PVORO(2*(NCMAX+1-KM)),PDIVO(2*(NCMAX+1-KM)),
     &     PHGTO(2*(NCMAX+1-KM))
      REAL PCL(2*(NCMAX+1-KM)),PBL(2*(NCMAX+1-KM)),PUPL(2*(NCMAX+1-KM)),
     &     PDIAGL(2*(NCMAX+1-KM)),PLOWL(2*(NCMAX+1-KM))
      REAL PFQ(KM:NCMAX),PFP(KM:NCMAX)

      REAL ZVORM(2*(NCMAX+1-KM)),ZDIVM(2*(NCMAX+1-KM)),
     &     ZHGTM(2*(NCMAX+1-KM))
      REAL ZVOR (2*(NCMAX+1-KM)),ZDIV (2*(NCMAX+1-KM)),
     &     ZHGT (2*(NCMAX+1-KM))
      REAL ZLOW(2*(NCMAX+1-KM)),ZDIAG(2*(NCMAX+1-KM)),
     &     ZUP(2*(NCMAX+1-KM)),ZW(2*(NCMAX+1-KM))
!***************************************************************
!**   SMALL EXPLICIT TRUNCATION ON THE REAL GEOGRAPHIC SPHERE **
!***************************************************************
      REAL ZVORO(2*(NCMAX+1-KM)),ZDIVO(2*(NCMAX+1-KM)),
     &     ZHGTO(2*(NCMAX+1-KM))
      REAL ZF1(6*(NXMAX+1)),ZF2(6*(NXMAX+1))

!     ------------------------------------------------------------------
      INFO=0
      LLPRINT=KM.EQ.1.OR.
     &      (MYPROC.EQ.1.AND.KM.EQ.0.AND.NPROCM(1).NE.MYSETA)

!*    1.  EXPLICIT PROJECTIONS.
!         ---------------------

!*    *** BEGINING OF THE EXPLICIT PART ***
      IF ( ((.NOT.LRPIMP) .OR. (LRPIMP.AND.NLEX.NE.0))
     &       .AND.KM.LE.NXMAX) THEN

! Pointers :
! IXMVAL = index in arrays LTYPGR, LTYPDB, FREQ2, FILT
! IXPEC  = number of meridional modes  = number of Hough components to handle/6
! ISKIP  = index in array LTYPTD (m=1,2)
! ITIDE  = index in arrays TIDE/TIDET (m=1,2)
! IMAXT  = number of Hough components to handle in arrays TIDE/TIDET (m=1,2)

!                       m=0        m=1       m=2
!                     --------   -------   -------
! m=1   IXMVAL   = 6*( NXMAX+1                     )
!       IXPEC*6  = 6*(            NXMAX            )
!       ISKIP    = 6*          (                   ) = 0
!       ITIDE    = 6*          (                   ) = 0  NOPTDIA=1 or 3
!       IMAXT    = 6*          (  NXMAX            ) = 0
!       ITIDE    = 4*          (                   ) = 0  NOPTDIA=2 or 4
!       IMAXT    = 4*          ( NTIDL+1           ) = 0

! m=2   IXMVAL   = 6*( NXMAX+1 +  NXMAX            )
!       IXPEC*6  = 6*(                     NXMAX-1 )
!       ISKIP    = 6*          (  NXMAX            )
!       ITIDE    = 6*          (  NXMAX            )      NOPTDIA=1 or 3
!       IMAXT    = 6*          (           NXMAX-1 )
!       ITIDE    = 4*          ( NTIDL+1           )      NOPTDIA=2 or 4
!       IMAXT    = 4*          (           NTIDL+1 )

        IXMVAL=(KM*(NXMAX+1)-KM*(KM-1)/2)*6
        IXPEC=NXMAX+1-KM
        IF ((KM.EQ.1.OR.KM.EQ.2).AND.(KVMO.LE.NVMODT).AND.LEXTIDE) THEN
          IF (KM.EQ.1) THEN
            ISKIP = 0
          ELSEIF (KM.EQ.2) THEN
            ISKIP = 6*NXMAX
          ENDIF
          IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.3) THEN
            ITIDE = ISKIP
            IMAXT = 6*IXPEC
            LLT   = .FALSE.
          ELSEIF (NOPTDIA.EQ.2.OR.NOPTDIA.EQ.4) THEN
            IF (KM.EQ.1) THEN
              ITIDE = 0
            ELSEIF (KM.EQ.2) THEN
              ITIDE = 4*(NTIDL+1)
            ENDIF
            IMAXT = 4*(NTIDL+1)
            LLT   = .TRUE.
          ENDIF
        ENDIF


!*    -- 1.0  TRANSFORM FROM SPECTRAL SPACE TO "HOUGH" SPACE
        CALL SPEHOU3(PVORI,PDIVI,PHGTI,ZF2,KVMO,KM)


!*    -- 1.1  FILTER HOUGH PROJECTIONS ACCORDING TO "LTYPDB"
!*            (see SUMODE3 for set up of LTYPDB)
        IF (LIFILT) THEN
          IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &     '' FILTERING DIABATIC HOUGH PROJECTIONS ACCORDING TO'',
     &     '' "LTYPDB" ARRAY, VERTICAL MODE NUMBER'',I4)') KVMO
          DO J=1,6*IXPEC
            IF ( LTYPDB(IXMVAL+J,KVMO) ) THEN
              ZF2(J) = ZF2(J)
            ELSE
              ZF2(J) = 0.
            ENDIF
          ENDDO
          DO J=1,6*IXPEC
            FILT(IXMVAL+J,KVMO) = ZF2(J)
          ENDDO
        ENDIF

!*    -- 1.2  TREATMENT OF THE TIDAL INFORMATION.

!*    -- 1.2.1  SET UP OF THE PRESENT TOTAL COMPONENTS  (adiab + filt. diab.)
!               IN THE TIDAL FILE "TIDE" (at position NTIDLEN).
!               (only for the FIRST iteration of NMI and for KVMO.LE.NVMODT)
!               (see the set up of LTIDEDG in NNMI3)

!     ------------------------------------------------------
        IF ( LTIDEDG .AND. LTIDCEP .AND.
     &   (KVMO.LE.NVMODT) .AND. (KM.EQ.1.OR.KM.EQ.2) ) THEN
!     ------------------------------------------------------
          IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &     '' SET UP OF THE TOTAL TENDENCIES AT THE PRESENT TIME'',
     &     '' VERTICAL MODE'',I4,'', CYCLE NUMBER'',I4,
     &     '' IN THE FILE NTIDE'')') KVMO,NTIDLEN
!       ZF2  : adiabatic tendencies.
!       FILT : physical filtered tendencies.
!       TIDE : total tendencies at time "t" (NOPTDIA=1,3)
!       TIDE : increments induced by total tendencies at time "t" (NOPTDIA=2,4)

          IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.3) THEN
            DO J=1,6*IXPEC
              TIDE(KVMO,J+ITIDE,NTIDLEN) = ZF2(J) + FILT(J+IXMVAL,KVMO)
            ENDDO
          ELSEIF (NOPTDIA.EQ.2.OR.NOPTDIA.EQ.4) THEN
            IJ=1
            DO J=1,6*IXPEC,2
              IF (LTYPTD(J+ISKIP)) THEN
                ZSC=1.0/(2.0*ROMEGA*SQRT(SIVP(KVMO))*FREQ2(J+IXMVAL,
     &           KVMO))
                TIDE(KVMO,IJ+ITIDE,NTIDLEN) =
     &           -ZSC*(ZF2(J+1)+FILT(J+IXMVAL+1,KVMO))
                TIDE(KVMO,IJ+ITIDE+1,NTIDLEN)=
     &           ZSC*( ZF2(J) + FILT(J+IXMVAL,KVMO) )
                IJ=IJ+2
              ENDIF
            ENDDO
          ENDIF

!*    -- 1.2.2  DIAGNOSTIC OF TIDAL SIGNALS (TIDE --> TIDET)
!               (only for the FIRST iteration of NMI and for KVMO.LE.NVMODT)
!               (see the set up of LTIDEDG in NNMI3)

!---------------------------
!   Coef. of Fourier anal. |-------------------------------
!--------------------------|  JD     JD+1    JD+2   JD+3  |
!       (Diurnal)     m=1 :   -i      -1      +i     +1   |
!    (Semi-Diurnal)   m=2 :   -1      +1      -1     +1   |
!     ------------------------------------------------------------------
! |  m=1 :      JD   JD+1   JD+2   JD+3  |  m=2 :      JD   JD+1   JD+2   JD+3 |
! |------ Re : +Im   -Re    -Im    +Re   |------ Re : -Re   +Re    -Re    +Re  |
! |       Im : -Re   -Im    +Re    +Im   |       Im : -Im   +Im    -Im    +Im  |
!     ------------------------------------------------------------------

!       There is now a continuous serie of data in the file "TIDE",
!       from "1" to "NTIDLEN" positions.
!       Data from   "mod(NTIDLEN,4) + 1"   to  "NTIDLEN"  are used.
!       (It is thus a length multiple of 4).

          IMAX   = NTIDLEN
          IMOD4  = MOD( IMAX , 4 )
          ILEN   = IMAX - IMOD4

!         If the time series is not long enough, it is not possible
!       to compute the Fourier analysis. The minimum value is
!       equal to NTIDMIN, the minimum number of cycles (e.x. 4 if only
!       one day is required..., see YOMNMI, SUNMI and NAMNMI).
!         But even if the diagnostic is not realized, the present total
!       tendencies have been written in TIDE(..,.., NTIDLEN), see the
!       section 1.2.1 above. The unit NTIDE will be closed with a
!       KEEP option, after copying the total tendencies of the present run
!       (see UPDTIDE...).

          IF (ILEN.GE.NTIDMIN) THEN
            IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' DIAGNOSTIC OF TIDAL SIGNAL'',
     &       '', VERTICAL MODE NUMBER'',I4)') KVMO
          ELSE
            IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' A DIAGNOSTIC OF THE TIDAL SIGNAL CANNOT BE '',
     &       ''REALIZED, VERTICAL MODE NUMBER'',I4,/,''  THE LENGTH''
     &       ,'' OF THE TIME SERIES IS NOT LONG ENOUGH.'')') KVMO
          ENDIF


          IF (ILEN.GE.NTIDMIN) THEN

            ZNORM  = 1. / REAL( ILEN )
            IF (KM.EQ.1) THEN

!           DIURNAL TIDE (m=1) :

              DO J=1,IMAXT/2
                IJ = ITIDE + 2*J-1
                TIDET(KVMO,IJ  ) = 0.0
                TIDET(KVMO,IJ+1) = 0.0
                IF (LLT.OR.LTYPTD(IJ)) THEN
                  DO JD = 1+IMOD4 , IMAX , 4
!             Real part :
                    TIDET(KVMO,IJ  ) = TIDET(KVMO,IJ  ) + ZNORM *
     &               ( +TIDE(KVMO,IJ+1,JD  ) - TIDE(KVMO,IJ  ,JD+1)
     &               -TIDE(KVMO,IJ+1,JD+2) + TIDE(KVMO,IJ  ,JD+3) )
                  ENDDO
                  DO JD = 1+IMOD4 , IMAX , 4
!             Imaginary part :
                    TIDET(KVMO,IJ+1) = TIDET(KVMO,IJ+1) + ZNORM *
     &               ( -TIDE(KVMO,IJ  ,JD  ) - TIDE(KVMO,IJ+1,JD+1)
     &               +TIDE(KVMO,IJ  ,JD+2) + TIDE(KVMO,IJ+1,JD+3) )
                  ENDDO
                ENDIF
              ENDDO

            ELSEIF (KM.EQ.2) THEN
!           SEMI-DIURNAL TIDE (m=2) :

              DO J=1,IMAXT
                IJ = ITIDE + J
                TIDET(KVMO,IJ) = 0.0
                IF (LLT.OR.LTYPTD(IJ)) THEN
                  DO JD = 1+IMOD4 , IMAX , 4
                    TIDET(KVMO,IJ) = TIDET(KVMO,IJ) + ZNORM *
     &               ( -TIDE(KVMO,IJ,JD  ) + TIDE(KVMO,IJ,JD+1)
     &               -TIDE(KVMO,IJ,JD+2) + TIDE(KVMO,IJ,JD+3) )
                  ENDDO
                ENDIF
              ENDDO
            ENDIF

          ELSE

            IF (KM.EQ.1) THEN

!           DIURNAL TIDE (m=1) :
              DO J=1,IMAXT
                IJ = ITIDE + J
                TIDET(KVMO,IJ) = 0.0
              ENDDO

            ELSEIF (KM.EQ.2) THEN
!           SEMI-DIURNAL TIDE (m=2) :
              DO J=1,IMAXT
                IJ = ITIDE + J
                TIDET(KVMO,IJ) = 0.0
              ENDDO
            ENDIF

          ENDIF
!     -----
        ENDIF
!     -----

!*    -- 1.3   NO PROJECTION.
        IF(KMO.EQ.0)THEN
          IF (.NOT.LIFILT) THEN
            IF(LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &           '' NO PROJECTION REQUESTED (EXPLICIT CASE)'',
     &           '', VERTICAL MODE NUMBER'',I4)') KVMO
          ELSE
            IF(LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' (NO MORE PROJECTION REQUESTED IN MOPRJ, EXPLICIT 
     &  CASE)'')')
          ENDIF
          DO J=1,6*IXPEC
            ZF1(J)=ZF2(J)
          ENDDO


!*    -- 1.4   PROJECTION ON ROSSBY MODES.
        ELSEIF(KMO.EQ.1)THEN
          IF (.NOT.LFLTBAL.AND.LLPRINT) WRITE(UNIT=NULOUT,FMT='(
     &     '' PROJECTION ON ROSSBY MODES (EXPLICIT CASE)'',
     &     '', VERTICAL MODE NUMBER'',I4)') KVMO
          DO J=1,6*IXPEC
            IF ( LTYPGR(IXMVAL+J,KVMO) ) THEN
              ZF1(J) = 0.
            ELSE
              ZF1(J) = ZF2(J)
            ENDIF
          ENDDO


!*    -- 1.5   PROJECTION ON GRAVITY MODES.
!*             (only ADIABATIC part,  or "ADIAB.+DIAB." if LNMIDB,
!*              or "ADIAB.+DIAB.-TIDES" if LNMIDB and LEXTIDE)
        ELSEIF(KMO.EQ.2) THEN

!*       --> 1.5.1 ADD FILTERED TENDENCIES TO GRAVITY WAVE TERMS (CEP)
!*       --> 1.5.1 USE TOTAL TENDENCIES AT THE LAST ITERATION
!*                 AND FILTER THEM IF NOPTEME= 3 (EMERAUDE)
          IF (LNMIDB.AND.LTIDCEP .AND. .NOT.LFLTBAL) THEN
            IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' ADD FILTERED PHYSICAL TENDENCIES'',
     &       '', VERTICAL MODE NUMBER'',I4)') KVMO
            DO J=1,6*IXPEC
              IF ( LTYPDB(IXMVAL+J,KVMO) ) THEN
                ZF2(J) = ZF2(J) + FILT(IXMVAL+J,KVMO)
              ENDIF
            ENDDO
          ENDIF
          IF (LTIDEDG.AND.LTIDEME.AND.(NOPTEME.EQ.3)
     &     .AND. .NOT.LFLTBAL) THEN
            IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' FILTER TOTAL TENDENCIES, VERTICAL MODE NUMBER'',I4)') 
     &  KVMO
            DO J=1,6*IXPEC
              IF ( .NOT. LTYPDB(IXMVAL+J,KVMO) ) THEN
                ZF2(J) = 0.
              ENDIF
            ENDDO
          ENDIF

          IF (KM.EQ.1.OR.KM.EQ.2) THEN

!*         --> 1.5.2 EXCLUDE THE TIDAL SIGNALS
            IF (LEXTIDE.AND.LTIDCEP.AND.(KVMO.LE.NVMODT)
     &       .AND. .NOT.LFLTBAL) THEN
              IMAX   = NTIDLEN
              IMOD4  = MOD( IMAX , 4 )
              ILEN   = IMAX - IMOD4
              IF (ILEN.GE.NTIDMIN) THEN
                IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &           '' EXCLUDE THE TIDAL SIGNAL'',
     &           '', VERTICAL MODE NUMBER'',I4)') KVMO
                IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.3) THEN
                  DO J=1,6*IXPEC
                    IF ( LTYPTD(J+ISKIP) ) THEN
                      ZF2(J) = ZF2(J) - TIDET(KVMO,J+ITIDE)
                    ENDIF
                  ENDDO
                ELSEIF (NOPTDIA.EQ.2.OR.NOPTDIA.EQ.4) THEN
                  IJ=1
                  DO J=1,6*IXPEC,2
                    IF ( LTYPTD(J+ISKIP) ) THEN
                      ZSC=2.0*ROMEGA*SQRT(SIVP(KVMO))*FREQ2(J+IXMVAL,
     &                 KVMO)
                      ZF2(J  ) = ZF2(J  ) - ZSC*TIDET(KVMO,IJ+ITIDE+1)
                      ZF2(J+1) = ZF2(J+1) + ZSC*TIDET(KVMO,IJ+ITIDE  )
                      IJ = IJ+2
                    ENDIF
                  ENDDO
                ENDIF
              ELSE
                IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &           '' THE TIDAL SIGNAL CANNOT BE EXCLUDED,'',
     &           '' VERTICAL MODE NUMBER'',I4,/,''  THE LENGTH'',
     &           '' OF THE TIME SERIES IS NOT LONG ENOUGH.'')') KVMO
              ENDIF
            ENDIF
            IF (LTIDEDG.AND.LEXTIDE.AND.LTIDEME.AND.(KVMO.LE.NVMODT)
     &       .AND. .NOT.LFLTBAL) THEN
              IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &         '' CORRECT THE TIDAL SIGNAL, VERTICAL MODE NUMBER'',
     &         I4)') KVMO
              DO J=1,6*IXPEC
                IF ( LTYPTD(J+ISKIP) ) THEN
                  ZF2(J) = ZF2(J)*FTIDEME(J+IXMVAL,KVMO,KVMOD)
                ENDIF
              ENDDO
            ENDIF

          ENDIF

!*       --> 1.5.3 PROJECTION ONTO THE GRAVITY MODES SUBSET OF THE TENDENCIES
!*                 (only ADIAB.,  or "ADIAB.+DIAB." if LNMIDB,
!*                  or "ADIAB.+DIAB.-TIDES" if LNMIDB and LEXTIDE)
          IF (.NOT.LFLTBAL.AND.LLPRINT.AND.NPRINTLEV.GE.1)
     &     WRITE(UNIT=NULOUT,FMT='(
     &     '' PROJECTION ON GRAVITY MODES (EXPLICIT CASE)'',
     &     '', VERTICAL MODE NUMBER'',I4)') KVMO
          DO J=1,6*IXPEC
            IF ( LTYPGR(IXMVAL+J,KVMO) ) THEN
              ZF1(J) = ZF2(J)
            ELSE
              ZF1(J) = 0.
            ENDIF
          ENDDO


!*    -- 1.6 PROJECTION ON GRAVITY MODES, DIVISION BY
!*           "2*OMEGA*FREQUENCY" AND MULTIPLICATION BY "i".
        ELSEIF(KMO.EQ.3) THEN

!*       --> 1.6.1 ADD FILTERED TENDENCIES TO GRAVITY WAVE TERMS (CEP)
!*       --> 1.6.1 USE TOTAL TENDENCIES AT THE LAST ITERATION
!*                 AND FILTER THEM IF NOPTEME= 3 (EMERAUDE)
          IF (LNMIDB.AND.LTIDCEP) THEN
            IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' ADD FILTERED PHYSICAL TENDENCIES TO GRAVITY WAVE'',
     &       '' TERMS, VERTICAL MODE NUMBER'',I4)') KVMO
            DO J=1,6*IXPEC
              IF ( LTYPDB(IXMVAL+J,KVMO) ) THEN
                ZF2(J) = ZF2(J) + FILT(IXMVAL+J,KVMO)
              ENDIF
            ENDDO
          ENDIF
          IF (LTIDEDG.AND.LTIDEME.AND.(NOPTEME.EQ.3)) THEN
            IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' FILTER TOTAL TENDENCIES, VERTICAL MODE NUMBER'',I4)') 
     &  KVMO
            DO J=1,6*IXPEC
              IF ( .NOT. LTYPDB(IXMVAL+J,KVMO) ) THEN
                ZF2(J) = 0.
              ENDIF
            ENDDO
          ENDIF

          IF (KM.EQ.1.OR.KM.EQ.2) THEN

!*         --> 1.6.2 EXCLUDE THE TIDAL SIGNALS FROM INITIALISATION
            IF (LEXTIDE.AND.LTIDCEP.AND.(KVMO.LE.NVMODT)) THEN
              IMAX   = NTIDLEN
              IMOD4  = MOD( IMAX , 4 )
              ILEN   = IMAX - IMOD4
              IF (ILEN.GE.NTIDMIN) THEN
                IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &           '' EXCLUDE THE TIDAL SIGNAL'',
     &           '', VERTICAL MODE NUMBER'',I4)') KVMO
                IF (NOPTDIA.EQ.1.OR.NOPTDIA.EQ.3) THEN
                  DO J=1,6*IXPEC
                    IF ( LTYPTD(J+ISKIP) ) THEN
                      ZF2(J) = ZF2(J) - TIDET(KVMO,J+ITIDE)
                    ENDIF
                  ENDDO
                ELSEIF (NOPTDIA.EQ.2.OR.NOPTDIA.EQ.4) THEN
                  IJ=1
                  DO J=1,6*IXPEC,2
                    IF ( LTYPTD(J+ISKIP) ) THEN
                      ZSC=2.0*ROMEGA*SQRT(SIVP(KVMO))*FREQ2(J+IXMVAL,
     &                 KVMO)
                      ZF2(J  ) = ZF2(J  ) - ZSC*TIDET(KVMO,IJ+ITIDE+1)
                      ZF2(J+1) = ZF2(J+1) + ZSC*TIDET(KVMO,IJ+ITIDE  )
                      IJ=IJ+2
                    ENDIF
                  ENDDO
                ENDIF
              ELSE
                IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &           '' THE TIDAL SIGNAL CANNOT BE EXCLUDED,'',
     &           '' VERTICAL MODE NUMBER'',I4,/,''  THE LENGTH'',
     &           '' OF THE TIME SERIES IS NOT LONG ENOUGH.'')') KVMO
              ENDIF
            ENDIF
            IF (LTIDEDG.AND.LEXTIDE.AND.LTIDEME.AND.KVMO.LE.NVMODT) THEN
              IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &         '' CORRECT THE TIDAL SIGNAL, VERTICAL MODE NUMBER'',
     &         I4)') KVMO
              DO J=1,6*IXPEC
                IF ( LTYPTD(J+ISKIP) ) THEN
                  ZF2(J) = ZF2(J)*FTIDEME(J+IXMVAL,KVMO,KVMOD)
                ENDIF
              ENDDO
            ENDIF

          ENDIF

!*       --> 1.6.3 RETAIN ONLY GRAVITY MODES AND DIVIDE BY "-i*FREQUENCY"
!*                 (Machenhauer step of the NMI sheme)
          IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &     '' PROJ. ON GRAVITY MODES, DIVISION BY -i*FREQUENCY'',
     &     '' (EXPLICIT CASE), VERTICAL MODE NUMBER'',I4)') KVMO

          ZOME2=2.*ROMEGA
!DIR$ IVDEP
!OCL NOVREC
          DO J=1,3*IXPEC
            IF ( LTYPGR(IXMVAL+2*J,KVMO) ) THEN
              ZF1(2*(J-1)+1)=- ZF2(2*(J-1)+2)/(ZOME2*FREQ(J+IXMVAL/2,
     &         KVMO))
              ZF1(2*(J-1)+2)=  ZF2(2*(J-1)+1)/(ZOME2*FREQ(J+IXMVAL/2,
     &         KVMO))
            ELSE
              ZF1(2*(J-1)+1) = 0.
              ZF1(2*(J-1)+2) = 0.
            ENDIF
          ENDDO

!*    -- 1.7 PROJECTION ON GRAVITY MODES, DIVISION BY
!*           "2*OMEGA*FREQUENCY" AND MULTIPLICATION BY "i", EXCEPT
!*           FOR THE LARGEST SCALE MODES (DEFINED BY LTYPDB).
        ELSEIF(KMO.EQ.4) THEN

!*       --> 1.7.1 SET LARGEST SCALE MODES TENDENCIES TO 0.

          IF (LNMIDB) THEN
            IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &       '' SET LARGEST SCALE TENDENCIES TO 0. '',
     &       '' VERTICAL NUMBER '',I4)') KVMO
            DO J=1,6*IXPEC
              IF ( LTYPDB(IXMVAL+J,KVMO) ) THEN
                ZF2(J) = 0.
              ENDIF
            ENDDO
          ENDIF


!*       --> 1.7.2 RETAIN ONLY GRAVITY MODES AND DIVIDE BY "-i*FREQUENCY"
!*                 (Machenhauer step of the NMI sheme)
          IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &     '' PROJ. ON NON PHYS. G. MODES, DIV. BY -i*FREQUENCY'',
     &     '' (EXPLICIT CASE), VERTICAL MODE NUMBER'',I4)') KVMO

          ZOME2=2.*ROMEGA
!DIR$ IVDEP
!OCL NOVREC
          DO J=1,3*IXPEC
            IF ( LTYPGR(IXMVAL+2*J,KVMO) ) THEN
              ZF1(2*(J-1)+1)=- ZF2(2*(J-1)+2)/(ZOME2*FREQ(J+IXMVAL/2,
     &         KVMO))
              ZF1(2*(J-1)+2)=  ZF2(2*(J-1)+1)/(ZOME2*FREQ(J+IXMVAL/2,
     &         KVMO))
            ELSE
              ZF1(2*(J-1)+1) = 0.
              ZF1(2*(J-1)+2) = 0.
            ENDIF
          ENDDO

!*    *** END OF "KMO= 0, 1, 2, 3 or 4" ***
        ENDIF


!*    -- 1.8  TRANSFORM FROM "HOUGH" SPACE TO SPECTRAL SPACE.
        IF (KSPACE.NE.2) THEN
          CALL HOUSPE3(ZF1,ZVORO,ZDIVO,ZHGTO,KVMO,KM)
        ENDIF

!*    *** END OF EXPLICIT PART ***
      ENDIF

!     ------------------------------------------------------------------

!     2.  IMPLICIT PROJECTIONS.
!         ---------------------

      IJ=MIN(1,KM)
      ICPEC=(NCMAX+1-KM)*(IJ+1)

      IF (KM.EQ.0) THEN
        IS=2
      ELSE
        IS=1
      ENDIF

!*    *** BEGINING OF THE IMPLICIT PART ***
      IF(LRPIMP.AND.(.NOT.LIFILT)) THEN

!*    -- 2.0  TRANSFORM FROM SPECTRAL SPACE TO "IMPLICIT NMI" SPACE.
        CALL SPEIMP(PVORI,PDIVI,PHGTI,ZVORM,ZDIVM,ZHGTM,KVMO,KM,+1)

!*    -- 2.1   NO PROJECTION.
        IF (KMO.EQ.0) THEN
          IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &     '' NO PROJECTION REQUESTED (IMPLICIT CASE)'',
     &     '', VERTICAL MODE NUMBER'',I4)') KVMO
          DO JJ=1,ICPEC
            ZVOR(JJ) = ZVORM(JJ)
            ZDIV(JJ) = ZDIVM(JJ)
            ZHGT(JJ) = ZHGTM(JJ)
          ENDDO
        ELSE

!*    -- 2.2   COMPUTE IMPLICIT INCREMENT OF DIVERGENCE "INC.DIV" :
!*            "(F*F + C*C)(INC.DIV) = - F(TEND.VOR) - C(TEND.HGT) "
!        (KMO = 1, 2 or 3)
          DO JJ=IS,ICPEC
            ZLOW (JJ) = PLOWL (JJ)
            ZDIAG(JJ) = PDIAGL(JJ)
            ZUP  (JJ) = PUPL  (JJ)
          ENDDO

          CALL MULTF(ZVORM,PFP,PFQ,ZDIV,KM)
          DO JJ=IS,ICPEC
            ZDIV(JJ) = - ZDIV(JJ) - PCL(JJ)*ZHGTM(JJ)
          ENDDO

          INFO=0
          CALL SGTSL(ICPEC-IS+1,ZLOW(IS),ZDIAG(IS),ZUP(IS),ZDIV(IS),
     &     INFO)
!        (before SGTSL : ZDIV is the right hand side of tridiag. system)
!        (after  SGTSL : ZDIV is the array of increments of divergence)
          IF (INFO.NE.0) THEN
            WRITE(UNIT=NULERR,FMT='(
     &      ''ERROR IN SGTSL (TRIDIAG. SYSTEM 1) :  INFO ='',I6)') INFO
            CALL ABOR1('PBL SOLVE TRIDIAG. SYSTEM 1 (SGTSL)')
          ENDIF
        ENDIF

!*    -- 2.3   COMPUTE IMPLICIT GRAVITY COMPONENTS OF TENDENCIES FOR :
!*                 VORTICITY     and     GEOPOTENTIAL
!*             " - F(INC.DIV) "  and   " - C(INC.DIV) "
        IF (KMO.EQ.1.OR.KMO.EQ.2) THEN
          CALL MULTF(ZDIV,PFP,PFQ,ZVOR,KM)
          DO JJ=1,ICPEC
            ZVOR(JJ) = - ZVOR(JJ)
            ZHGT(JJ) = - PCL(JJ) * ZDIV(JJ)
          ENDDO
        ENDIF

!*    -- 2.4   PROJECTION ON ROSSBY MODES
        IF (KMO.EQ.1) THEN
          IF (.NOT.LFLTBAL.AND.LLPRINT.AND.NPRINTLEV.GE.1)
     &     WRITE(UNIT=NULOUT,FMT='(
     &     '' PROJECTION ON ROSSBY MODES (IMPLICIT CASE)'',
     &     '', VERTICAL MODE NUMBER'',I4)') KVMO
          DO JJ=1,ICPEC
            ZVOR(JJ) = ZVORM(JJ) - ZVOR(JJ)
            ZDIV(JJ) = 0.
            ZHGT(JJ) = ZHGTM(JJ) - ZHGT(JJ)
          ENDDO

!*    -- 2.5   PROJECTION ON GRAVITY MODES
        ELSEIF (KMO.EQ.2) THEN
          IF (.NOT.LFLTBAL.AND.LLPRINT.AND.NPRINTLEV.GE.1)
     &     WRITE(UNIT=NULOUT,FMT='(
     &     '' PROJECTION ON GRAVITY MODES (IMPLICIT CASE)'',
     &     '', VERTICAL MODE NUMBER'',I4)') KVMO
          IF (KM.EQ.0) ZDIV(1) = 0.
          DO JJ=IS,ICPEC
!        ZVOR(JJ) : computed in loop 232
            ZDIV(JJ) = ZDIVM(JJ)
!        ZHGT(JJ) : computed in loop 232
          ENDDO

!*    -- 2.6   COMPUTATION OF THE WORK ARRAY " ZW = C-1(INC.HGT) " :
!*            " (F*F + C*C)(ZW) = - B(INC.DIV) - TEND.DIV "
        ELSEIF (KMO.GE.3) THEN
          IF (LLPRINT.AND.NPRINTLEV.GE.1) WRITE(UNIT=NULOUT,FMT='(
     &     '' PROJ. ON GRAVITY MODES, DIVISION BY -i*FREQUENCY'',
     &     '' (IMPLICIT CASE), VERTICAL MODE NUMBER'',I4)') KVMO
          DO JJ=IS,ICPEC
            ZLOW (JJ) = PLOWL (JJ)
            ZDIAG(JJ) = PDIAGL(JJ)
            ZUP  (JJ) = PUPL  (JJ)
            ZW(JJ)  = - PBL(JJ)*ZDIV(JJ) - ZDIVM(JJ)
          ENDDO
          CALL SGTSL(ICPEC-IS+1,ZLOW(IS),ZDIAG(IS),ZUP(IS),ZW(IS),INFO)
          IF (KM.EQ.0) ZW(1) = 0.
!        (before SGTSL : ZW is the right hand side of tridiag. system)
!        (after  SGTSL : ZW is the worked array " C-1(INC.HGT) ")
          IF (INFO.NE.0) THEN
            WRITE(UNIT=NULERR,FMT='(
     &      ''ERROR IN SGTSL (TRIDIAG. SYSTEM 2) :  INFO ='',I6)') INFO
            CALL ABOR1('PBL SOLVE TRIDIAG. SYSTEM 2 (SGTSL)')
          ENDIF

!*    -- 2.7   COMPUTATION OF IMPLICIT INCREMENTS :
!*             " INC.VOR = F(ZW) "  and  " INC.HGT = C(ZW) ".
          CALL MULTF(ZW,PFP,PFQ,ZVOR,KM)
          DO JJ=1,ICPEC
!        ZDIV(JJ) : computed in loop 224
            ZHGT(JJ) = PCL(JJ)*ZW(JJ)
          ENDDO
        ENDIF

!*    -- 2.8  TRANSFORM FROM "IMPLICIT NMI" SPACE TO SPECTRAL SPACE.
        CALL SPEIMP(PVORO,PDIVO,PHGTO,ZVOR,ZDIV,ZHGT,KVMO,KM,-1)

!*       2.9   DIVISION BY "i" AND DIVISION BY "2*OMEGA"
!*       (except for KM=0 : divided by "+2*OMEGA" for VOR and HGT)
!*                          divided by "-2*OMEGA" for    DIV     )
!*       (in this section ZVORM, ZDIVM and ZHGTM are used as worked arrays)
        IF (KMO.GE.3) THEN
          IF (KM.EQ.0) THEN
            DO JN=0,NCMAX
              IREVAL=JN+1
              ZVORM(IREVAL) = + PVORO(IREVAL)
              ZDIVM(IREVAL) = - PDIVO(IREVAL)
              ZHGTM(IREVAL) = + PHGTO(IREVAL)
            ENDDO
          ELSE
            DO JN=KM,NCMAX
              IREVAL=JN+1-KM
              IMPVAL=NCMAX+1-KM+IREVAL
              ZVORM(IREVAL) = - PVORO(IMPVAL)
              ZVORM(IMPVAL) = + PVORO(IREVAL)
              ZDIVM(IREVAL) = - PDIVO(IMPVAL)
              ZDIVM(IMPVAL) = + PDIVO(IREVAL)
              ZHGTM(IREVAL) = - PHGTO(IMPVAL)
              ZHGTM(IMPVAL) = + PHGTO(IREVAL)
            ENDDO
          ENDIF
!*       computation of opposite of increments to
!*       update state variables in NNMI3 :
          ZOME2 = 1./(2.*ROMEGA)
          DO JJ=1,ICPEC
            PVORO(JJ) = - ZVORM(JJ) * ZOME2
            PDIVO(JJ) = - ZDIVM(JJ) * ZOME2
            PHGTO(JJ) = - ZHGTM(JJ) * ZOME2
          ENDDO
        ENDIF

!*    *** END OF IMPLICIT PART ***
      ENDIF

!     ------------------------------------------------------------------

!*    3.  MIXING OF IMPLICIT (N > NLEX) AND  EXPLICIT (N = or < NLEX).
!         ------------------------------------------------------------


!* IMPLICIT PART IS CANCELLED IF :
!*   FILTERING OF AVERAGED DIABATIC TENDENCIES (CEP, LIFILT=.TRUE.)
!*   FILTERING OF TOTAL TENDENCIES AT THE LAST ITERATION (EMERAUDE)
!*
      IF (LIFILT.OR.(LTIDEDG.AND.LTIDEME.AND.NOPTEME.GE.2)) THEN
        DO JJ=1,ICPEC
          PVORO(JJ) = 0.
          PDIVO(JJ) = 0.
          PHGTO(JJ) = 0.
        ENDDO
      ENDIF

!     --------------------
      IF(KSPACE.NE.2) THEN
!     --------------------
        IF(LRPIMP) THEN
          IF(NLEX.NE.0) THEN
!*          PVORO, PDIVO and PHGTO not changed for JJ>ILEFRE (i.e. for N>NLEX),
!*          but replaced by EXPLICIT increments for N<=NLEX.
            IF (.NOT.LFLTBAL.AND.LLPRINT.AND.NPRINTLEV.GE.1)
     &            WRITE(UNIT=NULOUT,FMT='(
     &            ''  IMPLICIT AND EXPLICIT PARTS ARE MIXED, CUT-OFF='',
     &            I4,'', VERTICAL MODE NUMBER'',I4)') NLEX,KVMO

            IF (KM.EQ.0) THEN
              DO JJ=1,NLEX+1
                PVORO(JJ) = ZVORO(JJ)
                PDIVO(JJ) = ZDIVO(JJ)
                PHGTO(JJ) = ZHGTO(JJ)
              ENDDO
            ELSE
!OCL NOVREC
              DO JJ=1,NLEX+1-KM
                IJ=JJ+NCMAX+1-KM
                PVORO(JJ) = ZVORO(JJ)
                PVORO(IJ) = ZVORO(IJ)
                PDIVO(JJ) = ZDIVO(JJ)
                PDIVO(IJ) = ZDIVO(IJ)
                PHGTO(JJ) = ZHGTO(JJ)
                PHGTO(IJ) = ZHGTO(IJ)
              ENDDO
            ENDIF

          ENDIF
!*       case NLEX=0 : PVORO, PDIVO and PHGTO not changed (pure IMPLICIT scheme)
        ELSE
!*       PVORO, PDIVO and PHGTO replaced by pure EXPLICIT increments.
          DO JJ=1,ICPEC
            PVORO(JJ) = ZVORO(JJ)
            PDIVO(JJ) = ZDIVO(JJ)
            PHGTO(JJ) = ZHGTO(JJ)
          ENDDO
        ENDIF

!     -----
      ENDIF
!     -----

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE MOPRJ
