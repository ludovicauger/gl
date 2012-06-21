      SUBROUTINE DEPART(KDIM1,KDIM2,KDIM3
     &                 ,KCHECK,KOBS,KSET,LDVARIAT,KCONT,KCOUNT,KPOS
     &                 ,KVAR,PDEP,PSTDEV,PAQC,PLQC,PRESH,PRESL
     &                 ,PFPPH,PFPPL,PPRESH5,KSIMTY)

!**** DEPART - FORM OBS. DEPARTURES

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        CALCULATES THE DEPARTURE FOR A GIVEN OBSERVATION PARAMETER.

!**   INTERFACE
!     ---------

!        CALL DEPART (KCHECK,KOBS,KSET,LDVARIAT,LCANARI,KCONT,KCOUNT,KPOS,
!                     KVAR,PDEP,PSTDEV,PAQC,PLQC,PRESH,PRESL,
!                     PFPP,PPRESH5,KSIMTY)

!        WHERE KDIM1  : FIRST DIMENSION
!              KDIM2  : SECOND DIMENSION
!              KDIM3  : THIRD DIMENSION
!              KCHECK : A CHECK WORD
!              KOBS   : A GIVEN OBSERVATION
!              KSET   : OBS. SET
!              LDVARIAT: SWITCH FOR VARIATIONAL ANALYSIS
!              KCONT  : TOTAL NO. OF OBS. PARAMETER
!              KCOUNT : NO. OF A PARTICULAR OBS. PARAMETER
!              KPOS   : POSITION OF OBS. PARAMETERS IN THE OBS ARRAY
!              KVAR   : VARIABLE NUMBER
!              PDEP   : OBS. DEPARTURES
!              PSTDEV : OBS. ST. DEVIATIONS
!              PAQC   : PROBABILITY OF GROSS ERRORS - VARQC
!              PLQC   : RANGE OF POSSIBLE VALUES - VARQC
!              PRESH  : OBSERVED PRESSURES (HIGH LEVEL)
!              PRESL  : OBSERVED PRESSURES (LOW  LEVEL)
!              PFPPH  : POST-PROCESSED VALUES (HIGH LEVEL)
!              PFPPL  : POST-PROCESSED VALUES (LOW  LEVEL)
!              PPRESH5: HALF LEVEL PRESSURE VALUES AT OBS POINTS OF KSET
!              KSIMTY : OBSERVATION SIMULATION TYPE:
!                       0 ==> ALL, BUT
!                       1 ==> SIMULATED DOPPLER WIND LIDAR

!**   METHOD
!     ------

!        FIND OUT (OBS. - POST-PROCESSED VALUE), NORMALISE IT BY OBS.
!     ERROR, CHECK FLAG AND EXTRACT OBS. ERROR.

!**   MODIFICATIONS
!     -------------

!        D. VASILJEVIC 16/09/91 : INTRODUCTION OF AN OPTION FOR PASSIVE
!                                 DATA
!        Ad Stoffelen  10/08/93 : Creation of DEPARTSM from DEPART, anticipate
!                                 on model's surface for simulated data
!        Bernd Dieter Becker 11/01/94 : merge DEPARTSM into DEPART
!        J.N. Thepaut  11/07/94 : introduction of the TL version of the incremen
!        H. JARVINEN   15/09/95 : NEW CMA- FILE FORMAT
!        E. Andersson  07/12/95 : Introducing Variational QC
!        L. Isaksen    20/02/96 : NFLEV --> NFLEVG
!        M. Fisher     09/05/96 : Reorganized and incorporated DEPARTST
!        E.Andersson   31/05/96 : Call DEPART from TOVCLR
!        E.Andersson   08/01/97 : Prepare for RTOVS
!        Ph. Caille    28/03/96 : correction in CANARI residu

!-----------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LOBSC1   ,LOBSREF  ,
     &            LSIMUL   ,LSCREEN
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL  ,NUPTRA
      USE YOMCMA   , ONLY : NDEPLIST ,NRESUPD
      USE YOMANCS  , ONLY : RMDI     ,RDEGREES
      USE YOMOBS   , ONLY : NDEPNO
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMOBSET , ONLY : MTYPOB   ,MABNOB
      USE YOMCMHDR , ONLY : NCMBFL   ,NCMBRIL  ,NCMLAT
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMPRL   ,NCMVAR   ,
     &            NCMOMN   ,NCMOMF   ,NCMFOE   ,NCMFGC1  ,NCMFGC2  ,
     &            NCMRBLN  ,NCMIFC1  ,NCMIFC2  ,NCMIOMN  ,NCMIOMSN ,
     &            NCMTORB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCOCTP , ONLY : NTEMP    ,NGTHR1   ,NGTHR2
      USE YOMCOSJO , ONLY : NVAR     ,RAQC     ,RLQC
      USE QALBAR   , ONLY : NRESECR
      USE YOMVRTL  , ONLY : LOBSTL
      USE YOMVNMB  , ONLY : NVNUMB

      IMPLICIT LOGICAL(L)

      REAL,    DIMENSION(KDIM1,KDIM2)    :: PRESH,PRESL,PFPPH,PFPPL
      REAL,    DIMENSION(KDIM3)          :: PDEP,PSTDEV,PAQC,PLQC
      REAL,    DIMENSION(KDIM1,0:NFLEVG) :: PPRESH5
      INTEGER, DIMENSION(KDIM1,KDIM2)    :: KPOS
      INTEGER, DIMENSION(KDIM1)          :: KCOUNT,KSIMTY
      REAL,    DIMENSION(27)             :: ZAQCRAD

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

      IOBSTYPE = MOD(MTYPOB(KSET),100)
      ICDTYPE  = MOD(MTYPOB(KSET)/100,1000)
      ICURPO   = MOBPNT(MABNOB(KOBS,KSET))
      ICMBFL   = INTREA(ROBSAR(ICURPO+NCMBFL))
      ICMBRIL  = INTREA(ROBSAR(ICURPO+NCMBRIL))

      ICOUNTP=0
      DO JNOB=1,KCOUNT(KOBS)
        IPOS=KPOS(KOBS,JNOB)
        IPOSRD=IPOS+ICMBFL+ICMBRIL
        IF (LSIMUL .AND. ROBSAR(IPOS+NCMVAR).EQ.RMDI) CYCLE


!*          1.1 For thickness and PWC, set ZFPP to pressure difference,
!               otherwise set to mean pressure.

        IVNM = INTREA(ROBSAR(IPOS+NCMVNM))

        IF (IVNM.EQ.NVNUMB(4)) THEN               ! thickness
          ZFPP=PFPPH(KOBS,JNOB)-PFPPL(KOBS,JNOB)
        ELSEIF (IVNM.EQ.NVNUMB(6)) THEN          ! PWC
          ZFPP=PFPPL(KOBS,JNOB)-PFPPH(KOBS,JNOB)
        ELSEIF (IVNM.EQ.NVNUMB(58)) THEN         ! layer mean RH
          ZFPP=0.5*(PFPPH(KOBS,JNOB)+PFPPL(KOBS,JNOB))
        ELSE
          ZFPP=PFPPH(KOBS,JNOB)
        ENDIF

!*          1.2   Set ZDEP = Departure

!*          1.2.1 Set ZDEP to (y-Hs(xs)) if using nonlinear obs
!                 operators or to (y-Hs(xs-xbs)) if tangent linear.

        ZDEP = ROBSAR(IPOS+NCMVAR) - ZFPP

!*          1.2.2 Remove bias for radiance data

        IF(IVNM.EQ.NVNUMB(50) .AND. .NOT.LOBSTL) THEN
          IF(ROBSAR(IPOS+NCMFBL+NCMRBLN+NCMTORB).EQ.RMDI) THEN
            WRITE(NULOUT,'('' ERROR IN DEPART: NCMTORB MISSING '')')
            CALL ABOR1('DEPART: NCMTORB MISSING ')
          ELSE
            ZDEP=ZDEP-ROBSAR(IPOS+NCMFBL+NCMRBLN+NCMTORB)
          ENDIF
        ENDIF

!*          1.2.3 For the incremental case, set ZDEP to
!                 (y-H(xb)-Hs(xs)+Hs(xsb))

        IF (LDVARIAT .AND. NCONF.EQ.131.AND..NOT.LOBSREF) THEN
          IF (LOBSTL) THEN
            ZDEP = ZDEP - ROBSAR(IPOS+NCMVAR)
     &                  + ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))
          ELSE
            ZDEP = ZDEP - ROBSAR(IPOSRD+NCMIFC2(NUPTRA+1))
     &                  + ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))
          ENDIF
        ENDIF

!*          1.3   For simulated obs, set departures to missing below
!                 the surface (KSIMTY=0) or below the surface plus
!                 half delta-p (KSIMTY=1).

        IF (LSIMUL)THEN
          ZLNP  = LOG( PRESH(KOBS,JNOB) )
          ZLNPS = LOG( PPRESH5(KOBS,NFLEVG) )
          INOB = MIN( JNOB+1, KCOUNT(KOBS) )
          IF (KSIMTY(KOBS).EQ.0 )THEN
            IF (ZLNP.GT.ZLNPS ) ZDEP = RMDI
          ELSEIF (KSIMTY(KOBS).EQ.1 )THEN
            ZLNPN = LOG( PRESH(KOBS,INOB) )
            ZDLNP = MAX( ZLNP - ZLNPN, 0. )
            IF (ZLNP + ZDLNP/2..GT.ZLNPS ) ZDEP = RMDI
          ENDIF
        ENDIF

!*          1.4   Screening

        IF (LSCREEN) THEN

!*          1.4.1 The 1D-Var observations are themselves departures
!*                from the background, at this point.
!*                The obs-value is obtained by adding the background.

          IF (IVNM.EQ.NVNUMB(4) .OR. IVNM.EQ.NVNUMB(6) .OR.
     &        IVNM.EQ.NVNUMB(58)) THEN
            ZLAT = ROBSAR(ICURPO+NCMLAT)*RDEGREES
            ZLLIM = 70.0
            ZPLIM = 10000.1
            IF(ZLAT.GE.ZLLIM .AND. IVNM.EQ.NVNUMB(4) .AND.
     &         (ICDTYPE.EQ.NGTHR1 .OR. ICDTYPE.EQ.NGTHR2) .AND.
     &         ROBSAR(IPOS+NCMPRL).GT.ZPLIM) THEN
              ZDEP=ZDEP+ZFPP
              ROBSAR(IPOS+NCMVAR)=ZDEP+ZFPP
            ENDIF
          ENDIF

!*          1.4.2 Save obs-minus-background in CMA
!*                For TOVS radiances this has been done immediatelyi
!*                after 1D-Var.

          IF(IVNM.NE.NVNUMB(50)) THEN
            ROBSAR(IPOS+NCMOMF) = ZDEP
          ENDIF
        ENDIF

!*          1.4.3 Copy VARQC-parameters to CMA.
!   Relax QC for low level R/S height data
!   The real problem is that there are large T fc-errors near the ground
!   especially over snow, causing rejections of good data.

        IF (LSCREEN .OR. (LOBSC1.AND.NUPTRA.EQ.0)) THEN
          ZAQC=RAQC(KVAR,IOBSTYPE)
          IF(IOBSTYPE.EQ.NTEMP .AND. KVAR.EQ.NVAR(8)) THEN
            IF(PRESH(KOBS,JNOB).GE.95000.) THEN
              ZAQC=ZAQC*5.
            ELSEIF(PRESH(KOBS,JNOB).GE.87500.) THEN
              ZAQC=ZAQC*2.
            ENDIF
          ELSEIF(IVNM.EQ.NVNUMB(50)) THEN
            ZQCOFF=0.0001
            ZAQCRAD=(/
     &      ZQCOFF,ZQCOFF,ZQCOFF,0.01,0.20,0.20,0.50,RMDI,RMDI,0.50
     &     ,0.50,0.15,0.50,0.30,0.15,RMDI,RMDI,RMDI,RMDI,RMDI
     &     ,RMDI,0.05,0.05,ZQCOFF
     &     ,ZQCOFF,ZQCOFF,ZQCOFF/)
            ICHAN=NINT(PRESH(KOBS,JNOB))
            ZAQC=ZAQCRAD(ICHAN)
          ENDIF
          ROBSAR(IPOS+NCMFGC1)=ZAQC
          ROBSAR(IPOS+NCMFGC2)=RLQC(KVAR,IOBSTYPE)
        ENDIF

!*          2.    Store the departure in ROBSAR

!*          2.1   CANARI

        IF (LCANARI) THEN
          ROBSAR(IPOS+NRESECR) = ZDEP

!*          2.2   VARIATIONAL

        ELSEIF (LDVARIAT) THEN

!*          2.2.1 CURRENT DEPARTURE
          ROBSAR(IPOS+NCMOMN)=ZDEP

!*          2.2.2 HIGH RESOLUTION DEPARTURE
          IF (LOBSC1) THEN
            IF (NUPTRA.NE.NRESUPD) THEN
              ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=ZDEP
            ENDIF

!*          2.2.3 LOW RESOLUTION DEPARTURE
          ELSEIF (LOBSREF) THEN
            ROBSAR(IPOSRD+NCMIFC2(NUPTRA+1))=ZDEP

!*          2.2.4 SAVE DEP FOR CERTAIN SIMULATIONS, AS REQUESTED
          ELSE
            IF (NDIAG.NE.0 .AND. NCONF.EQ.131) THEN
              ROBSAR(IPOSRD+NCMIOMN(NUPTRA+1))=ZDEP
              IF (NSIM4D.NE.NSIM4DL .AND. NDEPLIST(NSIM4D).EQ.1) THEN
                ROBSAR(IPOSRD+NCMIOMSN(NDEPNO,NUPTRA+1))=ZDEP
              ENDIF
            ENDIF
          ENDIF

!*          2.2.5 NORMALISED DEPARTURE AND OBS ERROR
!                 (KCHECK=-2 FOR PASSIVE DATA)

          IF (.NOT.LSIMUL .AND. KCHECK.NE.-2) THEN
            ICOUNTP=ICOUNTP+1
            KCONT  =KCONT+1
            PDEP(KCONT)=ZDEP/ROBSAR(IPOS+NCMFOE)
            PSTDEV(KCONT)=ROBSAR(IPOS+NCMFOE)
            PRESH(KOBS,ICOUNTP)=PRESH(KOBS,JNOB)
            IF (IVNM.EQ.NVNUMB(4) .OR. IVNM.EQ.NVNUMB(6) .OR.
     &          IVNM.EQ.NVNUMB(58))
     &        PRESL(KOBS,ICOUNTP)=PRESL(KOBS,JNOB)

!*          2.2.6   VAR-QC PARAMETERS

            PAQC(KCONT)=ROBSAR(IPOS+NCMFGC1)
            PLQC(KCONT)=ROBSAR(IPOS+NCMFGC2)
          ENDIF
        ENDIF

!*          3.    CLOSE THE LOOP

      ENDDO

!*       4.       UPDATE OBSERVATION COUNTER
!                 --------------------------

      KCOUNT(KOBS)=ICOUNTP

      RETURN
      END SUBROUTINE DEPART
