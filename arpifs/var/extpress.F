      SUBROUTINE EXTPRESS(KDIM1,KDIM2,KOBS,KSET,KVNM,KCOUNT
     &                   ,KPOS,PRESO,POROG,PSLM5)

!**** EXTRACT - TO EXTRACT OBSERVED PRESSURES LEVELS

!     D. VASILJEVIC          ECMWF           91-01-03

!     PURPOSE
!     -------

!        EXTPRESS EXTRACTS PRESSURES FOR A GIVEN OBSERVATION FOR A RE-
!     QUIRED OBSERVED QUANTITY.

!**   INTERFACE
!     ---------

!        CALL EXTPRESS(KOBS,KSET,KVNM,KCOUNT,KPOS,PRESO)
!     WHERE KDIM1  : FIRST DIMENSION
!           KDIM2  : SECOND DIMENSION
!           KOBS   : A GIVEN OBSERVATION IN THE OBS. SET
!           KSET   : OBS. SET NUMBER
!           KVNM   : VARIABLE NUMBER
!           KCOUNT : COUNTER FOR THE PARTICULAR OBS. PARAMETER
!           KPOS   : POSITION OF THE OBS. PARAMETER
!           PRESO  : OBSERVED PRESSURES
!           POROG  : MODEL OROGRAPHY
!           PSLM5  : MODEL LAND/SEA MASK

!**   METHOD
!     ------

!        A SEARCH TO A REPORT FOR A REQIRED OBS. PARAMETER.

!**   MODIFICATIONS
!     -------------

!     by Carla Cardinali ECMWF, 16 july 1992:  rejection of SYNOP observations
!                                              for which the distance between
!                                              the model orography heigth and
!                                              the observation station heigth
!                                              is greater than :
!                                              ZUVLIM for wind
!                                              ZTLIM  for temperature
!                                              ZRHLIM for relative humidity.
!                            26 august 1992    observation rejections
!                                              using Land Sea Mask

!     Heikki Jarvinen 95/09/15 - New CMA-file format
!     Heikki Jarvinen 96/01/10 - Protect against zero pressure
!     E.Andersson 960201 : Incorporating Scat in SURFACEO
!     E.Andersson 960201 : Dimensions passed as arguments
!     F.Veerse    971204 : Modify rejection tests wrt orography and
!                          land-sea mask

!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,LCANARI  ,LSIMUL   ,
     &            NSTOP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCST   , ONLY : RG
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMOTP   ,NCMOCH   ,NCMALT   ,NCDTBP   ,
     &            NCDTOC
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMESQN  ,NCMPPP   ,NCMIFC1  ,
     &            NCMOMN
      USE YOMOBSET , ONLY : MABNOB
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNMEV  , ONLY : NR1EVENT ,ND1EVENT
      USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NTEMP    ,
     &            NLDTCD   ,NTDROP   ,NROCOB   ,NPILOT   ,NLDPCD   ,
     &            NSCATT
      USE YOMANCS  , ONLY : RMDI
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMOBS   , ONLY : LOBCLN   ,LSLREJ   ,LSLRW10  ,LSLRT2   ,
     &            LSLRRH2  ,LHDREJ   ,LHDRW10  ,LHDRT2   ,LHDRRH2
      USE YOMVAR   , ONLY : NUPTRA
 
      USE YOMCMBDY , ONLY : NCMFLG
 
!-----------------------------------------------------------------------
 
      IMPLICIT LOGICAL(L)

      REAL PRESO(KDIM1,KDIM2)
      INTEGER KPOS(KDIM1,KDIM2),KCOUNT(KDIM1)
      integer ilist,lista(500)

#include "fcobs.h"
#include "qabitu.h"
!
!     ------------------------------------------------------------------

!           1.    EXTRACT PRESSURES
!                 -----------------

!           1.0   OBSERVATION REJECTIONS DEPENDING OF THE
!                 HORIZONTAL INTERPOLATION

      ZUVLIM = 200.
      ZTLIM  = 200.
      ZRHLIM = 200.
      IF (LECMWF) THEN
        ZSLLIM=0.0
      ELSE
        ZSLLIM=0.2
      ENDIF

!*          1.1   GET SOME INFORMATIONS

      ICURPO = MOBPNT(MABNOB(KOBS,KSET))
      ICMBFL = ROBSAR(ICURPO+NCMBFL)
      ICMBRIL= ROBSAR(ICURPO+NCMBRIL)
      IRLN   = ROBSAR(ICURPO+NCMRLN)
      ICMHLN = ROBSAR(ICURPO+NCMHLN)
      IBODLN = ROBSAR(ICURPO+NCMBLN)

      ZSTHE  = ROBSAR(ICURPO+NCMALT)
      ZOROG  = POROG / RG
      IF( LSIMUL.OR..NOT.LECMWF )    THEN
        IF(ZSTHE.EQ.RMDI) THEN
!         ROBSAR(ICURPO+NCMALT) = ZOROG
          ZSTHE=ZOROG
        ENDIF
      ENDIF

      ZDIF   = ABS(ZSTHE-ZOROG)

      IOBTYP = ROBSAR(ICURPO+NCMOTP)
      ICMOCH = ROBSAR(ICURPO+NCMOCH)
      ICDTYP = IBITS(ICMOCH, NCDTBP, NCDTOC)

!*          1.2   LOOP OVER THE REPORT

!cmeon
      ilist=0
      BODY_LOOP_A: DO J=ICURPO+ICMHLN,ICURPO+IRLN-1,IBODLN

        IF(LOBCLN)THEN
          IFLG   = ROBSAR(J+NCMFLG)
          ICQFCO = KBITLU(IFLG,1,1)
          IF( ICQFCO.NE.1 ) CYCLE BODY_LOOP_A
        ENDIF

        IVNM = ROBSAR(J+NCMVNM)
        IF(IVNM.NE.KVNM) CYCLE BODY_LOOP_A
        ilist = ilist + 1
        lista( ilist ) = j
      ENDDO BODY_LOOP_A
!cmeon
      if( ilist.ne.0 ) then
!c    BODY_LOOP: DO J=ICURPO+ICMHLN,ICURPO+IRLN-1,IBODLN
      body_loop: do ime=1,ilist
        j = lista(ime)
 
        IF(LOBCLN)THEN
          IFLG   = ROBSAR(J+NCMFLG)
          ICQFCO = KBITLU(IFLG,1,1)
          IF( ICQFCO.NE.1 ) CYCLE BODY_LOOP
        ENDIF
 
        IVNM = ROBSAR(J+NCMVNM)
        IF(IVNM.NE.KVNM) CYCLE BODY_LOOP
        ISQN = ROBSAR(J+NCMESQN)


!*          1.2.0 CHECK OROGRAPHY MISMATCH BETWEEN TRAJ AND VAR (CONF 131)
!                 1. WIND LIMIT ZUVLIM
!                 2. TEMPERATURE LIMIT ZTLIM
!                 3. HUMIDITY LIMIT ZRHLIM

        IF(NCONF.EQ.131) THEN
          IPOSRD=J+ICMBFL+ICMBRIL
          IF(ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1)).EQ.RMDI)
     &      CYCLE BODY_LOOP
          IF (LECMWF) GO TO 126
        ENDIF
!do not use RMDI because OMN is usually not set in conf 001
!for SYNOP
        IREJECT=9999999999
        ZREJECT=IREJECT
        IF(NCONF.EQ.1.AND.NUPTRA.GT.0.AND..NOT.LECMWF) THEN
          IPOSRD=J+ICMBFL+ICMBRIL
          IF(NINT(ROBSAR(IPOSRD+NCMOMN)).EQ.IREJECT) CYCLE BODY_LOOP
        ENDIF

!*          1.2.1 CHECK IF U10M COMPONENT IF V10M COMPONENT FOLLOWS,
!                 AND IF IT DOES SEE IF PRESSURE LEVEL IS SAME

        IF(.NOT.LCANARI .AND. LECMWF) THEN
          IF(IVNM.EQ.NVNUMB(56)) THEN
            IF(INT(ROBSAR(J+IBODLN+NCMVNM)).NE.NVNUMB(57))  THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRESS; V DOES NOT'',
     &         '' FOLLOW U'')')
              CYCLE BODY_LOOP
            ENDIF
            IF(ROBSAR(J+NCMPPP).NE.ROBSAR(J+IBODLN+NCMPPP)) THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRESS; V LEVEL DI'',
     &         ''FFERENT FROM U'')')
              CYCLE BODY_LOOP
            ENDIF

!*          1.2.2 CHECK IF V COMPONENT IF U COMPONENT IS BEFORE, AND
!                 IF IT IS SEE IF PRESSURE LEVEL IS THE SAME

          ELSEIF(IVNM.EQ.NVNUMB(57))    THEN
            IF(INT(ROBSAR(J-IBODLN+NCMVNM)).NE.NVNUMB(56))  THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRESS; U DOES NOT'',
     &                       '' COME BEFORE V'')')
              CYCLE BODY_LOOP
            ENDIF
            IF(ROBSAR(J+NCMPPP).NE.ROBSAR(J-IBODLN+NCMPPP)) THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRESS; U LEVEL DI'',
     &         ''FFERENT FROM V'')')
              CYCLE BODY_LOOP
            ENDIF
          ENDIF
        ENDIF

!*          1.2.3 CHECK SEA/LAND REJECTION

        IF(LSLREJ) THEN
          IF(LSLRW10) THEN
            IF(IVNM.EQ.NVNUMB(56) .OR. IVNM.EQ.NVNUMB(57)) THEN
              IF(PSLM5.GT.ZSLLIM)  THEN
                IF (.NOT.LECMWF) THEN
                 IPOSRD=J+ICMBFL+ICMBRIL
                 ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                 ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                ENDIF
                CYCLE BODY_LOOP
              ENDIF
              IF(IOBTYP.EQ.NSYNOP) THEN
                IF(ICDTYP.EQ.NSRSCD.OR.
     &             ICDTYP.EQ.NATSCD    ) THEN
                  IF (.NOT.LECMWF) THEN
                    IPOSRD=J+ICMBFL+ICMBRIL
                    ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                    ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP
                ENDIF
              ELSEIF(IOBTYP.EQ.NTEMP ) THEN
                IF(ICDTYP.EQ.NLDTCD.OR.
     &             ICDTYP.EQ.NTDROP.OR.
     &             ICDTYP.EQ.NROCOB    ) THEN
                  IF (.NOT.LECMWF) THEN
                    IPOSRD=J+ICMBFL+ICMBRIL
                    ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                    ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP
                ENDIF
              ELSEIF(IOBTYP.EQ.NPILOT) THEN
                IF(ICDTYP.EQ.NLDPCD    ) THEN
                  IF (.NOT.LECMWF) THEN
                    IPOSRD=J+ICMBFL+ICMBRIL
                    ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                    ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP
                ENDIF
              ENDIF
            ENDIF
          ENDIF

          IF(LSLRT2) THEN
            IF(IVNM.EQ.NVNUMB(10)) THEN
              IF(PSLM5.GT.ZSLLIM) THEN
                IF (.NOT.LECMWF) THEN
                  IPOSRD=J+ICMBFL+ICMBRIL
                  ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                  ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                ENDIF
                CYCLE BODY_LOOP
              ENDIF
              IF(IOBTYP.EQ.NSYNOP)  THEN
                IF(ICDTYP.EQ.NSRSCD.OR.
     &             ICDTYP.EQ.NATSCD    ) THEN
                  IF (.NOT.LECMWF) THEN
                    IPOSRD=J+ICMBFL+ICMBRIL
                    ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                    ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP
                ENDIF
              ELSEIF(IOBTYP.EQ.NTEMP )  THEN
                IF(ICDTYP.EQ.NLDTCD.OR.
     &             ICDTYP.EQ.NTDROP.OR.
     &             ICDTYP.EQ.NROCOB    ) THEN
                  IF (.NOT.LECMWF) THEN
                    IPOSRD=J+ICMBFL+ICMBRIL
                    ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                    ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP
                ENDIF
              ENDIF
            ENDIF
          ENDIF

          IF(LSLRRH2) THEN
            IF(IVNM.EQ.NVNUMB( 7))   THEN
              IF(PSLM5.GT.ZSLLIM) THEN
                IF (.NOT.LECMWF) THEN
                  IPOSRD=J+ICMBFL+ICMBRIL
                  ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                  ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                ENDIF
                CYCLE BODY_LOOP
              ENDIF
              IF(IOBTYP.EQ.NSYNOP)  THEN
                IF(ICDTYP.EQ.NSRSCD.OR.
     &             ICDTYP.EQ.NATSCD    ) THEN
                  IF (.NOT.LECMWF) THEN
                    IPOSRD=J+ICMBFL+ICMBRIL
                    ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                    ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP
                ENDIF
              ELSEIF(IOBTYP.EQ.NTEMP )  THEN
                IF(ICDTYP.EQ.NLDTCD.OR.
     &             ICDTYP.EQ.NTDROP.OR.
     &             ICDTYP.EQ.NROCOB    ) THEN
                  IF (.NOT.LECMWF) THEN
                    IPOSRD=J+ICMBFL+ICMBRIL
                    ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                    ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF


!*          1.2.4 CHECK OROGRAPHY MISMATCH
!                 1. WIND LIMIT ZUVLIM
!                 2. TEMPERATURE LIMIT ZTLIM
!                 3. HUMIDITY LIMIT ZRHLIM

        IF(LHDREJ.AND.(LECMWF.OR.NCONF.NE.131.OR.NSTOP.EQ.0)) THEN
          IF(LHDRW10)      THEN
            IF((IVNM.EQ.NVNUMB(56).OR.IVNM.EQ.NVNUMB(57)) 
     &         .AND.(ZDIF.GT.ZUVLIM)) THEN
              IF (.NOT.LECMWF) THEN
                IPOSRD=J+ICMBFL+ICMBRIL
                ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                ROBSAR(IPOSRD+NCMOMN)=ZREJECT
              ENDIF
              CYCLE BODY_LOOP
            ENDIF
          ENDIF

          IF(LHDRT2 )      THEN
            IF(IVNM.EQ.NVNUMB(10).AND.ZDIF.GT.ZTLIM)   THEN
              IF (.NOT.LECMWF) THEN
                IPOSRD=J+ICMBFL+ICMBRIL
                ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                ROBSAR(IPOSRD+NCMOMN)=ZREJECT
              ENDIF
              CYCLE BODY_LOOP
            ENDIF
          ENDIF

          IF(LHDRRH2)      THEN
            IF(IVNM.EQ.NVNUMB( 7).AND.ZDIF.GT.ZRHLIM)   THEN
              IF (.NOT.LECMWF) THEN
                IPOSRD=J+ICMBFL+ICMBRIL
                ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                ROBSAR(IPOSRD+NCMOMN)=ZREJECT
              ENDIF
              CYCLE BODY_LOOP
            ENDIF
          ENDIF
        ENDIF

!*          1.2.6 SET COUNTERS/POINTERS

 126    CONTINUE
        KCOUNT(KOBS)=KCOUNT(KOBS)+1
        IF(KCOUNT(KOBS).GT.KDIM2) THEN
          WRITE(NULERR,'('' *** ERROR IN EXTPRESS'')')
          WRITE(NULERR,'('' KSET  ='',I10,'' KOBS  ='',I10)')
     &                               KSET,KOBS
          WRITE(NULERR,'('' KCOUNT='',I10,'' KDIM2='',I10)')
     &                      KCOUNT(KOBS),KDIM2
          CALL ABOR1('EXTPRESS: DIMENSION ERROR')
        ENDIF
        KPOS (KOBS,KCOUNT(KOBS)) = J
        ZPRES = ROBSAR(J+NCMPPP)

!*          1.2.7 IF ZERO PRESSURE, REJECT DATUM AND APPLY A DUMMY PRESSURE
!*                FOR SCAT SET ZPRES=10 TO INDICATE 10M IN SUBSEQUENT PRINTS

        IF(ZPRES.LE.0) THEN
          IF(IOBTYP.EQ.NSCATT) THEN
            ZPRES = 10.0
          ELSE
            ZPRES = 50000.
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,  '  REJECT')
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT( 1))
            WRITE(NULOUT,'('' WARNING: ZERO PRESSURE IN EXTPRESS '')')
          ENDIF
        ENDIF
        PRESO(KOBS,KCOUNT(KOBS)) = ZPRES

      ENDDO BODY_LOOP
!cmeon
      endif

!*          1.3   CHECK THAT WE HAVE TWO AMBIGUOUS SCAT WINDS

      IF(IOBTYP.EQ.NSCATT) THEN
        IF(KCOUNT(KOBS).NE.2 .AND. KCOUNT(KOBS).NE.0) THEN
          IF (NPRINTLEV.GE.1)
     &     WRITE(NULOUT,'('' WARNING: NOT 2 AMBIGUOUS SCAT WINDS! '')')
          CALL CHRSTA(ROBSAR(ICURPO+1),IRLN,  '  REJECT')
          CALL CHREVE(ROBSAR(ICURPO+1),IRLN,NR1EVENT( 3))
          KCOUNT(KOBS)=0
        ENDIF
      ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE EXTPRESS
