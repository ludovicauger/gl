      SUBROUTINE EXTPRES(KDIM1,KDIM2,KOBS,KSET,KVNM,KCOUNT,KPOS,PRESO)


!  *EXTPRES* - to extract observed pressure levels

!  Purpose : EXTPRES extracts pressures for a given observation for a
!  -------   required observed quantity

!  Interface : CALL EXTPRES(KDIM1,KDIM2,KOBS,KSET,KVNM,KCOUNT,KPOS,PRESO)
!  ---------
!   where KDIM1  : first dimension
!         KDIM2  : second dimension
!         KOBS   : a given observation in the obs. set
!         KSET   : obs. set number
!         KVNM   : variable number
!         KCOUNT : counter for the particular obs. parameter
!         KPOS   : position of the obs. parameter
!         PRESO  : observed pressures

!  Author :  D. Vasiljevic  *ECMWF*
!  ------
!  Method : a search to a report for a required obs. parameter
!  ------
!  Modifications :
!  ------------- 
!     Original        91/01/03
!     V. Casse        27/10/93 - cleaning (the beginning)
!     Ph. Caille      96/04/03 - new CMAFOC  file format
!     Patrick Moll    96/08/28 - new cleaning of obs 
!     Heikki Jarvinen 95/09/15 - New CMA- file structure
!     Heikki Jarvinen 96/01/10 - Protect against zero pressure
!     Erik Andersson  96/11/25 - Dimensions passed as arguments
!     Mike O'Neill    98/03/17 - Vectorised for VPP performance
!    -------------------------------------------------------------------

      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOCH
     &                     ,NCMBFL   ,NCMBRIL
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMESQN  ,NCMPPP   ,NCMFLG
     &                     ,NCMIFC1  ,NCMOMN
      USE YOMCOCTP , ONLY : NTEMP    ,NTDROP
      USE YOMOBSET , ONLY : MTYPOB   ,MABNOB
      USE YOMOBCLN , ONLY : RPREG
      USE YOMOBS   , ONLY : LOBCLN
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNMEV  , ONLY : ND1EVENT
      USE YOMCT0   , ONLY : NCONF    ,LSCREEN
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMVAR   , ONLY : NUPTRA
      USE YOMANCS  , ONLY : RMDI
      USE YOMCT0B  , ONLY : LECMWF

      IMPLICIT LOGICAL(L)

      REAL    PRESO(KDIM1,KDIM2)
      INTEGER KPOS(KDIM1,KDIM2), KCOUNT(KDIM1), IPROK(19)
      INTEGER IME

#include "fcobs.h"
#include "qabitu.h"
!    -------------------------------------------------------------------
!*    1.    EXTRACT PRESSURES
!           -----------------

!*    1.1   GET SOME INFORMATIONS

      IABNOB = MABNOB(KOBS,KSET)
      ICURPO = MOBPNT(IABNOB)
      ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
      ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
      ICMBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
      ICMBFL = INTREA(ROBSAR(ICURPO+NCMBFL))
      ICMBRIL= INTREA(ROBSAR(ICURPO+NCMBRIL))

!*    1.2   LOOP OVER THE REPORT, SCREENING

      IF(LSCREEN) THEN
        BODY_LOOP_S: DO J=ICURPO+ICMHLN,ICURPO+ICMRLN-1,ICMBLN

          IVNM = INTREA(ROBSAR(J+NCMVNM))
          IF(IVNM.NE.KVNM) CYCLE BODY_LOOP_S
          ISQN = INTREA(ROBSAR(J+NCMESQN))

!*     1.2.1 CHECK IF U COMPONENT IF V COMPONENT FOLLOWS, AND
!            IF IT DOES SEE IF PRESSURE LEVEL IS SAME

          IF(IVNM.EQ.NVNUMB( 1)) THEN
            IF(INTREA(ROBSAR(J+ICMBLN+NCMVNM)).NE.NVNUMB( 2)) THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRES; V DOES NOT'',
     &                       '' FOLLOW U'')')
              CYCLE BODY_LOOP_S
            ENDIF
            IF(ROBSAR(J+NCMPPP).NE.ROBSAR(J+ICMBLN+NCMPPP)) THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRES; V LEVEL DI'',
     &                       ''FFERENT FROM U'')')
              CYCLE BODY_LOOP_S
            ENDIF

!*          1.2.2 CHECK IF V COMPONENT IF U COMPONENT IS BEFORE, AND
!                 IF IT IS SEE IF PRESSURE LEVEL IS THE SAME

          ELSEIF(IVNM.EQ.NVNUMB( 2)) THEN
            IF(INTREA(ROBSAR(J-ICMBLN+NCMVNM)).NE.NVNUMB( 1)) THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRES; U DOES NOT'',
     &                       '' COME BEFORE V'')')
              CYCLE BODY_LOOP_S
            ENDIF
            IF(ROBSAR(J+NCMPPP).NE.ROBSAR(J-ICMBLN+NCMPPP)) THEN
              WRITE(NULOUT,'('' *** ERROR IN EXTPRES; U LEVEL DI'',
     &                       ''FFERENT FROM V'')')
              CYCLE BODY_LOOP_S
            ENDIF
          ENDIF

!*    1.2.3 SET COUNTERS/POINTERS

          KCOUNT(KOBS) = KCOUNT(KOBS)+1
          KPOS(KOBS,KCOUNT(KOBS)) = J
          ZPRES = ROBSAR(J+NCMPPP)

!*    1.2.4 IF ZERO PRESSURE, REJECT DATUM AND APPLY A DUMMY PRESSURE

          IF(ZPRES.LE.0) THEN
            CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
            CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(1))
            ZPRES = 50000.
            WRITE(NULOUT,'('' * WARNING: ZERO PRESSURE IN EXTPRES'')')
          ENDIF

          PRESO(KOBS,KCOUNT(KOBS)) = ZPRES

        ENDDO BODY_LOOP_S

!*    1.3   LOOP OVER THE REPORT, OBSERVATION CLEANING

      ELSEIF(LOBCLN) THEN

        LPRES_NEG=.FALSE.
        IMEON=KCOUNT(KOBS)
        IOBSTYPE = MTYPOB(KSET)
        ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
        IMSTYP = KBITLU(ICMOCH,1,10)
!ocl novrec
        BODY_LOOP_C: DO J=ICURPO+ICMHLN,ICURPO+ICMRLN-1,ICMBLN
          IFLG   = ROBSAR(J+NCMFLG)
          ICQFCO = KBITLU(IFLG,1,1)
          IF ( ICQFCO.NE.1 ) CYCLE BODY_LOOP_C
          IVNM = ROBSAR(J+NCMVNM)
          ZPRES = ROBSAR(J+NCMPPP)

          IF ( IOBSTYPE .EQ. NTEMP ) THEN
            IME=ZPRES
            IF(  IME.EQ. 100000 .OR. IME.EQ. 95000
     &      .OR. IME.EQ.  92500 .OR. IME.EQ. 90000
     &      .OR. IME.EQ.  85000 .OR. IME.EQ. 70000
     &      .OR. IME.EQ.  60000 .OR. IME.EQ. 50000
     &      .OR. IME.EQ.  40000 .OR. IME.EQ. 30000
     &      .OR. IME.EQ.  25000 .OR. IME.EQ. 20000
     &      .OR. IME.EQ.  15000 .OR. IME.EQ. 10000
     &      .OR. IME.EQ.   7000 .OR. IME.EQ.  5000
     &      .OR. IME.EQ.   3000 .OR. IME.EQ.  2000
     &      .OR. IME.EQ.   1000 ) THEN
               LLPF = .TRUE.
            ELSE
               LLPF = .FALSE.
            ENDIF

            IF( (NCONF.EQ.131 .OR. (NCONF.EQ.1.AND..NOT.LECMWF))
     &          .AND. .NOT.(LLPF) ) THEN
               IPOSRD=J+ICMBFL+ICMBRIL
               IF (NCONF.EQ.131.AND..NOT.LECMWF.AND.
     &            ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1)).EQ.RMDI)
     &         CYCLE BODY_LOOP_C
!I do not use RMDI because OMN is not written in
!conf 001 for some observations (FV)
               IREJECT=9999999999
               ZREJECT=IREJECT
               IF (NCONF.EQ.1.AND.NUPTRA.GT.0.AND.
     &            NINT(ROBSAR(J+NCMOMN)).EQ.IREJECT)
     &         CYCLE BODY_LOOP_C

               IF (ZPRES.GT.RPREG(KSET,KOBS).AND.
     &            (LECMWF.OR.NUPTRA.EQ.0)) THEN
                  IF (.NOT.LECMWF) THEN
                     ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                     ROBSAR(J+NCMOMN)=ZREJECT
                  ENDIF
                  CYCLE BODY_LOOP_C
               ENDIF
            ENDIF

            IF ( IVNM.EQ.NVNUMB(8) .AND. (LLPF) )
     &         CYCLE BODY_LOOP_C

            IF ( IVNM.EQ.NVNUMB(3) .AND. 
     &         ( .NOT.(LLPF) .OR. IMSTYP.EQ.NTDROP ) )
     &         CYCLE BODY_LOOP_C

          ENDIF

          IF ( ( IVNM.EQ.NVNUMB(5) .OR. IVNM.EQ.NVNUMB(63) )
     &       .AND. ZPRES.LE.30000. )
     &       CYCLE BODY_LOOP_C

          IF( IVNM.EQ.KVNM ) THEN
            IMEON=IMEON+1
            KPOS(KOBS,IMEON) = J
            ZPRES = ROBSAR(J+NCMPPP)
            IF(ZPRES.LE.0) THEN
              ZPRES = 50000.
cvj           WRITE(NULOUT,'('' * WARNING: ZERO PRESSURE IN EXTPRES'')')
              LPRES_NEG=.TRUE.
            ENDIF
            PRESO(KOBS,IMEON) = ZPRES
          ENDIF

        ENDDO BODY_LOOP_C

        KCOUNT(KOBS)=IMEON
        IF( LPRES_NEG ) THEN
          WRITE(NULOUT,'('' * WARNING: ZERO PRESSURE IN EXTPRES'')')
        ENDIF

!*    1.4   LOOP OVER THE REPORT, NORMAL CASE (Vector loop)

      ELSE
        IMEON=KCOUNT(KOBS)
        BODY_LOOP_V: DO J=ICURPO+ICMHLN,ICURPO+ICMRLN-1,ICMBLN
          IVNM = ROBSAR(J+NCMVNM)
          IF(IVNM.EQ.KVNM) THEN
            IMEON=IMEON+1
            KPOS(KOBS,IMEON) = J
            PRESO(KOBS,IMEON)= ROBSAR(J+NCMPPP)
            IF(PRESO(KOBS,IMEON) .LE. 0.0) PRESO(KOBS,IMEON)=50000.
          ENDIF
        ENDDO BODY_LOOP_V
        KCOUNT(KOBS)=IMEON
      ENDIF

!    -------------------------------------------------------------------
!*    2.    CHECK DIMENSION
!           ---------------

      IF(KCOUNT(KOBS).GT.KDIM2) THEN
        WRITE(NULERR,'('' *** ERROR IN EXTPRES'')')
        WRITE(NULERR,'('' KSET  ='',I10,'' KOBS  ='',I10)') KSET,KOBS
        WRITE(NULERR,'('' KCOUNT='',I10,'' KDIM2='',I10)')
     &                    KCOUNT(KOBS),KDIM2
        CALL ABOR1('EXTPRES: ABOR1 CALLED')
      ENDIF

!    -------------------------------------------------------------------
      RETURN
      END SUBROUTINE EXTPRES
