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
!     F. Veerse       97/11/13 - Modify TEMP rejection test wrt orography
!    -------------------------------------------------------------------

      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MAPOMM
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMOCH
     &                     ,NCMBFL   ,NCMBRIL
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMESQN  ,NCMPPP   ,NCMIFC1
     &                     ,NCMOMN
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

#include "fcobs.h"
#include "qabitu.h"
!    -------------------------------------------------------------------
!*    1.    EXTRACT PRESSURES
!           -----------------

!*    1.1   GET SOME INFORMATIONS

      IPROK( 1)=100000
      IPROK( 2)= 95000
      IPROK( 3)= 92500
      IPROK( 4)= 90000
      IPROK( 5)= 85000
      IPROK( 6)= 70000
      IPROK( 7)= 60000
      IPROK( 8)= 50000
      IPROK( 9)= 40000
      IPROK(10)= 30000
      IPROK(11)= 25000
      IPROK(12)= 20000
      IPROK(13)= 15000
      IPROK(14)= 10000
      IPROK(15)=  7000
      IPROK(16)=  5000
      IPROK(17)=  3000
      IPROK(18)=  2000
      IPROK(19)=  1000

      IOBSTYPE = MTYPOB(KSET)
      IABNOB = MABNOB(KOBS,KSET)
      ICURPO = MOBPNT(IABNOB)
      IPOSM  = MAPOMM(IABNOB)
      ICMRLN = INTREA(ROBSAR(ICURPO+NCMRLN))
      ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
      ICMBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
      ICMOCH = INTREA(ROBSAR(ICURPO+NCMOCH))
      ICMBFL = INTREA(ROBSAR(ICURPO+NCMBFL))
      ICMBRIL= INTREA(ROBSAR(ICURPO+NCMBRIL))
      IMSTYP = KBITLU(ICMOCH,1,10)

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
        BODY_LOOP_C: DO J=ICURPO+ICMHLN,ICURPO+ICMRLN-1,ICMBLN
          CALL FLGOBA(J,LLOK)
          IF(.NOT.LLOK) CYCLE BODY_LOOP_C
          IVNM = INTREA(ROBSAR(J+NCMVNM))
          ZPRES = ROBSAR(J+NCMPPP)

          IF ( IOBSTYPE .EQ. NTEMP ) THEN

            IF(NCONF.EQ.131.OR.(NCONF.EQ.1.AND..NOT.LECMWF)) THEN
              DO JPP=1,19
                IF ( INTREA(ZPRES) .EQ. IPROK(JPP) ) GOTO 1202
              ENDDO
              IPOSRD=J+ICMBFL+ICMBRIL
              IF (NCONF.EQ.131.AND..NOT.LECMWF.AND.
     &            ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1)).EQ.RMDI)
     &          CYCLE BODY_LOOP_C
!I do not use RMDI because OMN is not written in 
!conf 001 for some observations (FV)
              IREJECT=9999999999
              ZREJECT=IREJECT
              IF (NCONF.EQ.1.AND.NUPTRA.GT.0.AND.
     &            NINT(ROBSAR(IPOSRD+NCMOMN)).EQ.IREJECT) 
     &          CYCLE BODY_LOOP_C
              IF(ZPRES.GT.RPREG(KSET,KOBS).AND.
     &           (LECMWF.OR.NUPTRA.EQ.0)) THEN 
                IF (.NOT.LECMWF) THEN
                 ROBSAR(IPOSRD+NCMIFC1(NUPTRA+1))=RMDI
                 ROBSAR(IPOSRD+NCMOMN)=ZREJECT
                ENDIF
                CYCLE BODY_LOOP_C
              ENDIF
 1202         CONTINUE
            ENDIF

            IF ( IVNM.EQ.NVNUMB(8) ) THEN
              DO JPP=1,19
                IF (INTREA(ZPRES).EQ.IPROK(JPP)) CYCLE BODY_LOOP_C
              ENDDO
            ENDIF
            IF ( IVNM.EQ.NVNUMB(3) ) THEN
              LLFP=.FALSE.
              DO JPP=1,19
                IF (INTREA(ZPRES).EQ.IPROK(JPP)) THEN
                  LLFP=.TRUE.
                  EXIT
                ENDIF
              ENDDO
              IF (.NOT.LLFP) CYCLE BODY_LOOP_C
            ENDIF
            IF ( IMSTYP.EQ.NTDROP ) THEN
              IF ( IVNM.EQ.NVNUMB(3) ) CYCLE BODY_LOOP_C
            ENDIF
          ENDIF

          IF ( ( IVNM.EQ.NVNUMB(5) .OR. IVNM.EQ.NVNUMB(63) )
     &     .AND. ZPRES.LE.37500. ) CYCLE BODY_LOOP_C

          IF( IVNM.EQ.KVNM ) THEN
            KCOUNT(KOBS) = KCOUNT(KOBS)+1
            KPOS(KOBS,KCOUNT(KOBS)) = J

            ZPRES = ROBSAR(J+NCMPPP)
            IF(ZPRES.LE.0) THEN
              ZPRES = 50000.
              WRITE(NULOUT,'('' * WARNING: ZERO PRESSURE IN EXTPRES'')')
            ENDIF
            PRESO(KOBS,KCOUNT(KOBS)) = ZPRES
          ENDIF
        ENDDO BODY_LOOP_C

!*    1.4   LOOP OVER THE REPORT, NORMAL CASE (Vector loop)

      ELSE
        BODY_LOOP_V: DO J=ICURPO+ICMHLN,ICURPO+ICMRLN-1,ICMBLN
          IVNM = INTREA(ROBSAR(J+NCMVNM))
          IF(IVNM.EQ.KVNM) THEN
            KCOUNT(KOBS) = KCOUNT(KOBS)+1
            KPOS(KOBS,KCOUNT(KOBS)) = J
            PRESO(KOBS,KCOUNT(KOBS)) = ROBSAR(J+NCMPPP)
          ENDIF
        ENDDO BODY_LOOP_V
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
