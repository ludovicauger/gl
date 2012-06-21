      SUBROUTINE PRTGOM(KSETS,KSETE)

!****  PRTGOM  - PRINT RMS OF GOM-ARRAYS

!     E. ANDERSSON            07/02/96       ECMWF

!     PURPOSE
!     -------

!        DIAGNOSTIC PRINT OF RMS OF GOM-ARRAYS
!     MODEL VALUES INTERPOLATED TO OBSERVATION POINTS
!     OR (AFTER THE ADJOINT) GRADIENTS

!**   INTERFACE
!     ---------

!        CALL PREINT

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------
!        NONE

!**   MODIFICATIONS
!     -------------
!     Erik Andersson 96:07:02 Reproducible on Fujitsu
!     Mats Hamrud    96:07:19 Message passing
!     Erik Andersson 97:11:14 GOM-variables more flexible
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCT0   , ONLY : NPROC
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSYNOP   ,NDRIBU   ,NSATEM   ,NPAOB    ,
     &            NSCATT
      USE YOMMVO   , ONLY :
     &  GOMU     ,GOMV     ,GOMT     ,GOMQ     ,GOMO3    ,GOSP     ,
     &  GSMU,     GSMV     ,GSMT     ,GSMQ     ,GSMO3    ,GSSP     ,
     &  GSSUL    ,GSSVL    ,
     &  GSCU     ,GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,
     &  LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,LGOMO3   ,
     &  LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,LGSMO3
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT NONE
      REAL, DIMENSION(NFLEVG) ::
     &      ZSURU,ZSURV,ZSURT,ZSURQ,ZSURO3,ZSURPS
     &     ,ZCONU,ZCONV,ZCONT,ZCONQ,ZCONO3,ZCONPS
     &     ,ZTOVU,ZTOVV,ZTOVT,ZTOVQ,ZTOVO3,ZTOVPS
      REAL ZSCAU       ,ZSCAV
     &    ,ZSCAT       ,ZSCAQ       ,ZSCAPS

      INTEGER, INTENT(IN) :: KSETE,KSETS
      INTEGER ISUR,ICON,ITOV,ISCA,ITYPOB,IABNOB,IPOSM
      INTEGER JSET,JOBS,JLEV,JL
      REAL ZERO3

!     ------------------------------------------------------------------
!*
!*
!        1.       INITIALIZE
!                 ----------

!*          1.1   INITIALIZE ARRAYS AND COUNTERS

      ZSURU(:)=0.
      ZSURV(:)=0.
      ZSURT(:)=0.
      ZSURQ(:)=0.
      ZSURO3(:)=0.
      ZSURPS(:)=0.

      ZCONU(:)=0.
      ZCONV(:)=0.
      ZCONT(:)=0.
      ZCONQ(:)=0.
      ZCONO3(:)=0.
      ZCONPS(:)=0.

      ZTOVU(:)=0.
      ZTOVV(:)=0.
      ZTOVT(:)=0.
      ZTOVQ(:)=0.
      ZTOVO3(:)=0.
      ZTOVPS(:)=0.

      ZSCAU=0.
      ZSCAV=0.
      ZSCAT=0.
      ZSCAQ=0.
      ZSCAPS=0.

      ISUR=0
      ICON=0
      ITOV=0
      ISCA=0

!*          1.2   LOOP OBSERVATION SETS

      SET_LOOP: DO JSET=KSETS,KSETE
        ITYPOB = MOD(MTYPOB(JSET),100)

!*          1.3   LOOP OBSERVATIONS WITHIN SETS, SURFACE

        DO JOBS = 1,MLNSET(JSET)
          IABNOB = MABNOB(JOBS,JSET)
          IPOSM  = MAPOMM(IABNOB)

!*          1.3.1 TOVS

          IF(ITYPOB.EQ.NSATEM) THEN
            ZTOVPS(NFLEVG) = ZTOVPS(NFLEVG) + GSSP(IPOSM)**2
            IF(.NOT.LGSMU)
     &       ZTOVU(NFLEVG)  = ZTOVU(NFLEVG)  + GSSUL(IPOSM)**2
            IF(.NOT.LGSMV)
     &       ZTOVV(NFLEVG)  = ZTOVV(NFLEVG)  + GSSVL(IPOSM)**2
            ITOV=ITOV+1

!*          1.3.2 SCATTEROMETER

          ELSEIF(ITYPOB.EQ.NSCATT) THEN
            ZSCAPS = ZSCAPS + GSCPS(IPOSM)**2
            ZSCAU  = ZSCAU  + GSCU(IPOSM)**2
            ZSCAV  = ZSCAV  + GSCV(IPOSM)**2
            ZSCAT  = ZSCAT  + GSCT(IPOSM)**2
            ZSCAQ  = ZSCAQ  + GSCQ(IPOSM)**2
            ISCA=ISCA+1

!*          1.3.3 SURFACE DATA

          ELSEIF(ITYPOB.EQ.NSYNOP .OR. ITYPOB.EQ.NDRIBU .OR.
     &     ITYPOB.EQ.NPAOB) THEN
            ZSURPS(NFLEVG) = ZSURPS(NFLEVG) + GOSP(IPOSM)**2
            ISUR=ISUR+1

!*          1.3.4 UPPER AIR DATA

          ELSE
            ZCONPS(NFLEVG) = ZCONPS(NFLEVG) + GOSP(IPOSM)**2
            ICON=ICON+1
          ENDIF
        ENDDO

!*          1.4   LOOP OBSERVATIONS WITHIN SETS, UPPER AIR

        DO JOBS = 1,MLNSET(JSET)
          IABNOB = MABNOB(JOBS,JSET)
          IPOSM  = MAPOMM(IABNOB)

!*          1.4.1 TOVS

          IF(ITYPOB.EQ.NSATEM) THEN
            DO JLEV = 1,NFLEVG
              IF(LGSMU)
     &         ZTOVU(JLEV) = ZTOVU(JLEV) + GSMU(JLEV,IPOSM)**2
              IF(LGSMV)
     &         ZTOVV(JLEV) = ZTOVV(JLEV) + GSMV(JLEV,IPOSM)**2
              IF(LGSMT)
     &         ZTOVT(JLEV) = ZTOVT(JLEV) + GSMT(JLEV,IPOSM)**2
              IF(LGSMQ)
     &         ZTOVQ(JLEV) = ZTOVQ(JLEV) + GSMQ(JLEV,IPOSM)**2
              IF(LGSMO3)
     &         ZTOVO3(JLEV) = ZTOVO3(JLEV) + GSMO3(JLEV,IPOSM)**2
            ENDDO

!*          1.4.2 SCATTEROMETER, DO NOTHING

          ELSEIF(ITYPOB.EQ.NSCATT) THEN
            CONTINUE

!*          1.4.3 SURFACE DATA, YES THEY HAVE UPPER-AIR COMPONENT

          ELSEIF(ITYPOB.EQ.NSYNOP .OR. ITYPOB.EQ.NDRIBU .OR.
     &     ITYPOB.EQ.NPAOB) THEN
            DO JLEV = 1,NFLEVG
              IF(LGOMU)
     &         ZSURU(JLEV) = ZSURU(JLEV) + GOMU(JLEV,IPOSM)**2
              IF(LGOMV)
     &         ZSURV(JLEV) = ZSURV(JLEV) + GOMV(JLEV,IPOSM)**2
              IF(LGOMT)
     &         ZSURT(JLEV) = ZSURT(JLEV) + GOMT(JLEV,IPOSM)**2
              IF(LGOMQ)
     &         ZSURQ(JLEV) = ZSURQ(JLEV) + GOMQ(JLEV,IPOSM)**2
              IF(LGOMO3)
     &         ZSURO3(JLEV) = ZSURO3(JLEV) + GOMO3(JLEV,IPOSM)**2
            ENDDO

!*          1.4.4 UPPER AIR DATA

          ELSE
            DO JLEV = 1,NFLEVG
              IF(LGOMU)
     &         ZCONU(JLEV) = ZCONU(JLEV) + GOMU(JLEV,IPOSM)**2
              IF(LGOMV)
     &         ZCONV(JLEV) = ZCONV(JLEV) + GOMV(JLEV,IPOSM)**2
              IF(LGOMT)
     &         ZCONT(JLEV) = ZCONT(JLEV) + GOMT(JLEV,IPOSM)**2
              IF(LGOMQ)
     &         ZCONQ(JLEV) = ZCONQ(JLEV) + GOMQ(JLEV,IPOSM)**2
              IF(LGOMO3)
     &         ZCONO3(JLEV) = ZCONO3(JLEV) + GOMO3(JLEV,IPOSM)**2
            ENDDO
          ENDIF

        ENDDO

!*          1.9   CLOSE THE OBS. SET LOOP

      ENDDO SET_LOOP
!*
!     ------------------------------------------------------------------

!        2.       GATHER INFORMATION FROM OTHER PES.
!                 ----------------------------------

      IF(NPROC.GT.1) THEN
        CALL GATHERGOM(ISUR,ICON,ITOV,ISCA,
     &   ZSURU,ZSURV,ZSURT,ZSURQ,ZSURO3,ZSURPS,
     &   ZCONU,ZCONV,ZCONT,ZCONQ,ZCONO3,ZCONPS,
     &   ZTOVU,ZTOVV,ZTOVT,ZTOVQ,ZTOVO3,ZTOVPS,
     &   ZSCAU,ZSCAV,ZSCAT,ZSCAQ       ,ZSCAPS)
      ENDIF

!     ------------------------------------------------------------------

!        3.       PRINT
!                 -----

      WRITE(NULOUT,'(1X,120(''*''),/)')
      WRITE(NULOUT,*) ' RMS OF GOM-ARRAYS, SIMULATION NO: ',NSIM4D
      WRITE(NULOUT,*)
     &  ' MODEL VALUES INTERPOLATED TO OBSERVATION LOCATIONS'
      WRITE(NULOUT,*) ' OR, AFTER THE ADJOINT - GRADIENTS'
      WRITE(NULOUT,*) ' FOR OBSERVATION SETS ',KSETS,' TO ',KSETE

!*          3.1   UPPER-AIR DATA

      WRITE(NULOUT,'(/3X,I5,A,5(A,20X),A)')
     &                  ICON,' UPPER-AIR DATA '
     &                 ,'U','V','T','Q','O3','PS'
      IF(ICON.NE.0) THEN
        DO JL=1,NFLEVG
          WRITE(NULOUT,'(1X,I3,2X,6F20.13)')
     &      JL,SQRT(ZCONU(JL) /ICON)
     &        ,SQRT(ZCONV(JL) /ICON)
     &        ,SQRT(ZCONT(JL) /ICON)
     &        ,SQRT(ZCONQ(JL) /ICON)
     &        ,SQRT(ZCONO3(JL)/ICON)
     &        ,SQRT(ZCONPS(JL)/ICON)
        ENDDO
      ENDIF

!*          3.2   SURFACE DATA

      WRITE(NULOUT,'(/3X,I5,A,5(A,20X),A)')
     &                  ISUR,' SURFACE OBS    '
     &                 ,'U','V','T','Q','O3','PS'
      IF(ISUR.NE.0) THEN
        DO JL=1,NFLEVG
          WRITE(NULOUT,'(1X,I3,2X,6F20.13)')
     &      JL,SQRT(ZSURU(JL) /ISUR)
     &        ,SQRT(ZSURV(JL) /ISUR)
     &        ,SQRT(ZSURT(JL) /ISUR)
     &        ,SQRT(ZSURQ(JL) /ISUR)
     &        ,SQRT(ZSURO3(JL)/ISUR)
     &        ,SQRT(ZSURPS(JL)/ISUR)
        ENDDO
      ENDIF

!*          3.3   TOVS

      WRITE(NULOUT,'(/3X,I5,A,5(A,20X),A)')
     &                  ITOV,' TOVS DATA      '
     &                 ,'U','V','T','Q','O3','PS'
      IF(ITOV.NE.0) THEN
        DO JL=1,NFLEVG
          WRITE(NULOUT,'(1X,I3,2X,6F20.13)')
     &      JL,SQRT(ZTOVU(JL) /ITOV)
     &        ,SQRT(ZTOVV(JL) /ITOV)
     &        ,SQRT(ZTOVT(JL) /ITOV)
     &        ,SQRT(ZTOVQ(JL) /ITOV)
     &        ,SQRT(ZTOVO3(JL)/ITOV)
     &        ,SQRT(ZTOVPS(JL)/ITOV)
        ENDDO
      ENDIF

!*          3.5   SCATTEROMETER

      ZERO3=0.
      WRITE(NULOUT,'(/3X,I5,A,5(A,20X),A)')
     &                  ISCA,' SCATTEROMETER  '
     &                 ,'U','V','T','Q','O3','PS'
      IF(ISCA.NE.0) THEN
        JL=NFLEVG
        WRITE(NULOUT,'(1X,I3,2X,6F20.13/)')
     &      JL,SQRT(ZSCAU /ISCA)
     &        ,SQRT(ZSCAV /ISCA)
     &        ,SQRT(ZSCAT /ISCA)
     &        ,SQRT(ZSCAQ /ISCA)
     &        ,ZERO3
     &        ,SQRT(ZSCAPS/ISCA)
      ENDIF
!*
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRTGOM
