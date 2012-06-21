      SUBROUTINE PREINTC(KDLEN,KSET
     &                  ,PCLWF5,PCIWF5,PCCF5)

!****  PREINTC  - PREPARATION OF THE VERTICAL INTERPOLATION

!     D. VASILJEVIC           02/01/91       ECMWF

!     PURPOSE
!     -------

!        PREINTC PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTC(KDLEN,KSET,PCLWF5,PCIWF5,PCCF5)

!        WHERE KDLEN  = FIRST DIMENSION
!              KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PCLWF5  = CLW VALUES (MODEL) AT OB. POINTS
!              PCIWF5  = CIW VALUES (MODEL) AT OB. POINTS
!              PCCF5   = CC VALUES (MODEL) AT OB. POINTS

!        PREINTC IS CALLED FROM UPPERAIR AND TOVCLR

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------
!     L. Isaksen  96-02-20  NFLEV --> NFLEVG
!     M. Fisher   96-05-16  Fill from GOMCLW5, etc. if in tangent linear
!     E. Andersson97-11-15  GOM-variables more flexible

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMVO   , ONLY :
     &            GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GOMCLW5  ,GOMCIW5  ,GOMCC5   ,
     &            GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            GSMCLW5  ,GSMCIW5  ,GSMCC5   ,
     &            LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMCLW  ,LGSMCIW  ,LGSMCC
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM
      USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: KSET,KDLEN
      REAL PCLWF5  (KDLEN,0:NFLEVG  )
     &    ,PCIWF5  (KDLEN,0:NFLEVG  )
     &    ,PCCF5   (KDLEN,0:NFLEVG  )
      INTEGER IOBSTYPE,IABNOB,IPOSM
     &       ,JOBS,JLEV

!     ------------------------------------------------------------------
!*
!*
!        1.       PREPARATION OF INTERPOLATION
!                 ----------------------------

      IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.1   FIND OUT RELEVANT ARRAYS FOR EACH OBSERVATION

      DO JOBS = 1,MLNSET(KSET)
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM  = MAPOMM(IABNOB)

!*          1.1.1 FILL OUT THE AD HOC ARRAYS WITH THE MODEL VALUES FOR
!                 CLOUD COVER AND LIQUID WATER CONTENT

        IF(IOBSTYPE.NE.NSATEM) THEN
          DO JLEV = 1,NFLEVG
            IF(LTLINT .AND. LOBSTL) THEN
              IF(LGOMCLW) PCLWF5(JOBS,JLEV) = GOMCLW5(JLEV,IPOSM)
              IF(LGOMCIW) PCIWF5(JOBS,JLEV) = GOMCIW5(JLEV,IPOSM)
              IF(LGOMCC)  PCCF5 (JOBS,JLEV) = GOMCC5 (JLEV,IPOSM)
            ELSE
              IF(LGOMCLW) PCLWF5(JOBS,JLEV) = GOMCLW (JLEV,IPOSM)
              IF(LGOMCIW) PCIWF5(JOBS,JLEV) = GOMCIW (JLEV,IPOSM)
              IF(LGOMCC)  PCCF5 (JOBS,JLEV) = GOMCC  (JLEV,IPOSM)
            ENDIF
          ENDDO
        ELSE
          DO JLEV = 1,NFLEVG
            IF(LTLINT .AND. LOBSTL) THEN
              IF(LGSMCLW) PCLWF5(JOBS,JLEV) = GSMCLW5(JLEV,IPOSM)
              IF(LGSMCIW) PCIWF5(JOBS,JLEV) = GSMCIW5(JLEV,IPOSM)
              IF(LGSMCC)  PCCF5 (JOBS,JLEV) = GSMCC5 (JLEV,IPOSM)
            ELSE
              IF(LGSMCLW) PCLWF5(JOBS,JLEV) = GSMCLW (JLEV,IPOSM)
              IF(LGSMCIW) PCIWF5(JOBS,JLEV) = GSMCIW (JLEV,IPOSM)
              IF(LGSMCC)  PCCF5 (JOBS,JLEV) = GSMCC  (JLEV,IPOSM)
            ENDIF
          ENDDO
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTC
