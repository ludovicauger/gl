      SUBROUTINE PREINTCTL(KDLEN,KSET,PCLWF,PCIWF,PCCF)

!****  PREINTC  - PREPARATION OF VERTICAL INTERPOLATION, TANGENT LINEAR

!     D. VASILJEVIC           02/01/91       ECMWF
!     (TANGENT LINEAR VERSION - MIKE FISHER ECMWF)

!     PURPOSE
!     -------

!        PREINTCTL PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTCTL(KDLEN,KSET,PCLWF,PCIWF,PCCF)

!        WHERE KDLEN  = FIRST DIMENSION
!              KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PCLWF   = CLW VALUES (MODEL) AT OB. POINTS
!              PCIWF   = CIW VALUES (MODEL) AT OB. POINTS
!              PCCF    = CC VALUES (MODEL) AT OB. POINTS

!        PREINTCTL IS CALLED FROM UPPERAIR AND SATEM

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------
!     L.Isaksen   : 96-02-20  NFLEV --> NFLEVG
!     E.Andersson : 97-11-15  GOM-variables more flexible

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMVO   , ONLY :
     &            GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMCLW  ,LGSMCIW  ,LGSMCC
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: KSET,KDLEN
      REAL PCLWF  (KDLEN,  NFLEVG  )
     &    ,PCIWF  (KDLEN,  NFLEVG  )
     &    ,PCCF   (KDLEN,  NFLEVG  )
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
            IF(LGOMCLW) PCLWF(JOBS,JLEV) = GOMCLW(JLEV,IPOSM)
            IF(LGOMCIW) PCIWF(JOBS,JLEV) = GOMCIW(JLEV,IPOSM)
            IF(LGOMCC)  PCCF (JOBS,JLEV) = GOMCC (JLEV,IPOSM)
          ENDDO
        ELSE
          DO JLEV = 1,NFLEVG
            IF(LGSMCLW) PCLWF(JOBS,JLEV) = GSMCLW(JLEV,IPOSM)
            IF(LGSMCIW) PCIWF(JOBS,JLEV) = GSMCIW(JLEV,IPOSM)
            IF(LGSMCC)  PCCF (JOBS,JLEV) = GSMCC (JLEV,IPOSM)
          ENDDO
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTCTL
