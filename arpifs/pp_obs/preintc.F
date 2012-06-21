      SUBROUTINE PREINTC(KSET,KMXLEN,
     &                   PCLWF5,PCCF5)

!****  PREINTC  - PREPARATION OF THE VERTICAL INTERPOLATION

!     D. VASILJEVIC           02/01/91       ECMWF

!     PURPOSE
!     -------

!        PREINTC PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTC(KSET,
!    4                PCLWF5,PCCF5)

!        WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PCLWF5  = CLW VALUES (MODEL) AT OB. POINTS
!              PCCF5   = CC VALUES (MODEL) AT OB. POINTS

!        PREINTC IS CALLED FROM UPPERAIR AND SATEM

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------
!     L. Isaksen  96-02-20  NFLEV --> NFLEVG
!     M. Fisher   96-05-16  Fill from GOMCLW5, etc. if in tangent linear


!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMVO   , ONLY : GOMCLW   ,GOMCC    ,GOMCLW5  ,GOMCC5   ,
     &            GSMCLW   ,GSMCC    ,GSMCLW5  ,GSMCC5
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM
      USE YOMVRTL  , ONLY : LTLINT   ,LOBSTL

      IMPLICIT LOGICAL(L)
      REAL
     & PCLWF5  (KMXLEN,0:NFLEVG  ),PCCF5   (KMXLEN,0:NFLEVG  )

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
              PCLWF5(JOBS,JLEV) = GOMCLW5(JLEV,IPOSM)
              PCCF5 (JOBS,JLEV) = GOMCC5 (JLEV,IPOSM)
            ELSE
              PCLWF5(JOBS,JLEV) = GOMCLW (JLEV,IPOSM)
              PCCF5 (JOBS,JLEV) = GOMCC  (JLEV,IPOSM)
            ENDIF
          ENDDO
        ELSE
          DO JLEV = 1,NFLEVG
            IF(LTLINT .AND. LOBSTL) THEN
              PCLWF5(JOBS,JLEV) = GSMCLW5(JLEV,IPOSM)
              PCCF5 (JOBS,JLEV) = GSMCC5 (JLEV,IPOSM)
            ELSE
              PCLWF5(JOBS,JLEV) = GSMCLW (JLEV,IPOSM)
              PCCF5 (JOBS,JLEV) = GSMCC  (JLEV,IPOSM)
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

