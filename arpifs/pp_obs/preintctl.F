      SUBROUTINE PREINTCTL (KSET,KMXLEN,PCLWF,PCCF)

!****  PREINTC  - PREPARATION OF VERTICAL INTERPOLATION, TANGENT LINEAR

!     D. VASILJEVIC           02/01/91       ECMWF
!     (TANGENT LINEAR VERSION - MIKE FISHER ECMWF)

!     PURPOSE
!     -------

!        PREINTCTL PREPARES INTERPOLATION FOR ONE SET OF OBSERVATIONS.

!**   INTERFACE
!     ---------

!        CALL PREINTCTL(KSET,KMXLEN,PCLWF,PCCF)
!    2                  PCLWF5,PCCF5)

!        WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!              PCLWF   = CLW VALUES (MODEL) AT OB. POINTS
!              PCCF    = CC VALUES (MODEL) AT OB. POINTS

!        PREINTCTL IS CALLED FROM UPPERAIR AND SATEM

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMVO   , ONLY : GOMCLW   ,GOMCC    ,GSMCLW   ,GSMCC
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT LOGICAL(L)
      REAL
     & PCLWF  (KMXLEN,  NFLEVG  ),PCCF   (KMXLEN,  NFLEVG  )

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
            PCLWF(JOBS,JLEV) = GOMCLW(JLEV,IPOSM)
            PCCF (JOBS,JLEV) = GOMCC (JLEV,IPOSM)
          ENDDO
        ELSE
          DO JLEV = 1,NFLEVG
            PCLWF(JOBS,JLEV) = GSMCLW(JLEV,IPOSM)
            PCCF (JOBS,JLEV) = GSMCC (JLEV,IPOSM)
          ENDDO
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTCTL
