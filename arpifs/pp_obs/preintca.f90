      SUBROUTINE PREINTCA(KDLEN,KSET,PCLWF,PCIWF,PCCF)

!****  PREINTCA  - ADJOINT OF PREPARATION OF THE VERTICAL INTERPOLATION

!     D. VASILJEVIC           02/01/91       ECMWF

!     PURPOSE
!     -------

!        ADJOINT CALCULATION OF INTERPOLATION PREPARATION.

!**   INTERFACE
!     ---------

!        CALL PREINTCA(KDLEN,KSET,
!    1                 PCLWF ,PCIWF ,PCCF)
!      WHERE KDLEN  = FIRST DIMENSION
!            KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!            PCLWF   = CLW VALUES (MODEL) AT OB. POINTS
!            PCIWF   = CIW VALUES (MODEL) AT OB. POINTS
!            PCCF    = CC VALUES (MODEL) AT OB. POINTS

!        PREINTCA IS CALLED FROM UPPERAIR AND TOVCLR.

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------
!     L.Isaksen   : 96-02-20  NFLEV --> NFLEVG
!     E.Andersson : 96-07-08  Fujitsu vectorisation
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
      REAL PCLWF   (KDLEN,  NFLEVG  )
     &    ,PCIWF   (KDLEN,  NFLEVG  )
     &    ,PCCF    (KDLEN,  NFLEVG  )
      INTEGER IOBSTYPE,IABNOB,IPOSM
     &       ,JOBS,JLEV

!     ------------------------------------------------------------------
!*
!*
!        1.       ADJOINT OF INTERPOLATION PREPARATION
!                 ------------------------------------

      IOBSTYPE = MOD(MTYPOB(KSET),100)

!*          1.1   STORE THE GRADIENT IN GOM. TABLES BY OVERWRITING THEM

      DO JOBS = 1,MLNSET(KSET)
        IABNOB = MABNOB(JOBS,KSET)
        IPOSM = MAPOMM(IABNOB)

!*          1.1.1 FILL OUT THE GRAD, TABLES

        IF(IOBSTYPE.NE.NSATEM) THEN
          DO JLEV = 1,NFLEVG
            IF(LGOMCLW) GOMCLW(JLEV,IPOSM) =
     &                  GOMCLW(JLEV,IPOSM)+PCLWF(JOBS,JLEV)
            IF(LGOMCIW) GOMCIW(JLEV,IPOSM) =
     &                  GOMCIW(JLEV,IPOSM)+PCIWF(JOBS,JLEV)
            IF(LGOMCC)  GOMCC (JLEV,IPOSM) =
     &                  GOMCC (JLEV,IPOSM)+PCCF (JOBS,JLEV)
          ENDDO
        ELSE
          DO JLEV = 1,NFLEVG
            IF(LGSMCLW) GSMCLW(JLEV,IPOSM) =
     &                  GSMCLW(JLEV,IPOSM)+PCLWF(JOBS,JLEV)
            IF(LGSMCIW) GSMCIW(JLEV,IPOSM) =
     &                  GSMCIW(JLEV,IPOSM)+PCIWF(JOBS,JLEV)
            IF(LGSMCC)  GSMCC (JLEV,IPOSM) =
     &                  GSMCC (JLEV,IPOSM)+PCCF (JOBS,JLEV)
          ENDDO
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTCA
