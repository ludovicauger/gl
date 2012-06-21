      SUBROUTINE PREINTCA(KSET  ,KMXLEN,
     &                    PCLWF ,PCCF ,
     &                    PCLWF5,PCCF5 )

!****  PREINTCA  - ADJOINT OF PREPARATION OF THE VERTICAL INTERPOLATION

!     D. VASILJEVIC           02/01/91       ECMWF

!     PURPOSE
!     -------

!        ADJOINT CALCULATION OF INTERPOLATION PREPARATION.

!**   INTERFACE
!     ---------

!        CALL PREINTCA(KSET,  KMXLEN,
!    1                 PCLWF ,PCCF ,
!    2                 PCLWF5,PCCF5 )
!      WHERE KSET    = NUMBER (NUMERO) OF THE OBS SET TO BE TREATED
!            KMXLEN  = SET LEN.
!            PCLWF   =  ..................... PCLWF5
!            PCCF    =  ..................... PCCF5
!            PCLWF5  = CLW VALUES (MODEL) AT OB. POINTS
!            PCCF5   = CC VALUES (MODEL) AT OB. POINTS

!        PREINTCA IS CALLED FROM UPPERAIR AND TOVCLR.

!**   METHOD
!     ------


!**   EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!        E.Andersson: 96-07-08  Fujitsu vectorisation

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG
      USE YOMMVO   , ONLY : GOMCLW   ,GOMCC    ,GSMCLW   ,GSMCC
      USE YOMOBA   , ONLY : MAPOMM
      USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MABNOB
      USE YOMCOCTP , ONLY : NSATEM

      IMPLICIT LOGICAL(L)
      REAL
     & PCLWF5  (KMXLEN,0:NFLEVG  ),PCCF5   (KMXLEN,0:NFLEVG  )
      REAL
     & PCLWF   (KMXLEN,  NFLEVG  ),PCCF    (KMXLEN,  NFLEVG  )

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
!OCL NOALIAS
          DO JLEV = 1,NFLEVG
            GOMCLW(JLEV,IPOSM) = GOMCLW(JLEV,IPOSM)+PCLWF(JOBS,JLEV)
            GOMCC (JLEV,IPOSM) = GOMCC (JLEV,IPOSM)+PCCF (JOBS,JLEV)
          ENDDO
        ELSE
!OCL NOALIAS
          DO JLEV = 1,NFLEVG
            GSMCLW(JLEV,IPOSM) = PCLWF(JOBS,JLEV)
            GSMCC (JLEV,IPOSM) = PCCF (JOBS,JLEV)
          ENDDO
        ENDIF

      ENDDO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREINTCA

