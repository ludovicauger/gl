      SUBROUTINE SUDIMG(KULOUT)

!**** *SUDIMG* - Setting up the dimensioning of the arrays related
!****            to first guess constraint and for canari OI.

!     Purpose.
!     -------
!           Initialisation of common YOMDIMG containing the dimensions
!     of arrays related to first guess constraint and canari OI.

!**   Interface.
!**   ---------
!**   *CALL* * SUDIMG(KULOUT)*
!**         KULOUT:  logical unit for the output
!**         The common YOMDIMG is an implicit output of SUDIMG

!     Author: Bill Heckley and Patrick moll
!     Date  : 90-17-12

!     Modifications
!     -------------
!     Patrick Moll    90/01/03
!     Patrick Moll    90/01/28
!     Patrick Moll    92/07/08


!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDLSUR   ,NFLEVG
      USE YOMDIMG  , ONLY : NGERGB   ,NGERGE   ,NEMMOB   ,NEMMOE   ,
     &            NGERSB   ,NGERSE   ,NEMSOB   ,NEMSOE   ,NGE3D    ,
     &            NEMMO    ,NGE2D    ,NEMSO
      USE YOMCT0   , ONLY : LCANARI

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*       1. Initialize guess errors positioning for canari.
!           -----------------------------------------------

      IF (LCANARI) THEN

        NGE3D=2
        NGERGB(0)=1
        NGERGE(0)=NDLSUR*NFLEVG*NGE3D
        NGERGB(1)=1
        NGERGE(1)=NDLSUR*NFLEVG
        NGERGB(2)=NGERGB(1)+NGERGE(1)
        NGERGE(2)=NDLSUR*NFLEVG
        NEMMO=2
        NEMMOB(0)=1
        NEMMOE(0)=NFLEVG*NEMMO
        NEMMOB(1)=1
        NEMMOE(1)=NFLEVG
        NEMMOB(2)=NEMMOB(1)+NEMMOE(1)
        NEMMOE(2)=NFLEVG

        NGE2D=1
        NGERSB(0)=1
        NGERSE(0)=NDLSUR*NGE2D
        NGERSB(1)=1
        NGERSE(1)=NDLSUR
        NEMSO=1
        NEMSOB(0)=1
        NEMSOE(0)=NEMSO
        NEMSOB(1)=1
        NEMSOE(1)=1
      ENDIF

      RETURN
      END SUBROUTINE SUDIMG
