      SUBROUTINE THIBOX(PLAT,PLON,PBSIZE,KBOX)

!**** SUBROUTINE THIBOX - BOX INDEX FOR SATELLITE DATA THINNING

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        THINNIG THE SATELLITE DATA REQUIRES A GEOGRAPHICALLY FIXED
!     NET OF BOXES. INDEX OF SUCH A BOX IS CALCULATED HERE.

!**   INTERFACE
!     ---------

!     ***CALL THIBOX(PLAT,PLON,PBSIZE,KBOX)
!     WHERE PLAT   = LATITUDE OF OBSERVATION IN RADIANS
!           PLON   = LONGITUDE OF OBSERVATION IN RADIANS
!           PBSIZE = BOX SIZE IN DEGREES
!           KBOX   = BOX INDEX

!        THIBOX IS CALLED BY SUBROUTINE THINN

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson, Mats Hamrud 06/10/97  - Baah.

!     ------------------------------------------------------------------


      USE YOMANCS  , ONLY : RADIANS  ,RDEGREES

!*
!     ------------------------------------------------------------------

!        1.       THINNING BOX INDEX
!                 ------------------

      ZLAT = PLAT*RDEGREES
      ZLON = PLON*RDEGREES
      IF(ZLON.GT.180.) THEN
        ZLON=ZLON-360.
      ENDIF
      IYC  = INT(ZLAT/PBSIZE)
      IXC  = MAX(INT(360.*COS(IYC*PBSIZE*RADIANS)/PBSIZE),1)
      KBOX = (IYC+500)*1000 + INT(ZLON*IXC/360.) + 500

!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
      RETURN
      END SUBROUTINE THIBOX
