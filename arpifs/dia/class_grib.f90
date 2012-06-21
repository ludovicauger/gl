      FUNCTION CLASS_GRIB(CDCLASS)

!**** *CLASS_GRIB*  - CLASS code to GRIB code

!     Purpose.  To provide GRIB header code for given CLASS code.
!     --------


!**   Interface.
!     ----------
!        IGRIB=CLASS_GRIB(CDCLASS)

!        Explicit arguments :   CDCLASS - CLASS code - 2 characters (input)
!        --------------------             can be either upper or lower case
!                               CLASS_GRIB return value is the integer GRIB code
!                                     for ECMWF local GRIB usage of KSEC1(38)


!        Implicit arguments :  
!        --------------------

!     Method.
!     -------
!        Table look up     

!     Externals.   
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        David Dent  *ECMWF*

!     Modifications.
!     --------------
!       Original : 98-08-10
!     ------------------------------------------------------------------
!
      USE YOMLUN   , ONLY : NULOUT
!
      INTEGER CLASS_GRIB

      PARAMETER (JPCLASS_LIST=26)
      CHARACTER*2 CDCLASS
      CHARACTER*2 CLASSES(52)
      DATA CLASSES/'OD','RD','ER','CS','E4','AT','BE','HR','DK','FI',
     &             'FR','DE','GR','HU','IS','IE','IT','NL','NO','PT',
     &             'SI','ES','SE','CH','TR','UK',
     &             'od','rd','er','cs','e4','at','be','hr','dk','fi',
     &             'fr','de','gr','hu','is','ie','it','nl','no','pt',
     &             'si','es','se','ch','tr','uk'/
      INTEGER GRIBCODES(26)
      DATA GRIBCODES/ 1,   2,   3,   4,   5, 100, 101, 102, 103, 104,
     &              105, 106, 107, 108, 109, 110, 111, 112, 113, 114,
     &              115, 116, 117, 118, 119, 120/

!     ------------------------------------------------------------------

!*       1.    SEARCH CLASS LIST.
!              -----------------

      ICODE=0
      DO JL=1,JPCLASS_LIST

        IF(CDCLASS.EQ.CLASSES(JL).OR.
     &     CDCLASS.EQ.CLASSES(JL+JPCLASS_LIST)) THEN
          ICODE=GRIBCODES(JL)
          EXIT
        ENDIF
      ENDDO
      IF(ICODE.NE.0) THEN
        CLASS_GRIB=ICODE
      ELSE
        WRITE(NULOUT,*)' CLASS_GRIB CANNOT FIND CLASS ',CDCLASS
        CALL ABOR1(' CLASS_GRIB CANNOT FIND CLASS')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END FUNCTION CLASS_GRIB
