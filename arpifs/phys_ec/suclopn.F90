SUBROUTINE SUCLOPN (KTSW,KSW)

!**** *SUCLOP*  - INITIALIZE COMMON YOECLOP

!     PURPOSE.
!     --------
!           INITIALIZE YOMCLOP, WITH CLOUD OPTICAL PARAMETERS

!**   INTERFACE.
!     ----------
!        *CALL*  SUCLOPN
!        FROM *SUECRAD*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOECLOP

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "INTEGRATED FORECASTING SYSTEM"

!     Fouquart, 1987: NATO ASI,  223-284
!     A. Slingo, 1989: J. Atmos. Sci., 46, 1419-1427
!     Ebert and Curry, 1992: J. Geophys. Res., 97D, 3831-3836
!     Sun and Shine, 1994: Quart. J. Roy. Meteor. Soc., 120, 111-138

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-02-29
!        97-04-16  JJ Morcrette  2 and 4 spectral intervals
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOESW    , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCD   ,&
            &RYFWCE   ,RYFWCF   ,REBCUA   ,REBCUB   ,REBCUC   ,&
            &REBCUD   ,REBCUE   ,REBCUF   ,REBCUG   ,REBCUH   ,&
            &REBCUI   ,REBCUJ   ,RASWCA   ,RASWCB   ,RASWCC   ,&
            &RASWCD   ,RASWCE   ,RASWCF   ,RSUSHE   ,RSUSHF   ,&
            &RSUSHH   ,RSUSHK   ,RSUSHA   ,RSUSHG   ,RSUSHFA  ,&
            &RSUSHC   ,RSUSHD   ,REFFIA   ,REFFIB   ,RTIW     ,RRIW


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSW
INTEGER_M :: KTSW



!     -----------------------------------------------------------------
REAL_B :: ZEBCUA2(2)  ,ZEBCUB2(2)  ,ZEBCUC2(2)  ,ZEBCUD2(2)&
  &,  ZEBCUE2(2)  ,ZEBCUF2(2)  ,ZYFWCA2(2)  ,ZYFWCB2(2)&
  &,  ZYFWCC2(2)  ,ZYFWCD2(2)  ,ZYFWCE2(2)  ,ZYFWCF2(2)&
  &,  ZASWCA2(2)  ,ZASWCB2(2)  ,ZASWCC2(2)  ,ZASWCD2(2)&
  &,  ZASWCE2(2)  ,ZASWCF2(2)  ,ZSUSHE2(2)  ,ZSUSHF2(2)&
  &,  ZSUSHH2(2)  ,ZSUSHK2(2)  ,ZSUSHA2(2)  ,ZSUSHG2(2)

REAL_B :: ZEBCUA4(4)  ,ZEBCUB4(4)  ,ZEBCUC4(4)  ,ZEBCUD4(4)&
  &,  ZEBCUE4(4)  ,ZEBCUF4(4)  ,ZYFWCA4(4)  ,ZYFWCB4(4)&
  &,  ZYFWCC4(4)  ,ZYFWCD4(4)  ,ZYFWCE4(4)  ,ZYFWCF4(4)&
  &,  ZASWCA4(4)  ,ZASWCB4(4)  ,ZASWCC4(4)  ,ZASWCD4(4)&
  &,  ZASWCE4(4)  ,ZASWCF4(4)  ,ZSUSHE4(4)  ,ZSUSHF4(4)&
  &,  ZSUSHH4(4)  ,ZSUSHK4(4)  ,ZSUSHA4(4)  ,ZSUSHG4(4)

!     -----------------------------------------------------------------

!*          1.    SHORTWAVE CLOUD OPTICAL PROPERTIES
!                 ----------------------------------

!     ------------------------------------------------------------------

!*          1.1   TWO SPECTRAL INTERVALS
!                 ----------------------

! SW : 0.25 - 0.68 - 4.00 microns

!* Ice cloud properties - crystal: adapted from Ebert and Curry, 1992

!  optical properties
DATA ZEBCUA2 / 3.448E-04_JPRB , 3.448E-04_JPRB /
DATA ZEBCUB2 / 2.431_JPRB     , 2.431_JPRB     /
DATA ZEBCUC2 / 0.00001_JPRB   , 0.024366_JPRB  /
DATA ZEBCUD2 / _ZERO_        , 2.487E-04_JPRB /
DATA ZEBCUE2 / 0.7661_JPRB    , 0.7866_JPRB    /
DATA ZEBCUF2 / 5.851E-04_JPRB , 5.937E-04_JPRB /

!  optical properties
!      DATA ZEBCUA2 / 3.448E-04 , 3.448E-04 /
!      DATA ZEBCUB2 / 2.431     , 2.431     /
!      DATA ZEBCUC2 / 0.00001   , 0.035589  /
!      DATA ZEBCUD2 / 0.        , 2.757E-04 /
!      DATA ZEBCUE2 / 0.7661    , 0.7921    /
!      DATA ZEBCUF2 / 5.851E-04 , 5.893E-04 /

!* Water cloud properties - from Fouquart (1987)

DATA ZYFWCA2 / _ZERO_        , _ZERO_        /
DATA ZYFWCB2 / 1.5_JPRB       , 1.5_JPRB       /
DATA ZYFWCC2 / 0.9999_JPRB    , 0.9988_JPRB    /
DATA ZYFWCD2 / 5.000E-04_JPRB , 2.500E-03_JPRB /
DATA ZYFWCE2 / _HALF_       , 0.05_JPRB      /
DATA ZYFWCF2 / 0.865_JPRB     , 0.910_JPRB     /

!* Water cloud properties - from Slingo (1989)

DATA ZASWCA2 / 2.817_JPRB     , 2.4584_JPRB    /
DATA ZASWCB2 / 1.305_JPRB     , 1.3994_JPRB    /
DATA ZASWCC2 /-5.62E-08_JPRB  , 1.111E-02_JPRB /
DATA ZASWCD2 / 1.63E-07_JPRB  , 8.613E-04_JPRB /
DATA ZASWCE2 / 0.829_JPRB     , 0.7819_JPRB    /
DATA ZASWCF2 / 2.482_JPRB     , 5.0150_JPRB    /

!* Ice cloud properties - from Sun and Shine (1995)

DATA ZSUSHE2 / _ZERO_         , 8.6822_JPRB    /
DATA ZSUSHF2 / _ZERO_         , 9.6277_JPRB    /
DATA ZSUSHH2 / 0.8522_JPRB    , 0.8819_JPRB    /
DATA ZSUSHK2 / 0.1620_JPRB    , 0.1630_JPRB    /
DATA ZSUSHA2 / _ZERO_         , 23.204_JPRB    /
DATA ZSUSHG2 / 0.3270_JPRB    , 0.4180_JPRB    /
!     ------------------------------------------------------------------

!*          1.3    FOUR SPECTRAL INTERVALS
!                  -----------------------

! SW : 4 spectral intervals (0.25 - 0.69 - 1.19 - 2.38 - 4.00)

!* Ice cloud properties - crystal: adapted from Ebert and Curry, 1992

!      DATA ZEBCUA4 / 3.448E-03 , 3.448E-03 , 3.448E-03 , 3.448E-03 /
!      DATA ZEBCUB4 / 2.431     , 2.431     , 2.431     , 2.431     /
!      DATA ZEBCUC4 / 0.00001   , 0.00011   , 0.01861   , 0.46658   /
!      DATA ZEBCUD4 / 0.        , 1.405E-05 , 8.328E-4  , 2.050E-05 /
!      DATA ZEBCUE4 / 0.7661    , 0.7730    , 0.7940    , 0.9595    /
!      DATA ZEBCUF4 / 5.851E-04 , 5.665E-04 , 7.267E-04 , 1.076E-04 /

DATA ZEBCUA4 / 3.448E-03_JPRB , 3.448E-03_JPRB , 3.448E-03_JPRB ,  &
 &3.448E-03_JPRB /
DATA ZEBCUB4 / 2.431_JPRB     , 2.431_JPRB     , 2.431_JPRB     ,  &
 &2.431_JPRB     /
DATA ZEBCUC4 / 0.00001_JPRB   , 0.00011_JPRB   , 0.0197796_JPRB ,  &
 &0.46658_JPRB   /
DATA ZEBCUD4 / _ZERO_        , 1.405E-05_JPRB , 7.95513E-4_JPRB,   &
 &2.050E-05_JPRB /
DATA ZEBCUE4 / 0.7661_JPRB    , 0.7730_JPRB    , 0.795653_JPRB  ,  &
 &0.9595_JPRB    /
DATA ZEBCUF4 / 5.851E-04_JPRB , 5.665E-04_JPRB , 7.267E-04_JPRB ,  &
 &1.076E-04_JPRB /

!* Water cloud properties - from Fouquart (1987)

DATA ZYFWCA4 / _ZERO_        , _ZERO_        , _ZERO_       , _ZERO_        /
DATA ZYFWCB4 / 1.5_JPRB       , 1.5_JPRB       , 1.5_JPRB      ,  &
 &1.5_JPRB       /
DATA ZYFWCC4 / 0.9999_JPRB    , 0.9988_JPRB    , 0.9988_JPRB   ,  &
 &0.9988_JPRB    /
DATA ZYFWCD4 / 5.000E-04_JPRB , 2.500E-03_JPRB , 2.500E-03_JPRB,  &
 &2.500E-03_JPRB /
DATA ZYFWCE4 / _HALF_       , 0.05_JPRB      , 0.05_JPRB     ,  &
 &0.05_JPRB      /
DATA ZYFWCF4 / 0.865_JPRB     , 0.910_JPRB     , 0.910_JPRB    ,  &
 &0.910_JPRB     /

!* Water cloud properties - from Slingo (1989)

DATA ZASWCA4 / 2.817_JPRB     , 2.682_JPRB     , 2.264_JPRB    ,  &
 &1.281_JPRB     /
DATA ZASWCB4 / 1.305_JPRB     , 1.346_JPRB     , 1.455_JPRB    ,  &
 &1.641_JPRB     /
DATA ZASWCC4 /-5.62E-08_JPRB  ,-6.94E-06_JPRB  , 4.64E-04_JPRB ,  &
 &2.01E-01_JPRB  /
DATA ZASWCD4 / 1.63E-07_JPRB  , 2.35E-05_JPRB  , 1.24E-03_JPRB ,  &
 &7.56E-03_JPRB  /
DATA ZASWCE4 / 0.829_JPRB     , 0.794_JPRB     , 0.754_JPRB    ,  &
 &0.826_JPRB     /
DATA ZASWCF4 / 2.482_JPRB     , 4.226_JPRB     , 6.560_JPRB    ,  &
 &4.353_JPRB     /

!* Ice cloud properties - from Sun and Shine (1995)

DATA ZSUSHE4 / _ZERO_        , 7.2471E-02_JPRB, 17.5933_JPRB  ,  &
 &48.7166_JPRB   /
DATA ZSUSHF4 / _ZERO_        , 4.01511_JPRB   , 21.1249_JPRB  ,  &
 &1.20890_JPRB   /
DATA ZSUSHH4 / 0.8522_JPRB    , 0.85841_JPRB   , 0.90778_JPRB  ,  &
 &0.982046_JPRB  /
DATA ZSUSHK4 / 0.1620_JPRB    , 0.160048_JPRB  , 0.188521_JPRB ,  &
 &0.0411446_JPRB /
DATA ZSUSHA4 / _ZERO_        , 0.273455_JPRB  , 41.7675_JPRB  ,  &
 &161.104_JPRB   /
DATA ZSUSHG4 / 0.3270_JPRB    , 0.343668_JPRB  , 0.526192_JPRB ,  &
 &0.574040_JPRB  /

!     LOCAL INTEGER SCALARS
INTEGER_M :: JNU

!     ----------------------------------------------------------------
!     ----------------------------------------------------------------
! Ebert-Curry

! LW : spectrally defined  

REBCUI = (/  1.136_JPRB,  1.338_JPRB,  1.166_JPRB,  1.166_JPRB,  1.118_JPRB,   &
 &0.600_JPRB /)
REBCUJ = (/ 0.0036_JPRB, 0.0003_JPRB, 0.0016_JPRB, 0.0016_JPRB, 0.0020_JPRB,  &
 &0.0068_JPRB /)

! Sun-Shine

RSUSHFA = (/ 1.047_JPRB, -0.913E-04_JPRB, 0.203E-03_JPRB, -0.106E-04_JPRB  /)

!     ------------------------------------------------------------------

!*         2. 

!* Liquid/Solid water transition

RTIW= 263._JPRB
RRIW= 20._JPRB

! Ice particle Effective Radius as a function of LWC

REFFIA= 40._JPRB
REFFIB= _ZERO_

! Ebert-Curry
! LW : spectrally averaged with reference Planck function at 257 K

REBCUG= 1.07677_JPRB
REBCUH= 0.00267_JPRB

! Sun-Shine

RSUSHC= 0.0306_JPRB
RSUSHD= 0.2548_JPRB

!     ------------------------------------------------------------------

IF (KSW == 2) THEN
  DO JNU=1,KSW
    RASWCA(JNU)=ZASWCA2(JNU)*1.E-02_JPRB
    RASWCB(JNU)=ZASWCB2(JNU)
    RASWCC(JNU)=ZASWCC2(JNU)
    RASWCD(JNU)=ZASWCD2(JNU)
    RASWCE(JNU)=ZASWCE2(JNU)
    RASWCF(JNU)=ZASWCF2(JNU)*1.E-03_JPRB

    REBCUA(JNU)=ZEBCUA2(JNU)
    REBCUB(JNU)=ZEBCUB2(JNU)
    REBCUC(JNU)=ZEBCUC2(JNU)
    REBCUD(JNU)=ZEBCUD2(JNU)
    REBCUE(JNU)=ZEBCUE2(JNU)
    REBCUF(JNU)=ZEBCUF2(JNU)

    RYFWCA(JNU)=ZYFWCA2(JNU)
    RYFWCB(JNU)=ZYFWCB2(JNU)
    RYFWCC(JNU)=ZYFWCC2(JNU)
    RYFWCD(JNU)=ZYFWCD2(JNU)
    RYFWCE(JNU)=ZYFWCE2(JNU)
    RYFWCF(JNU)=ZYFWCF2(JNU)

    RSUSHE(JNU)=ZSUSHE2(JNU)*1.E-02_JPRB
    RSUSHF(JNU)=ZSUSHF2(JNU)*1.E-02_JPRB
    RSUSHH(JNU)=ZSUSHH2(JNU)
    RSUSHK(JNU)=ZSUSHK2(JNU)*1.E-01_JPRB
    RSUSHA(JNU)=ZSUSHA2(JNU)*1.E-03_JPRB
    RSUSHG(JNU)=ZSUSHG2(JNU)*1.E-01_JPRB
  ENDDO
ELSEIF (KSW == 4) THEN
  DO JNU=1,KSW
    RASWCA(JNU)=ZASWCA4(JNU)*1.E-02_JPRB
    RASWCB(JNU)=ZASWCB4(JNU)
    RASWCC(JNU)=ZASWCC4(JNU)
    RASWCD(JNU)=ZASWCD4(JNU)
    RASWCE(JNU)=ZASWCE4(JNU)
    RASWCF(JNU)=ZASWCF4(JNU)*1.E-03_JPRB

    REBCUA(JNU)=ZEBCUA4(JNU)
    REBCUB(JNU)=ZEBCUB4(JNU)
    REBCUC(JNU)=ZEBCUC4(JNU)
    REBCUD(JNU)=ZEBCUD4(JNU)
    REBCUE(JNU)=ZEBCUE4(JNU)
    REBCUF(JNU)=ZEBCUF4(JNU)

    RYFWCA(JNU)=ZYFWCA4(JNU)
    RYFWCB(JNU)=ZYFWCB4(JNU)
    RYFWCC(JNU)=ZYFWCC4(JNU)
    RYFWCD(JNU)=ZYFWCD4(JNU)
    RYFWCE(JNU)=ZYFWCE4(JNU)
    RYFWCF(JNU)=ZYFWCF4(JNU)

    RSUSHE(JNU)=ZSUSHE4(JNU)*1.E-02_JPRB
    RSUSHF(JNU)=ZSUSHF4(JNU)*1.E-02_JPRB
    RSUSHH(JNU)=ZSUSHH4(JNU)
    RSUSHK(JNU)=ZSUSHK4(JNU)*1.E-01_JPRB
    RSUSHA(JNU)=ZSUSHA4(JNU)*1.E-03_JPRB
    RSUSHG(JNU)=ZSUSHG4(JNU)*1.E-01_JPRB
  ENDDO
ELSE
  CALL ABOR1('SUCLOPN: WRONG SW SPECTRAL RESOLUTION')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUCLOPN
