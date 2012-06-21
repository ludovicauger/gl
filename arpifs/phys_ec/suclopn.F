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

      USE YOESW    , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCD   ,
     &            RYFWCE   ,RYFWCF   ,REBCUA   ,REBCUB   ,REBCUC   ,
     &            REBCUD   ,REBCUE   ,REBCUF   ,REBCUG   ,REBCUH   ,
     &            REBCUI   ,REBCUJ   ,RASWCA   ,RASWCB   ,RASWCC   ,
     &            RASWCD   ,RASWCE   ,RASWCF   ,RSUSHE   ,RSUSHF   ,
     &            RSUSHH   ,RSUSHK   ,RSUSHA   ,RSUSHG   ,RSUSHFA  ,
     &            RSUSHC   ,RSUSHD   ,REFFIA   ,REFFIB   ,RTIW     ,RRIW

      IMPLICIT LOGICAL(L)

!     -----------------------------------------------------------------
      REAL ZEBCUA2(2)  ,ZEBCUB2(2)  ,ZEBCUC2(2)  ,ZEBCUD2(2)
     &  ,  ZEBCUE2(2)  ,ZEBCUF2(2)  ,ZYFWCA2(2)  ,ZYFWCB2(2)
     &  ,  ZYFWCC2(2)  ,ZYFWCD2(2)  ,ZYFWCE2(2)  ,ZYFWCF2(2)
     &  ,  ZASWCA2(2)  ,ZASWCB2(2)  ,ZASWCC2(2)  ,ZASWCD2(2)
     &  ,  ZASWCE2(2)  ,ZASWCF2(2)  ,ZSUSHE2(2)  ,ZSUSHF2(2)
     &  ,  ZSUSHH2(2)  ,ZSUSHK2(2)  ,ZSUSHA2(2)  ,ZSUSHG2(2)
     
      REAL ZEBCUA4(4)  ,ZEBCUB4(4)  ,ZEBCUC4(4)  ,ZEBCUD4(4)
     &  ,  ZEBCUE4(4)  ,ZEBCUF4(4)  ,ZYFWCA4(4)  ,ZYFWCB4(4)
     &  ,  ZYFWCC4(4)  ,ZYFWCD4(4)  ,ZYFWCE4(4)  ,ZYFWCF4(4)
     &  ,  ZASWCA4(4)  ,ZASWCB4(4)  ,ZASWCC4(4)  ,ZASWCD4(4)
     &  ,  ZASWCE4(4)  ,ZASWCF4(4)  ,ZSUSHE4(4)  ,ZSUSHF4(4)
     &  ,  ZSUSHH4(4)  ,ZSUSHK4(4)  ,ZSUSHA4(4)  ,ZSUSHG4(4)
     
!     -----------------------------------------------------------------

!*          1.    SHORTWAVE CLOUD OPTICAL PROPERTIES
!                 ----------------------------------

!     ------------------------------------------------------------------

!*          1.1   TWO SPECTRAL INTERVALS
!                 ----------------------

! SW : 0.25 - 0.68 - 4.00 microns

!* Ice cloud properties - crystal: adapted from Ebert and Curry, 1992

!  optical properties
      DATA ZEBCUA2 / 3.448E-04 , 3.448E-04 /
      DATA ZEBCUB2 / 2.431     , 2.431     /
      DATA ZEBCUC2 / 0.00001   , 0.024366  /
      DATA ZEBCUD2 / 0.        , 2.487E-04 /
      DATA ZEBCUE2 / 0.7661    , 0.7866    /
      DATA ZEBCUF2 / 5.851E-04 , 5.937E-04 /
      
!  optical properties
!      DATA ZEBCUA2 / 3.448E-04 , 3.448E-04 /
!      DATA ZEBCUB2 / 2.431     , 2.431     /
!      DATA ZEBCUC2 / 0.00001   , 0.035589  /
!      DATA ZEBCUD2 / 0.        , 2.757E-04 /
!      DATA ZEBCUE2 / 0.7661    , 0.7921    /
!      DATA ZEBCUF2 / 5.851E-04 , 5.893E-04 /

!* Water cloud properties - from Fouquart (1987)

      DATA ZYFWCA2 / 0.        , 0.        /
      DATA ZYFWCB2 / 1.5       , 1.5       /
      DATA ZYFWCC2 / 0.9999    , 0.9988    /
      DATA ZYFWCD2 / 5.000E-04 , 2.500E-03 /
      DATA ZYFWCE2 / 0.5       , 0.05      /
      DATA ZYFWCF2 / 0.865     , 0.910     /

!* Water cloud properties - from Slingo (1989)

      DATA ZASWCA2 / 2.817     , 2.4584    /
      DATA ZASWCB2 / 1.305     , 1.3994    /
      DATA ZASWCC2 /-5.62E-08  , 1.111E-02 /
      DATA ZASWCD2 / 1.63E-07  , 8.613E-04 /
      DATA ZASWCE2 / 0.829     , 0.7819    /
      DATA ZASWCF2 / 2.482     , 5.0150    /

!* Ice cloud properties - from Sun and Shine (1995)

      DATA ZSUSHE2 / 0.        , 8.6822    /
      DATA ZSUSHF2 / 0.        , 9.6277    /
      DATA ZSUSHH2 / 0.8522    , 0.8819    /
      DATA ZSUSHK2 / 0.1620    , 0.1630    /
      DATA ZSUSHA2 / 0.        , 23.204    /
      DATA ZSUSHG2 / 0.3270    , 0.4180    /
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

      DATA ZEBCUA4 / 3.448E-03 , 3.448E-03 , 3.448E-03 , 3.448E-03 /
      DATA ZEBCUB4 / 2.431     , 2.431     , 2.431     , 2.431     /
      DATA ZEBCUC4 / 0.00001   , 0.00011   , 0.0197796 , 0.46658   /
      DATA ZEBCUD4 / 0.        , 1.405E-05 , 7.95513E-4, 2.050E-05 /
      DATA ZEBCUE4 / 0.7661    , 0.7730    , 0.795653  , 0.9595    /
      DATA ZEBCUF4 / 5.851E-04 , 5.665E-04 , 7.267E-04 , 1.076E-04 /

!* Water cloud properties - from Fouquart (1987)

      DATA ZYFWCA4 / 0.        , 0.        , 0.       , 0.        /
      DATA ZYFWCB4 / 1.5       , 1.5       , 1.5      , 1.5       /
      DATA ZYFWCC4 / 0.9999    , 0.9988    , 0.9988   , 0.9988    /
      DATA ZYFWCD4 / 5.000E-04 , 2.500E-03 , 2.500E-03, 2.500E-03 /
      DATA ZYFWCE4 / 0.5       , 0.05      , 0.05     , 0.05      /
      DATA ZYFWCF4 / 0.865     , 0.910     , 0.910    , 0.910     /

!* Water cloud properties - from Slingo (1989)

      DATA ZASWCA4 / 2.817     , 2.682     , 2.264    , 1.281     /
      DATA ZASWCB4 / 1.305     , 1.346     , 1.455    , 1.641     /
      DATA ZASWCC4 /-5.62E-08  ,-6.94E-06  , 4.64E-04 , 2.01E-01  /
      DATA ZASWCD4 / 1.63E-07  , 2.35E-05  , 1.24E-03 , 7.56E-03  /
      DATA ZASWCE4 / 0.829     , 0.794     , 0.754    , 0.826     /
      DATA ZASWCF4 / 2.482     , 4.226     , 6.560    , 4.353     /

!* Ice cloud properties - from Sun and Shine (1995)

      DATA ZSUSHE4 / 0.        , 7.2471E-02, 17.5933  , 48.7166   /
      DATA ZSUSHF4 / 0.        , 4.01511   , 21.1249  , 1.20890   /
      DATA ZSUSHH4 / 0.8522    , 0.85841   , 0.90778  , 0.982046  /
      DATA ZSUSHK4 / 0.1620    , 0.160048  , 0.188521 , 0.0411446 /
      DATA ZSUSHA4 / 0.        , 0.273455  , 41.7675  , 161.104   /
      DATA ZSUSHG4 / 0.3270    , 0.343668  , 0.526192 , 0.574040  /
!     ----------------------------------------------------------------
!     ----------------------------------------------------------------
! Ebert-Curry

! LW : spectrally defined  

      REBCUI = (/  1.136,  1.338,  1.166,  1.166,  1.118,  0.600 /)
      REBCUJ = (/ 0.0036, 0.0003, 0.0016, 0.0016, 0.0020, 0.0068 /)

! Sun-Shine

      RSUSHFA = (/ 1.047, -0.913E-04, 0.203E-03, -0.106E-04  / )

!     ------------------------------------------------------------------

!*         2. 

!* Liquid/Solid water transition

      RTIW= 263.
      RRIW= 20.
      
! Ice particle Effective Radius as a function of LWC

      REFFIA= 40.
      REFFIB= 0.
      
! Ebert-Curry
! LW : spectrally averaged with reference Planck function at 257 K

      REBCUG= 1.07677
      REBCUH= 0.00267
      
! Sun-Shine

      RSUSHC= 0.0306
      RSUSHD= 0.2548
      
!     ------------------------------------------------------------------

      IF (KSW.EQ.2) THEN
        DO JNU=1,KSW
          RASWCA(JNU)=ZASWCA2(JNU)*1.E-02
          RASWCB(JNU)=ZASWCB2(JNU)
          RASWCC(JNU)=ZASWCC2(JNU)
          RASWCD(JNU)=ZASWCD2(JNU)
          RASWCE(JNU)=ZASWCE2(JNU)
          RASWCF(JNU)=ZASWCF2(JNU)*1.E-03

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

          RSUSHE(JNU)=ZSUSHE2(JNU)*1.E-02
          RSUSHF(JNU)=ZSUSHF2(JNU)*1.E-02
          RSUSHH(JNU)=ZSUSHH2(JNU)
          RSUSHK(JNU)=ZSUSHK2(JNU)*1.E-01
          RSUSHA(JNU)=ZSUSHA2(JNU)*1.E-03
          RSUSHG(JNU)=ZSUSHG2(JNU)*1.E-01
        ENDDO
      ELSEIF (KSW.EQ.4) THEN
        DO JNU=1,KSW
          RASWCA(JNU)=ZASWCA4(JNU)*1.E-02
          RASWCB(JNU)=ZASWCB4(JNU)
          RASWCC(JNU)=ZASWCC4(JNU)
          RASWCD(JNU)=ZASWCD4(JNU)
          RASWCE(JNU)=ZASWCE4(JNU)
          RASWCF(JNU)=ZASWCF4(JNU)*1.E-03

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

          RSUSHE(JNU)=ZSUSHE4(JNU)*1.E-02
          RSUSHF(JNU)=ZSUSHF4(JNU)*1.E-02
          RSUSHH(JNU)=ZSUSHH4(JNU)
          RSUSHK(JNU)=ZSUSHK4(JNU)*1.E-01
          RSUSHA(JNU)=ZSUSHA4(JNU)*1.E-03
          RSUSHG(JNU)=ZSUSHG4(JNU)*1.E-01
        ENDDO
      ELSE 
        CALL ABOR1('SUCLOPN: WRONG SW SPECTRAL RESOLUTION')
      ENDIF  

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUCLOPN
