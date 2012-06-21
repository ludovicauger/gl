      MODULE YOMAER15

      IMPLICIT NONE
      SAVE

!     -----------------------------------------------------------------
!*    ** *YOMAER15* - RADIATIVE CHARACTERISTICS OF THE AEROSOLS
!*                          FROZEN VERSION (CYCLE 15) OF YOEAER
!     -----------------------------------------------------------------

!*       1.    SHORTWAVE COEFFICIENTS
!              ----------------------
      REAL , DIMENSION(2,5)   :: TAUA15=RESHAPE((/
     & .730719,.730719,
     & .912819,.912819,
     & .725059,.725059,
     & .745405,.745405,
     & .682188,.682188 /)
     & ,SHAPE=(/2,5/))
      REAL , DIMENSION(2,5)   :: RPIZA15=RESHAPE((/
     & .872212,.872212,
     & .982545,.982545,
     & .623143,.623143,
     & .944887,.944887,
     & .997975,.997975 /)
     & ,SHAPE=(/2,5/))
      REAL , DIMENSION(2,5)   :: RCGA15=RESHAPE((/
     & .647596,.647596,
     & .739002,.739002,
     & .580845,.580845,
     & .662657,.662657,
     & .624246,.624246 /)
     & ,SHAPE=(/2,5/))

 
!*       2.    LONGWAVE COEFFICIENTS
!              ---------------------


      REAL , DIMENSION(5,5)   :: RAER15=RESHAPE((/
     & .038520, .037196, .040532, .054934, .038520 ,
     & .12613 , .18313 , .10357 , .064106, .126130 ,
     & .012579, .013649, .018652, .025181, .012579 ,
     & .011890, .016142, .021105, .028908, .011890 ,
     & .013792, .026810, .052203, .066338, .013792 /
     &       ),SHAPE=(/5,5/))



!        * E.C.M.W.F. PHYSICS PACKAGE *

!        96-11: Ph. Dandin. Meteo-France
!     J.-J. MORCRETTE       E.C.M.W.F.      89/07/14

!  NAME      TYPE     PURPOSE
!  ----   :  ----   : -------
!  TAUA15 :  REAL     S.W. NORMALIZED OPTICAL THICKNESS AT 0.55 MICRON
!  RPIZA15:  REAL     S.W. SINGLE SCATTERING ALBEDO
!  RCGA15 :  REAL     S.W. ASSYMETRY FACTOR
!  RAER15 :  REAL     L.W. ABSORPTION COEFFICIENTS
!     -----------------------------------------------------------------
      END MODULE YOMAER15
