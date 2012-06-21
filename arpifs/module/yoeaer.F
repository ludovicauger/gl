      MODULE YOEAER

      IMPLICIT NONE

!     -----------------------------------------------------------------
!*    ** *YOEAER* - RADIATIVE CHARACTERISTICS OF THE AEROSOLS
!     -----------------------------------------------------------------


!*       1.    SHORTWAVE COEFFICIENTS
!              ----------------------

      REAL , DIMENSION(2,5)   :: TAUA=RESHAPE((/
     & .730719,.730719,
     & .912819,.912819,
     & .725059,.725059,
     & .745405,.745405,
     & .682188,.682188 /)
     & ,SHAPE=(/2,5/))
      REAL , DIMENSION(2,5)   :: RPIZA=RESHAPE((/
     & .872212,.872212,
     & .982545,.982545,
     & .623143,.623143,
     & .944887,.944887,
     & .997975,.997975 /)
     & ,SHAPE=(/2,5/))
      REAL , DIMENSION(2,5)   :: RCGA=RESHAPE((/
     & .647596,.647596,
     & .739002,.739002,
     & .580845,.580845,
     & .662657,.662657,
     & .624246,.624246 /)
     & ,SHAPE=(/2,5/))

!*       2.    LONGWAVE COEFFICIENTS
!              ---------------------


      REAL , DIMENSION(5,5)   :: RAER=RESHAPE((/
     & .038520, .037196, .040532, .054934, .038520 ,
     & .12613 , .18313 , .10357 , .064106, .126130 ,
     & .012579, .013649, .018652, .025181, .012579 ,
     & .011890, .016142, .021105, .028908, .011890 ,
     & .013792, .026810, .052203, .066338, .013792 /
     &       ),SHAPE=(/5,5/))


!        * E.C.M.W.F. PHYSICS PACKAGE *

!     J.-J. MORCRETTE       E.C.M.W.F.      89/07/14

!  NAME     TYPE     PURPOSE
!  ----  :  ----   : -------
!  TAUA  :  REAL     S.W. NORMALIZED OPTICAL THICKNESS AT 0.55 MICRON
!  RPIZA :  REAL     S.W. SINGLE SCATTERING ALBEDO
!  RCGA  :  REAL     S.W. ASSYMETRY FACTOR
!  RAER  :  REAL     L.W. ABSORPTION COEFFICIENTS
!     -----------------------------------------------------------------
      END MODULE YOEAER
