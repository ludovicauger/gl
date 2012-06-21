SUBROUTINE SRFROOTFR(KLEVS,KVTYPES,PSDEPTH,PROOTF)

! Initializing root fraction

!     P.Viterbo       E.C.M.W.F.     12/01/1999.

!     Purpose.
!     --------

!          Computes the fraction of roots for each soil layer, for each
!     vegetation type in the BATS classification.

!     Interface.
!     ----------

!          *SRFROOTFR* is called from *SUVEG*.

!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KLEVS*      Number of soil layers
!    *KVTYPES*    Number of vegetation (surface cover) types

!     INPUT PARAMETERS (REAL):

!    *PSDEPTH*    Soil layer depth (dimension KLEVS)

!     OUTPUT PARAMETERS (REAL):

!    *PROOTF*     Root fraction (dimension KLEVS,KVTYPES)

!     Method.
!     -------

!     Straightforward substitution of the ECMWF accumulated layer depths
!     into the integrated root fraction formula used by Canadell et al.
!     1996, Jackson et al. 1996, and adapted to the BATS classification
!     by Zeng et al. 1998.

!     References.
!     ----------

!     Authors:
!     --------

! Canadell, 1996:
! Jackson, 1996:
! Zeng, 1998:

!     Modifications:
!     --------------
!     C. Fischer 00-12-20 Meteo-France recode initialization for prootf
!                         to avoid memory overflow on SUN workstations


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEVS
INTEGER_M :: KVTYPES

REAL_B :: PROOTF(KLEVS,KVTYPES),PSDEPTH(KLEVS)

INTEGER_M, PARAMETER :: JPTYP=20
REAL_B :: ZAA(JPTYP),ZBB(JPTYP),ZISD(KLEVS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLAG, J, JT, JZ

!     LOCAL REAL SCALARS
REAL_B :: ZSD


IF (KVTYPES /= JPTYP) THEN
  WRITE(*,*) ' UNEXPECTED NUMBER OF VEGETATION TYPES'
  WRITE(*,*) ' NUMBER OF TYPES ASSUMED BY THIS ROUTINE= ',JPTYP
  WRITE(*,*) ' NUMBER OF TYPES GIVEN AS INPUT= ',JPTYP
ENDIF

! beta values from the 3 papers above (note those papers have depth in
!                                      cm)
! The following order is assumed
!   KTYPE        Description              Low veg/High veg/bare ground/not used
!     1       Crops, Mixed Farming                L
!     2       Short Grass                         L
!     3       Evergreen Needleleaf Trees          H
!     4       Deciduous Needleleaf Trees          H
!     5       Deciduous Broadleaf Trees           H
!     6       Evergreen Broadleaf Trees           H
!     7       Tall Grass                          L
!     8       Desert                              b
!     9       Tundra                              L
!    10       Irrigated Crops                     L
!    11       Semidesert                          L
!    12+      Ice Caps and Glaciers               b
!    13*      Bogs and Marshes                    L
!    14+      Inland Water                        n
!    15+      Ocean                               n
!    16       Evergreen Shrubs                    L
!    17       Deciduous Shrubs                    L
!    18       Mixed Forest                        H
!    19       Interrupted Forest                  H
!    20*      Water and Land Mixtures             L

! Notes: * values not given in Zeng et al. paper
!          13 (Bogs and marshes) exists over Northern latitudes, and
!            it could be initialized as for tundra (root depth 0.5 m).
!            However, it also exists in tropical areas (i.e., the 
!            everglades, west Africa (such as Guine-Bissau)), where
!            a root depth could soon turn the point into a desert-type
!            climate. Values for Type 6 (Evergreen Broadleaf Trees)
!            have been assigned, with a root depth of 3 m. 
!          20 (Water and Land Mixtures) has been assigned as for water
!            (but this is largely academic, because at the time of
!            writing this routine (early 1999) this type was absent from
!            the GLCC data set.
!        + values arbitrarily assigned to 1, to give 0 layer depth
!
! New table according to Xubing Zeng (adapted to multilayer configuration)
ZAA(1:jptyp)=(/5.558_JPRB,10.739_JPRB, 6.706_JPRB, 7.066_JPRB, 5.990_JPRB,&
             & 7.344_JPRB, 8.235_JPRB, 4.372_JPRB, 8.992_JPRB, 5.558_JPRB,&
             & 4.372_JPRB, _ZERO_    , 7.344_JPRB, _ZERO_    , _ZERO_    ,&
             & 6.326_JPRB, 6.326_JPRB, 4.453_JPRB, 4.453_JPRB, _ZERO_    /)
ZBB(1:jptyp)=(/2.614_JPRB, 2.608_JPRB, 2.175_JPRB, 1.953_JPRB, 1.955_JPRB,&
             & 1.303_JPRB, 1.627_JPRB, 0.978_JPRB, 8.992_JPRB, 2.614_JPRB,&
             & 0.978_JPRB, _ZERO_    , 1.303_JPRB,  _ZERO_   , _ZERO_    ,&
             & 1.567_JPRB, 1.567_JPRB, 1.631_JPRB, 1.631_JPRB, _ZERO_    /)

ZISD(1)=PSDEPTH(1)
DO J=2,KLEVS
  ZISD(J)=ZISD(J-1)+PSDEPTH(J)
ENDDO
ZSD=ZISD(KLEVS)

DO JT=1,KVTYPES
  IF (ZAA(JT) <= 0.01_JPRB) THEN
!   Initialize "odd" types, for which root depth is not relevant
    PROOTF(1,JT)=_ZERO_
    IF (KLEVS >= 2) PROOTF(2,JT)=_ZERO_
    IF (KLEVS >= 3) PROOTF(3,JT)=_ZERO_
    IF (KLEVS >= 4) PROOTF(4,JT)=_ZERO_
    IFLAG=2
  ELSE
! Layer 1
    IFLAG=0
    PROOTF(1,JT)=_ONE_-_HALF_*&
       &(EXP(-ZAA(JT)*ZISD(1))+EXP(-ZBB(JT)*ZISD(1))) 
!     Layers 2 to KLEVS-1
    DO JZ=2,KLEVS-1
     PROOTF(JZ,JT)=_HALF_*(&
       &EXP(-ZAA(JT)*ZISD(JZ-1))+&
       &EXP(-ZBB(JT)*ZISD(JZ-1))-&
       &EXP(-ZAA(JT)*ZISD(JZ  ))-&
       &EXP(-ZBB(JT)*ZISD(JZ  ))&
       &                )
    ENDDO
!   Layer KLEVS
    PROOTF(KLEVS,JT)=1.-SUM(PROOTF(1:KLEVS-1,JT))
  ENDIF
!  write(*,'(A32,2X,I2,4(1X,F5.3))') 'ROOTFRACTION: VEGT/L1/L2/L3/L4: ',&
!    &jt,(prootf(jz,jt),jz=1,4)
ENDDO

! Redefine root depth of "funny" classes as depth of top soil layer

PROOTF(1,8) =_ONE_
PROOTF(1,12)=_ONE_
PROOTF(1,14)=_ONE_
PROOTF(1,15)=_ONE_
PROOTF(1,20)=_ONE_
IF (KLEVS >= 2) THEN
  PROOTF(2,8) =_ZERO_
  PROOTF(2,12)=_ZERO_
  PROOTF(2,14)=_ZERO_
  PROOTF(2,15)=_ZERO_
  PROOTF(2,20)=_ZERO_
ENDIF
IF (KLEVS >= 3) THEN
  PROOTF(3,8) =_ZERO_
  PROOTF(3,12)=_ZERO_
  PROOTF(3,14)=_ZERO_
  PROOTF(3,15)=_ZERO_
  PROOTF(3,20)=_ZERO_
ENDIF
IF (KLEVS >= 4) THEN
  PROOTF(4,8) =_ZERO_
  PROOTF(4,12)=_ZERO_
  PROOTF(4,14)=_ZERO_
  PROOTF(4,15)=_ZERO_
  PROOTF(4,20)=_ZERO_
ENDIF

END SUBROUTINE SRFROOTFR
