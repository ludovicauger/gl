MODULE YEMGEO

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Defining the geometry

!   LMAP :
!        .T. : COORDINATES OF THE DOMAIN IN NAMELIST
!        .F. : WAVELENGHTS OF THE DOMAIN IN NAMELIST

!   NROTEQ                   :   parameter for the rotation
!         MROTEQ=0  -- no rotation
!         MROTEQ=1  -- the point (FIR,LAR) is rotated to equator, the north
!                      pole is on the new Greenwich meridian
!   NSOTRP                   : isotropy parameter under projection
!         NSOTRP=0  -- FI1,FI2 used as given, grid space isotropy generally
!                      not available
!         NSOTRP=1  -- grid spacing isotropic, FI1 used as given, FI2 changed
!         NSOTRP=2  -- grid spacing isotropic, FI2 used as given, FI1 changed
!   NGIV0                    : choice of reference point for projection
!         MGIV0=0   -- FI0 and LA0 used as given
!         MGIV0=1   -- FI0 required, LA0 self determined
!         MGIV0=2   -- LA0 required, FI0 self determined
!         MGIV0=3   -- FI0 and LA0 self determined
!   ERPK                     : K projection parameter and definition
!         ERPK=10   -- projection type self determined by minimizing
!                      the variation of the map factor
!         ERPK=1    -- polar stereographic projection
!   0 < ERPK < 1    -- lambert conformal projection with the cone
!                      parameter ERPK
!         ERPK=0    -- mercator conformal projection
!         ERPK<0    -- no projection
!   ELONR                    : LAR geographic longitude of reference
!                              point of rotation
!   ELATR                    : FIR geographic latitude of reference
!                              point of rotation
!   EBETA                    : Angle between geographical meridian and the
!                              N-S axis on the map in the rotated(!) system
!   ELON1                    : LA1G geographic longitude of the south-west
!                              corner of useful domain
!   ELAT1                    : FI1G geographic latitude of the south-west
!                              corner of useful domain
!   ELON2                    : LA1G geographic longitude of the north-east
!                              corner of useful domain
!   ELAT2                    : FI1G geographic latitude of the north-east
!                              corner of useful domain
!   ELONC                    : geographic longitude of the centre of domain
!   ELATC                    : geographic latitude of the centre of domain
!   ELON0                    : LA0 geographic longitude of reference for
!                              the projection
!                              (it is not required when NGIV0=1 or 3)
!   ELAT0                    : FI0 geographic latitude of reference for
!                              the projection
!                              (it is not required when NGIV0=2 or 3)
!                                     unit on y axis
!   EDELX                    : grid size in m along x
!   EDELY                    : grid size in m along y
!   ELX                      : wavelenght of the domain in x direction
!   ELY                      : wavelenght of the domain in y direction
!   EXWN                     : wavenumber in x direction
!   EYWN                     : wavenumber in y direction

!   RCORI_ACAD               : Coriolis parameter for academic experiments
!                              (LMAP=.F.)

!   LEGGNEWC                 : key on the format of the cadre of a new file
!                  .T.   all new files will have cadres in the new format
!                                (ELONC,ELATC,ELON0,ELAT0,EDELX,EDELY)
!                  .F.   all new files will have cadres in the old format

INTEGER(KIND=JPIM) :: NROTEQ
INTEGER(KIND=JPIM) :: NSOTRP
INTEGER(KIND=JPIM) :: NGIV0
REAL(KIND=JPRB) :: ERPK
REAL(KIND=JPRB) :: ELONR
REAL(KIND=JPRB) :: ELATR
REAL(KIND=JPRB) :: ELON1
REAL(KIND=JPRB) :: ELAT1
REAL(KIND=JPRB) :: ELON2
REAL(KIND=JPRB) :: ELAT2
REAL(KIND=JPRB) :: ELON0
REAL(KIND=JPRB) :: ELAT0
REAL(KIND=JPRB) :: ELONC
REAL(KIND=JPRB) :: ELATC
REAL(KIND=JPRB) :: EDELX
REAL(KIND=JPRB) :: EDELY
REAL(KIND=JPRB) :: ELX
REAL(KIND=JPRB) :: ELY
REAL(KIND=JPRB) :: EXWN
REAL(KIND=JPRB) :: EYWN
REAL(KIND=JPRB) :: EBETA
REAL(KIND=JPRB) :: RCORI_ACAD
LOGICAL :: LMAP
LOGICAL :: LEGGNEWC

!     ------------------------------------------------------------------
END MODULE YEMGEO
