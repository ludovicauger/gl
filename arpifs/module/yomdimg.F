      MODULE YOMDIMG

      USE PARDIMG

      IMPLICIT NONE
      SAVE

!**----------------------------------------------------------------
!**  /YOMDIMG/  W. HECKLEY                 90/07/04
!**                   P. MOLL                    90/17/12
!**                   P. MOLL                    91/01/03
!**                   P. MOLL                    91/01/28
!**
!**  DIMENSIONS OF ARRAYS RELATED TO FIRST GUESS CONSTRAINT
!**  AND TO CANARI OI.
!     ------------------------------------------------------------------

!*    Dimensions of model working arrays

! NGE3D :  number of 3D fields in the guess errors (CANARI)
! NGE2D :  number of 2D fields in the guess errors (CANARI)
! NEMMO :  number of 3D fields in the guess errors at obs points (CANARI)
! NEMSO :  number of 2D fields in the guess errors at obs points (CANARI)

! === POSITIONING IN THE GRID POINT ARRAY ===


      INTEGER NGERGB(0:JPGE3D) 
      INTEGER NGERGE(0:JPGE3D) 
      INTEGER NEMMOB(0:JPNEMO) 
      INTEGER NEMMOE(0:JPNEMO) 
      INTEGER NGERSB(0:JPGE2D) 
      INTEGER NGERSE(0:JPGE2D) 
      INTEGER NEMSOB(0:JPNESO) 
      INTEGER NEMSOE(0:JPNESO) 


!  Position    Pointee         Description
!     0        GERRG           generic
!     1        EPHI            geopotentiel
!     2        EHU             relative humidity

!  Position    Pointee         Description
!     0        EMMOP           generic
!     1        EMMZ            geopotentiel
!     2        EMMH            relative humidity

!  Position    Pointee         Description
!     0        GERSG           generic
!     1        ESST            sea surface temperature

!  Position    Pointee         Description
!     0        EMSOP           generic
!     1        EMMST           sea surface temperature


      INTEGER NDUMG 

      INTEGER NGE3D 
      INTEGER NEMMO 
      INTEGER NGE2D 
      INTEGER NEMSO 

!     ------------------------------------------------------------------
      END MODULE YOMDIMG
