function p(z)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *p*


!     Purpose.
!     --------

!           Calculate pressure for given height


!**   Interface.
!     ----------


!     Method.
!     -------





!     Externals.
!     ----------



!     Reference.
!     ----------



!     Author.
!     -------

!          M. Dragosavac    *ECMWF*       2002/10/15


!     Modifications.
!     --------------

!          NONE.
!---------------------------------------------------------------------------

implicit none


REAL(KIND=JPRB), parameter :: a=5.252368255329_JPRB
REAL(KIND=JPRB), parameter :: b=44330.769230769_JPRB
REAL(KIND=JPRB), parameter :: c=0.000157583169442_JPRB

REAL(KIND=JPRB), parameter :: ptro=226.547172_JPRB
REAL(KIND=JPRB), parameter :: po=1013.25_JPRB

REAL(KIND=JPRB) :: p, z, y
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     z in mbars

IF (LHOOK) CALL DR_HOOK('P',0,ZHOOK_HANDLE)
if(z > 11000.0_JPRB) then
  y = -c*(z-11000.0_JPRB)
  p = ptro*exp(y)
else

  y = 1.0_JPRB-z/b
  p = po*(y**a)
ENDIF
IF (LHOOK) CALL DR_HOOK('P',1,ZHOOK_HANDLE)

end function p
