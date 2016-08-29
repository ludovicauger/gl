       SUBROUTINE SUJBVOLC 
!**** *SUJBVOLC * -  Setup Volcano emissions based on namelist input

!     Purpose.
!     --------
!           Initialization of YOMVOLCANO, and some prints

!**   Interface.
!     ----------
!        *CALL* *SUJBVOLC*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Johannes Flemming   *ECMWF*

!     Modifications.
!        Antje Inness, 19 Jan 2012: New routine to be called from sujbwvelet

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMVOLCANO, ONLY : SEMIVOC, SEMIVOCFLX, SEMIVOCENS, SEMIVOCFLXENS, LVOCMP , IVOCGP, IVOCBLK, SVOCLAT,&
   &                    SVOCLON, SLVOC1, SLVOC2, ILVOCJB,&
   &                    NVOCDATES, IVOCSTART, LVOCENS

USE YOMLUN   , ONLY : NULOUT, NULNAM

IMPLICIT NONE

!  LOCAL ARRYS
INTEGER(KIND=JPIM)::  IT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! 
#include "namvolcano.nam.h"
#include "posnam.intfb.h"


IF (LHOOK) CALL DR_HOOK('SUJBVOLC',0,ZHOOK_HANDLE) 


! default settings
SLVOC1(:)=-999.9_JPRB
SLVOC2(:)=-999.9_JPRB
LVOCENS=.FALSE.
SEMIVOC(:)=0.0_JPRB
SEMIVOCENS=1000.0_JPRB
IVOCGP=-999
IVOCBLK=-999
LVOCMP = .FALSE.
SEMIVOCFLX(:)=-999.9
SEMIVOCFLXENS=-999.9
NVOCDATES=0
IVOCSTART(:)=-99999
ILVOCJB(:)=-9

! read namelist
CALL POSNAM(NULNAM,'NAMVOLCANO')
READ(NULNAM,NAMVOLCANO)
DO IT = 1, NVOCDATES 
  WRITE(NULOUT,*) 'SUJBVOLC DATES and JB Level ',IT, IVOCSTART(IT),ILVOCJB(IT)
ENDDO

! if no namelistinput return  
IF (  NVOCDATES == 0 ) THEN
  IF (LHOOK) CALL DR_HOOK('SUJBVOLC',1,ZHOOK_HANDLE)
  RETURN
ENDIF
   
IF (LHOOK) CALL DR_HOOK('SUJBVOLC',1,ZHOOK_HANDLE) 

END SUBROUTINE SUJBVOLC  
