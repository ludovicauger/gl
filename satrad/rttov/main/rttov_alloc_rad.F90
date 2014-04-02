!
SUBROUTINE rttov_alloc_rad( &
            & ERR,       &
            & nchannels, &
            & radiance,  &
            & nlayers,   &
            & asw,       &
            & radiance2, &
            & init)
! Description:
! allocation/deallocation of a radiance structure
!
! Copyright:
!    This software was developed within the context of
!    the EUMETSAT Satellite Application Facility on
!    Numerical Weather Prediction (NWP SAF), under the
!    Cooperation Agreement dated 25 November 1998, between
!    EUMETSAT and the Met Office, UK, by one or more partners
!    within the NWP SAF. The partners in the NWP SAF are
!    the Met Office, ECMWF, KNMI and MeteoFrance.
!
!    Copyright 2007, EUMETSAT, All Rights Reserved.
!
! Method:
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date     Comment
! -------   ----     -------
!  1.0       01/12/2002  New F90 code
!  2.0       02/12/2009  Marco matricardi:Added Principal component capability
!
! 2010/03 Code cleaning Pascal Brunel, Philippe Marguinaud
!
!
! Code Description:
!   Language:           Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
! Imported Parameters:
!INTF_OFF
#include "throw.h"
!INTF_ON
! Imported Type Definitions:
  USE rttov_types, ONLY : radiance_type, radiance2_type
  USE parkind1, ONLY : jpim, jplm
  IMPLICIT NONE
! subroutine arguments
! scalar arguments with intent(out):
  INTEGER(KIND=jpim)  , INTENT(OUT)             :: ERR       ! return code
  INTEGER(KIND=jpim)  , INTENT(IN)              :: nchannels ! number of channels
  INTEGER(KIND=jpim)  , INTENT(IN)              :: nlayers   ! number of levels
  TYPE(radiance_Type) , INTENT(INOUT)           :: radiance  ! primary radiances
  INTEGER(KIND=jpim)  , INTENT(IN)              :: asw       ! 1=allocate, 0=deallocate
  TYPE(radiance2_Type), OPTIONAL, INTENT(INOUT) :: radiance2 ! secondary radiances
  LOGICAL(KIND=jplm)  , OPTIONAL, INTENT(IN)    :: init
!INTF_END
#include "rttov_errorreport.intfb.h"
#include "rttov_init_rad.intfb.h"
! Local arrays and scalars:
  LOGICAL(KIND=jplm) :: init1
!- End of header --------------------------------------------------------
  TRY
  init1   = .FALSE.
  IF (Present(init)) init1 = init
!  Allocate section
  IF (asw .EQ. 1) THEN
!
    ALLOCATE (radiance%clear(nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%clear")
    ALLOCATE (radiance%total(nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%total")
    ALLOCATE (radiance%bt_clear(nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%bt_clear")
    ALLOCATE (radiance%bt(nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%bt")
    ALLOCATE (radiance%refl_clear(nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%refl_clear")
    ALLOCATE (radiance%refl(nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%refl")
    ALLOCATE (radiance%cloudy(nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%cloudy")
    ALLOCATE (radiance%overcast(nlayers, nchannels), STAT = ERR)
    THROWM( ERR .NE. 0 , "allocation of radiance%overcast")

    IF (PRESENT(radiance2)) THEN
      ALLOCATE (radiance2%upclear(nchannels), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of radiance2%upclear")
      ALLOCATE (radiance2%dnclear(nchannels), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of radiance2%dnclear")
      ALLOCATE (radiance2%refldnclear(nchannels), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of radiance2%refldnclear")
      ALLOCATE (radiance2%up(nlayers, nchannels), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of radiance2%up")
      ALLOCATE (radiance2%down(nlayers, nchannels), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of radiance2%down")
      ALLOCATE (radiance2%surf(nlayers, nchannels), STAT = ERR)
      THROWM( ERR .NE. 0 , "allocation of radiance2%surf")
    ENDIF

    IF (init1) THEN
      CALL rttov_init_rad(radiance, radiance2)
    ENDIF
  ELSE
! deallocate radiance results arrays with number of channels
    DEALLOCATE (radiance%clear, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%clear")
    DEALLOCATE (radiance%total, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%total")
    DEALLOCATE (radiance%bt_clear, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%bt_clear")
    DEALLOCATE (radiance%bt, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%bt")
    DEALLOCATE (radiance%refl_clear, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%refl_clear")
    DEALLOCATE (radiance%refl, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%refl")
    DEALLOCATE (radiance%cloudy, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%cloudy")
    DEALLOCATE (radiance%overcast, STAT = ERR)
    THROWM( ERR .NE. 0 , "deallocation of radiance%overcast")

    IF (PRESENT(radiance2)) THEN
      DEALLOCATE (radiance2%upclear, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of radiance2%upclear")
      DEALLOCATE (radiance2%dnclear, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of radiance2%dnclear")
      DEALLOCATE (radiance2%refldnclear, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of radiance2%refldnclear")
      DEALLOCATE (radiance2%up, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of radiance2%up")
      DEALLOCATE (radiance2%down, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of radiance2%down")
      DEALLOCATE (radiance2%surf, STAT = ERR)
      THROWM( ERR .NE. 0 , "deallocation of radiance2%surf")
    ENDIF

    NULLIFY (radiance%clear)
    NULLIFY (radiance%total)
    NULLIFY (radiance%bt_clear)
    NULLIFY (radiance%bt)
    NULLIFY (radiance%refl_clear)
    NULLIFY (radiance%refl)
    NULLIFY (radiance%cloudy)
    NULLIFY (radiance%overcast)

    IF (PRESENT(radiance2)) THEN
      NULLIFY (radiance2%upclear)
      NULLIFY (radiance2%dnclear)
      NULLIFY (radiance2%refldnclear)
      NULLIFY (radiance2%up)
      NULLIFY (radiance2%down)
      NULLIFY (radiance2%surf)
    ENDIF
  ENDIF
  CATCH
END SUBROUTINE rttov_alloc_rad
